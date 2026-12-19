#!/usr/bin/env python3
"""Wave 2 adversarial investigation:
1. Skewed a_1 -> 0, K up to K_D^(k-1) attack on fixed-a H2d at k=4 (and k=5).
2. Exact check of J^(3) at interior fixed-a peak of H2d_H3c_H2abc_k3_EXACT_IN_GAP.
3. Critical K-band mapping for H2d and Prover Theorem 4(3) (Single-Crossing of J^(k))
   across active ordered points {S >= 0.999} and {S >= 1} for k = 3, 4, 5, 6, 7.
4. Adversarial H4 (gamma_k = tau_D^(k)) stress test at k = 3..8 under skewed a_1
   and off-diagonal / bypass optimization near K_D^(k).
5. Candidate A (exact finite-k primal J_hat and Motion 3 K_P(c_j) vs RHS eq. (15))
   numerical cross-checks for k = 3..8 (exact Fraction proof lives in verify_wave2_candidateA.py).
"""

from __future__ import annotations

import json
import math
import sys
import time
from bisect import bisect_right
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.optimize import differential_evolution, minimize, minimize_scalar

sys.set_int_max_str_digits(50000)
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import canonical_k as ck  # noqa: E402


# ---------------------------------------------------------------------------
# Fast exact-formula evaluator for J_j^(k), E(c_j)^2 J_j, E(U_j)^2 J_j (Thm 2 eq. (5))
# ---------------------------------------------------------------------------

def eval_ordered_raw_and_J(
    a: List[float], Y: List[float], K: float
) -> Optional[Dict]:
    """Compute S_raw, J_j^(k), W_j, E(c_j)^2 J_j, E(U_j)^2 J_j on ordered cone C_k.

    Requires 1 > Y_1 >= Y_2 >= ... >= Y_m > 0 and 0 < c_1 < ... < c_m < 1.
    Uses the full descending binary tree T_k^full of size 2^(k-1) from PROJECTION_AND_VARIATION.md §2.
    """
    m = len(a)
    if m < 1 or len(Y) != m:
        return None
    if not all(0.0 < ai < 1.0 for ai in a):
        return None
    if not (1.0 > Y[0] > 0.0):
        return None
    for i in range(m - 1):
        if not (Y[i] >= Y[i + 1] - 1e-15 and Y[i + 1] > 0.0):
            return None

    P = [1.0] * (m + 1)
    for i in range(m):
        P[i + 1] = P[i] * (1.0 - a[i])
    q = P[m]
    if q <= 0.0:
        return None
    c = [0.0] * (m + 1)
    for i in range(1, m + 1):
        ci = 1.0 - P[i] * Y[i - 1]
        if not (c[i - 1] < ci < 1.0):
            return None
        c[i] = ci
    F = [q / Pi for Pi in P]
    f = [F[0]] + [F[i] - F[i - 1] for i in range(1, m + 1)]
    fc_pref = [0.0] * (m + 2)
    for i in range(m + 1):
        fc_pref[i + 1] = fc_pref[i] + f[i] * c[i]
    M = fc_pref[m + 1]
    d = M / q
    s = 1.0 - Y[0]
    rho = [ai / (1.0 - ai) for ai in a]

    def E_at(v: float, rank_plus_1: int) -> float:
        return v * F[rank_plus_1 - 1] - fc_pref[rank_plus_1]

    def E_any(v: float) -> float:
        if v <= 0.0:
            return 0.0
        j = bisect_right(c, v)
        return v * F[j - 1] - fc_pref[j]

    # Collect nonroot nodes: (v, w, last_rank, n_val, np_val, child_n, child_np)
    # Note: last_rank is 1..m (number of costs strictly below v is last_rank in ordered cone).
    nodes_n_child: List[Tuple[float, float, int, float, float, List[float], List[float]]] = []
    # Also track root children
    root_n = [0.0] * (m + 1)
    root_np = [0.0] * (m + 1)
    sum_w = 0.0

    # Check if any node has v <= 0 (meaning K*s < d if min is at U_1 = s)
    min_v = 1.0
    bad_denom = False

    def rec(v: float, last_rank: int, w_node: float) -> Tuple[float, float]:
        nonlocal sum_w, min_v, bad_denom
        if v < min_v:
            min_v = v
        # Costs strictly below v are 0..last_rank-1
        Ev = E_at(v, last_rank)
        if Ev <= 0.0:
            bad_denom = True
            return 0.0, 0.0
        Fv = F[last_rank - 1]
        sh = 0.0
        sh_d = 0.0
        cn = [0.0] * last_rank
        cnp = [0.0] * last_rank
        for l in range(1, last_rank):
            tl = c[l] - rho[l - 1] * (v - c[l])
            El = E_at(tl, l)
            if El <= 0.0:
                bad_denom = True
                return 0.0, 0.0
            wc = w_node * f[l] * (v - c[l]) / El
            sum_w += wc
            nc, npc = rec(tl, l, wc)
            cn[l] = nc
            cnp[l] = npc
            sh += f[l] * (v - c[l]) * nc
            sh_d += f[l] * nc - f[l] * (v - c[l]) * rho[l - 1] * npc
        nv = K + (sh - M) / Ev
        npv = ((K - nv) * Fv + sh_d) / Ev
        nodes_n_child.append((v, w_node, last_rank, nv, npv, cn, cnp))
        return nv, npv

    S_raw = 0.0
    U = [0.0] * (m + 1)
    for i in range(1, m + 1):
        Ui = 1.0 - P[i - 1] * Y[i - 1]
        U[i] = Ui
        Ei = E_at(Ui, i)
        if Ei <= 0.0:
            return None
        wi = f[i] * (1.0 - c[i]) / Ei
        sum_w += wi
        ni, npi = rec(Ui, i, wi)
        if bad_denom:
            return None
        root_n[i] = ni
        root_np[i] = npi
        S_raw += f[i] * (1.0 - c[i]) * ni

    J = []
    W = []
    Ec2J = []
    EU2J = []
    for j in range(1, m + 1):
        t1 = root_n[j]
        t2 = sum_w
        t3 = ((1.0 - c[j]) / (1.0 - a[j - 1])) * root_np[j]
        for (vw, ww, lr, nw, _npw, cn, cnp) in nodes_n_child:
            if lr > j:
                t1 += ww * cn[j]
                t2 += ww * (K - nw)
                t3 += ww * ((vw - c[j]) / (1.0 - a[j - 1])) * cnp[j]
        Jj = t1 + t2 - t3
        J.append(Jj)
        W.append(a[j - 1] * Y[j - 1])
        Ecj = E_any(c[j])
        EUj = E_any(U[j])
        Ec2J.append(Ecj * Ecj * Jj)
        EU2J.append(EUj * EUj * Jj)

    sum_WJ = sum(wi * ji for wi, ji in zip(W, J))
    # Theorem 4(3) checks
    cond_last_pos = J[-1] > 0.0
    cond_no_drop = True
    drop_pair = None
    for i1 in range(m):
        for i2 in range(i1 + 1, m):
            if J[i1] > 0.0 and J[i2] <= 0.0:
                cond_no_drop = False
                drop_pair = (i1 + 1, i2 + 1)
                break
        if not cond_no_drop:
            break
    cond_sum_clause = True
    if sum_WJ >= 0.0 and any(J[r] <= 0.0 for r in range(1, m)):
        if not (J[0] < 0.0):
            cond_sum_clause = False
    thm4_3_ok = cond_last_pos and cond_no_drop and cond_sum_clause

    # Derivatives in (s, R) coordinates
    dS_ds = -q / (1.0 - s) * sum_WJ
    dS_dR = []
    for r in range(1, m):
        Rr = Y[r] / Y[r - 1]
        dS_dR.append(q / Rr * sum(W[i] * J[i] for i in range(r, m)))

    return {
        "S_raw": S_raw,
        "J": J,
        "W": W,
        "sum_WJ": sum_WJ,
        "Ec2J": Ec2J,
        "EU2J": EU2J,
        "dS_ds": dS_ds,
        "dS_dR": dS_dR,
        "Ks_minus_d": K * s - d,
        "active_c1": s > d / K,
        "U": U[1:],
        "c": c,
        "min_node_v": min_v,
        "cond_last_pos": cond_last_pos,
        "cond_no_drop": cond_no_drop,
        "drop_pair": drop_pair,
        "cond_sum_clause": cond_sum_clause,
        "thm4_3_ok": thm4_3_ok,
        "Ec2J_inc": all(Ec2J[i] < Ec2J[i + 1] for i in range(m - 1)),
        "EU2J_inc": all(EU2J[i] < EU2J[i + 1] for i in range(m - 1)),
        "dS_dR_pos": all(x > 0.0 for x in dS_dR),
    }


def eval_full_check(a: List[float], Y: List[float], K: float, n_grid: int = 48) -> Optional[Dict]:
    """Evaluate both true canonical S(a, Y; K) and raw J_j^(k), flagging raw==canon agreement."""
    seller = ck.float_seller_from_aY(a, Y)
    if seller is None:
        return None
    env = ck.FloatCanonicalEnv(seller, K, n_grid=n_grid)
    S_canon, nvals, thetas = env.score()
    raw = eval_ordered_raw_and_J(a, Y, K)
    if raw is None:
        return None
    raw["S_canon"] = S_canon
    raw["all_mono_cert"] = env._all_mono
    raw["raw_eq_canon"] = abs(raw["S_raw"] - S_canon) <= 1e-7 * max(1.0, abs(S_canon))
    raw["theta1"] = thetas[0]
    raw["v_act"] = env.v_act
    raw["nvals"] = nvals
    return raw


def real_sup_diag(a: List[float], K: float, allow_above_1: bool = True, n_grid: int = 64) -> Tuple[float, float]:
    """Careful float supremum of S(a, (Y_bar,...,Y_bar); K) over Y_bar in (0, 1/P_1) or (0, 1)."""
    hi = (1.0 / (1.0 - a[0]) - 1e-7) if allow_above_1 else (1.0 - 1e-7)
    parts = [
        np.linspace(0.02, 0.70, 20),
        np.linspace(0.70, 0.999, 60),
    ]
    if allow_above_1 and hi > 0.9995:
        parts.append(np.linspace(0.9995, hi, 16))
    grid = np.unique(np.concatenate(parts))
    vals = [ck.float_score_aY(a, [float(y)] * len(a), K, n_grid=n_grid) for y in grid]
    bi = int(np.argmax(vals))
    bs, by = float(vals[bi]), float(grid[bi])
    # Refine top 2 distinct local peaks as well as global argmax
    cands = {bi}
    for i in range(1, len(grid) - 1):
        if vals[i] >= vals[i - 1] and vals[i] >= vals[i + 1]:
            cands.add(i)
    for idx in sorted(cands, key=lambda i: -vals[i])[:3]:
        gl = float(grid[max(0, idx - 1)])
        gr = float(grid[min(len(grid) - 1, idx + 1)])
        if gr - gl < 1e-11:
            continue
        res = minimize_scalar(
            lambda y: -ck.float_score_aY(a, [float(y)] * len(a), K, n_grid=n_grid),
            bounds=(gl, gr), method="bounded", options={"xatol": 1e-11},
        )
        if -res.fun > bs:
            bs, by = float(-res.fun), float(res.x)
    return bs, by


def self_check_J() -> None:
    """Verify eval_ordered_raw_and_J against central finite differences for k=3,4,5,6."""
    rng = np.random.default_rng(42)
    max_err = 0.0
    for k in (3, 4, 5, 6):
        m = k - 1
        while True:
            a = list(rng.uniform(0.05, 0.20, size=m))
            Y = sorted(list(rng.uniform(0.78, 0.90, size=m)), reverse=True)
            K = 6.0 if k <= 4 else 5.5
            res = eval_full_check(a, Y, K, n_grid=64)
            if res is not None and res["active_c1"] and res["raw_eq_canon"]:
                break
        P = [1.0]
        for ai in a:
            P.append(P[-1] * (1.0 - ai))
        q = P[-1]
        eps = 1e-7
        for j in range(m):
            Yp = list(Y); Yp[j] += eps
            Ym = list(Y); Ym[j] -= eps
            sp = eval_ordered_raw_and_J(a, Yp, K)
            sm = eval_ordered_raw_and_J(a, Ym, K)
            # handle exact ties only by choosing strictly ordered Y
            assert sp is not None and sm is not None
            fd = (sp["S_raw"] - sm["S_raw"]) / (2.0 * eps)
            exact = q * a[j] * res["J"][j]
            err = abs(fd - exact) / max(1.0, abs(exact))
            max_err = max(max_err, err)
    assert max_err < 1e-7, f"J FD error too large: {max_err}"
    print(f"[SELF-CHECK] J_j^(k) matches central FD for k=3..6 (max rel err = {max_err:.2e})")


# ---------------------------------------------------------------------------
# Part 1b: Exact analysis of H2d_H3c_H2abc_k3_EXACT_IN_GAP interior peak
# ---------------------------------------------------------------------------

def analyze_k3_peak() -> Dict:
    print("\n=== [1b] Analyzing J^(3) at H2d_H3c_H2abc_k3_EXACT_IN_GAP (k=3, K=13/2, a=(3/100, 37/100)) ===")
    a = [0.03, 0.37]
    K = 6.5
    Y0 = [173 / 200, 41 / 50]
    r0 = eval_full_check(a, Y0, K, n_grid=96)
    print(f"  At Y=(0.865, 0.820): S_canon={r0['S_canon']:.12f}, S_raw={r0['S_raw']:.12f}, mono={r0['all_mono_cert']}")
    print(f"    J^(3)={r0['J']}, sum_WJ={r0['sum_WJ']:.10e}, dS/ds={r0['dS_ds']:.10e}, dS/dR1={r0['dS_dR'][0]:.10e}")
    print(f"    thm4_3_ok={r0['thm4_3_ok']}, active_c1={r0['active_c1']}, Ks-d={r0['Ks_minus_d']:.8f}")

    # Refine interior fixed-a maximizer using Nelder-Mead + BFGS on S_raw (verify S_raw == S_canon)
    def neg_S(xy):
        y1, y2 = float(xy[0]), float(xy[1])
        if not (0.5 < y2 <= y1 < 0.99):
            return 10.0
        rr = eval_ordered_raw_and_J(a, [y1, y2], K)
        return -rr["S_raw"] if rr is not None else 10.0

    def grad_neg_S(xy):
        y1, y2 = float(xy[0]), float(xy[1])
        rr = eval_ordered_raw_and_J(a, [y1, y2], K)
        P = [1.0, 1.0 - a[0], (1.0 - a[0]) * (1.0 - a[1])]
        q = P[-1]
        return np.array([-q * a[0] * rr["J"][0], -q * a[1] * rr["J"][1]])

    opt = minimize(neg_S, [0.86524, 0.82573], jac=grad_neg_S, method="BFGS", options={"gtol": 1e-14, "maxiter": 200})
    y_star = [float(opt.x[0]), float(opt.x[1])]
    rs = eval_full_check(a, y_star, K, n_grid=128)
    Sd_1, yd_1 = real_sup_diag(a, K, allow_above_1=False, n_grid=96)
    Sd_P, yd_P = real_sup_diag(a, K, allow_above_1=True, n_grid=96)
    print(f"  Interior peak Y* = ({y_star[0]:.15f}, {y_star[1]:.15f}), R1* = {y_star[1]/y_star[0]:.15f}")
    print(f"    S_canon={rs['S_canon']:.15f}, S_raw={rs['S_raw']:.15f}, raw_eq_canon={rs['raw_eq_canon']}, mono={rs['all_mono_cert']}")
    print(f"    J^(3)(Y*) = [{rs['J'][0]:+.3e}, {rs['J'][1]:+.3e}]")
    print(f"    dS/ds = {rs['dS_ds']:+.3e}, dS/dR1 = {rs['dS_dR'][0]:+.3e}")
    print(f"    sup_diag(0,1) = {Sd_1:.12f} at y={yd_1:.8f}; sup_diag(0,1/P1) = {Sd_P:.12f} at y={yd_P:.8f}")

    # Also test just to the left and right of Y* in R1 (keeping Y1 fixed at y_star[0])
    # and check what fraction of active {S >= 1} grid points violate Theorem 4(3)
    n_sge1 = 0
    n_viol = 0
    for y1 in np.linspace(0.84, 0.895, 45):
        for r1 in np.linspace(0.88, 1.0, 45):
            y2 = y1 * r1
            rr = eval_ordered_raw_and_J(a, [float(y1), float(y2)], K)
            if rr is None or not rr["active_c1"]:
                continue
            if rr["S_raw"] >= 1.0:
                n_sge1 += 1
                if not rr["thm4_3_ok"]:
                    n_viol += 1
    print(f"  Grid on (a=(0.03,0.37), K=6.5): {n_viol}/{n_sge1} points with S>=1 violate Thm 4(3) (J2 <= 0)")
    return {
        "Y0": Y0,
        "S0_canon": r0["S_canon"],
        "J0": r0["J"],
        "Y_star": y_star,
        "R1_star": y_star[1] / y_star[0],
        "S_star_canon": rs["S_canon"],
        "S_star_raw": rs["S_raw"],
        "raw_eq_canon_star": rs["raw_eq_canon"],
        "J_star": rs["J"],
        "dS_ds_star": rs["dS_ds"],
        "dS_dR1_star": rs["dS_dR"][0],
        "sup_diag_0_1": Sd_1,
        "sup_diag_0_1overP1": Sd_P,
        "grid_Sge1_count": n_sge1,
        "grid_thm4_3_viol_count": n_viol,
    }


# ---------------------------------------------------------------------------
# Part 1a: Skewed a_1 -> 0, K up to K_D^(k-1) attack on fixed-a H2d at k=4 (and k=5)
# ---------------------------------------------------------------------------

def attack_h2d_skew(k: int, K_list: List[float], K_D: Dict[int, float], bench: Dict, rng: np.random.Generator, n_restarts: int = 24) -> List[Dict]:
    m = k - 1
    if str(k - 1) in bench:
        a_prev = bench[str(k - 1)]["a_float"]
        x_prev = bench[str(k - 1)]["x_float"]
    else:
        # k=2 optimal staircase: u ~ 0.57, a = u^2, x = 1 / (1 + u^3)
        a_prev = [0.3249]
        x_prev = 1.0 / (1.0 + 0.57 ** 3)
    a_cur = bench[str(k)]["a_float"]
    print(f"\n=== [1a] Skewed a_1 -> 0 H2d attack: k={k} (K_D^({k})={K_D[k]:.6f}, K_D^({k-1})={K_D[k-1]:.6f}) ===")
    out = []
    for K_t in K_list:
        t0 = time.time()
        best_diff = -1e9
        best_rec = None
        best_s_ord = -1.0

        def make_obj(allow_above_1: bool):
            def obj(z):
                a = [1.0 / (1.0 + math.exp(-float(np.clip(z[i], -12.0, 12.0)))) for i in range(m)]
                if any(ai < 1e-4 or ai > 0.85 for ai in a):
                    return 10.0
                s = 1.0 / (1.0 + math.exp(-float(np.clip(z[m], -12.0, 12.0))))
                if s < 0.002 or s > 0.65:
                    return 10.0
                Y = [1.0 - s]
                for ri in range(m - 1):
                    r = 1.0 / (1.0 + math.exp(-float(np.clip(z[m + 1 + ri], -12.0, 12.0))))
                    Y.append(Y[-1] * r)
                rr = eval_ordered_raw_and_J(a, Y, K_t)
                if rr is None or not rr["active_c1"]:
                    return 10.0
                S_o = rr["S_raw"]
                # Fast sanity: only trust S_raw if close to canon when promising
                if S_o < 0.995:
                    return 2.0 * (1.0 - S_o) + 0.5
                seller = ck.float_seller_from_aY(a, Y)
                if seller is None:
                    return 10.0
                S_c = ck.FloatCanonicalEnv(seller, K_t, n_grid=48).score()[0]
                if S_c < 1.0:
                    return 2.0 * (1.0 - S_c) + 0.2
                # Compute sup_diag (fast check over (0, 1) first, then (0, 1/P1) at refinement)
                S_d, _ = real_sup_diag(a, K_t, allow_above_1=allow_above_1, n_grid=48)
                return -(S_c - S_d)
            return obj

        obj_fast = make_obj(allow_above_1=False)
        for tr in range(n_restarts):
            if tr < 10:
                # Tiny a_1 + (a_2..a_m) perturbed around a_D^(k-1) or skewed upward
                a1 = 10.0 ** float(rng.uniform(-3.5, -1.0))
                if tr < 5:
                    rest = [float(np.clip(x * math.exp(rng.normal(0, 0.25)), 0.02, 0.70)) for x in a_prev]
                else:
                    # Also try skewed rest: small a_2, larger a_m!
                    rest = [float(np.clip(a_prev[0] * 0.4 * math.exp(rng.normal(0, 0.3)), 0.005, 0.4))]
                    for idx_r in range(1, m - 2):
                        rest.append(float(np.clip(a_prev[idx_r] * math.exp(rng.normal(0, 0.3)), 0.01, 0.6)))
                    rest.append(float(np.clip(a_prev[-1] * 1.6 * math.exp(rng.normal(0, 0.3)), 0.10, 0.75)))
                a0 = [a1] + rest
                s0 = float(np.clip((1.0 - x_prev) * rng.uniform(0.6, 1.4), 0.02, 0.30))
                R0 = [float(rng.uniform(0.80, 0.99)) for _ in range(m - 1)]
                # Especially bias R_1 downward (Y_1 > Y_2 ~ Y_m)
                if tr % 2 == 0:
                    R0[0] = float(rng.uniform(0.82, 0.97))
                    for ii in range(1, m - 1):
                        R0[ii] = float(rng.uniform(0.95, 0.999))
            elif tr < 18:
                # Geometric increasing skew: a_1 << a_2 << ... << a_m
                a1 = 10.0 ** float(rng.uniform(-3.2, -1.1))
                am = float(rng.uniform(0.20, 0.65))
                ratio = (am / a1) ** (1.0 / (m - 1))
                a0 = [float(np.clip(a1 * (ratio ** i) * math.exp(rng.normal(0, 0.15)), 1e-4, 0.75)) for i in range(m)]
                s0 = float(rng.uniform(0.05, 0.25))
                R0 = [float(rng.uniform(0.75, 0.995)) for _ in range(m - 1)]
            else:
                # Perturbed around a_D^(k) with small a_1
                a0 = [float(np.clip(a_cur[0] * 10.0 ** rng.uniform(-1.5, 0.0), 1e-4, 0.3))] + [
                    float(np.clip(x * math.exp(rng.normal(0, 0.45)), 0.01, 0.75)) for x in a_cur[1:]
                ]
                s0 = float(rng.uniform(0.04, 0.25))
                R0 = [float(rng.uniform(0.75, 0.995)) for _ in range(m - 1)]

            z0 = np.array(
                [math.log(ai / (1.0 - ai)) for ai in a0]
                + [math.log(s0 / (1.0 - s0))]
                + [math.log(ri / (1.0 - ri)) for ri in R0]
            )
            res = minimize(obj_fast, z0, method="Nelder-Mead", options={"maxiter": 260, "xatol": 1e-6, "fatol": 1e-7})
            if res.fun < 0.0:
                z = res.x
                a = [1.0 / (1.0 + math.exp(-float(np.clip(z[i], -12.0, 12.0)))) for i in range(m)]
                s = 1.0 / (1.0 + math.exp(-float(np.clip(z[m], -12.0, 12.0))))
                Y = [1.0 - s]
                for ri in range(m - 1):
                    r = 1.0 / (1.0 + math.exp(-float(np.clip(z[m + 1 + ri], -12.0, 12.0))))
                    Y.append(Y[-1] * r)
                fc = eval_full_check(a, Y, K_t, n_grid=80)
                if fc is None:
                    continue
                S_c = fc["S_canon"]
                if S_c > best_s_ord:
                    best_s_ord = S_c
                if S_c >= 1.0:
                    Sd_1, yd_1 = real_sup_diag(a, K_t, allow_above_1=False, n_grid=80)
                    Sd_P, yd_P = real_sup_diag(a, K_t, allow_above_1=True, n_grid=80)
                    diff = S_c - Sd_P
                    if diff > best_diff:
                        best_diff = diff
                        best_rec = {
                            "k": k, "K": K_t, "a": a, "Y": Y,
                            "R": [Y[i + 1] / Y[i] for i in range(m - 1)],
                            "S_canon": S_c, "S_raw": fc["S_raw"],
                            "raw_eq_canon": fc["raw_eq_canon"],
                            "active_c1": fc["active_c1"],
                            "theta1": fc["theta1"], "v_act": fc["v_act"],
                            "sup_diag_0_1": Sd_1, "y_d_1": yd_1,
                            "sup_diag_0_1overP1": Sd_P, "y_d_P": yd_P,
                            "diff_vs_0_1": S_c - Sd_1,
                            "diff_vs_0_1overP1": S_c - Sd_P,
                            "J": fc["J"], "thm4_3_ok": fc["thm4_3_ok"],
                        }
        elapsed = time.time() - t0
        if best_rec and best_rec["diff_vs_0_1overP1"] > 0:
            print(
                f"  K={K_t:.5f} ({elapsed:.1f}s): H2d BROKEN (0,1/P1)! "
                f"S_o={best_rec['S_canon']:.7f} > S_d={best_rec['sup_diag_0_1overP1']:.7f} "
                f"(diff={best_rec['diff_vs_0_1overP1']:+.2e}) "
                f"a={[round(x, 5) for x in best_rec['a']]} Y={[round(x, 5) for x in best_rec['Y']]} "
                f"act={best_rec['active_c1']}"
            )
        elif best_rec and best_rec["diff_vs_0_1"] > 0:
            print(
                f"  K={K_t:.5f} ({elapsed:.1f}s): H2d broken on (0,1) only! "
                f"S_o={best_rec['S_canon']:.7f} vs Sd1={best_rec['sup_diag_0_1']:.7f}, SdP={best_rec['sup_diag_0_1overP1']:.7f}"
            )
        else:
            info = f"best_diff={best_diff:+.2e}" if best_rec else "no S>=1 hit"
            print(f"  K={K_t:.5f} ({elapsed:.1f}s): H2d survived ({info}, best_S={best_s_ord:.6f})")
        out.append({"K": K_t, "best_diff": best_diff if best_rec else None, "record": best_rec})
    return out


# ---------------------------------------------------------------------------
# Part 1c: Critical K-band mapping for H2d and Theorem 4(3) (k = 3, 4, 5, 6, 7)
# ---------------------------------------------------------------------------

def attack_thm4_3_at_K(
    k: int, K_t: float, S_thresh: float, bench: Dict, rng: np.random.Generator,
    n_rand: int = 120, n_opt: int = 10, local_only: bool = False,
) -> Dict:
    """Test Prover Theorem 4(3) (single-crossing of J^(k)) and H2d on active ordered {S >= S_thresh}."""
    m = k - 1
    a_cur = bench[str(k)]["a_float"]
    x_cur = bench[str(k)]["x_float"]
    a_prev = bench[str(k - 1)]["a_float"] if str(k - 1) in bench else a_cur[1:]

    stats = {
        "k": k, "K": K_t, "S_thresh": S_thresh, "local_only": local_only,
        "n_active": 0, "n_raw_mono": 0, "n_raw_eq_canon": 0,
        "n_thm4_3_fail": 0, "n_last_pos_fail": 0, "n_no_drop_fail": 0, "n_sum_clause_fail": 0,
        "n_Ec2J_fail": 0, "n_EU2J_fail": 0, "n_h2d_fail_sample": 0,
        "best_viol_witness": None,
        "min_J_last": float("inf"),
        "min_J_last_witness": None,
        "best_nonmono_pair_viol": None,
    }

    def check_point(a: List[float], Y: List[float], source: str) -> Optional[Dict]:
        rr = eval_ordered_raw_and_J(a, Y, K_t)
        if rr is None or not rr["active_c1"]:
            return None
        if rr["S_raw"] < S_thresh - 0.002:
            return None
        fc = eval_full_check(a, Y, K_t, n_grid=48)
        if fc is None or not fc["active_c1"] or fc["S_canon"] < S_thresh:
            return None
        if not fc["raw_eq_canon"]:
            return None
        stats["n_active"] += 1
        stats["n_raw_eq_canon"] += 1
        if fc["all_mono_cert"]:
            stats["n_raw_mono"] += 1
        if fc["J"][-1] < stats["min_J_last"]:
            stats["min_J_last"] = fc["J"][-1]
            stats["min_J_last_witness"] = {
                "a": a, "Y": Y, "S_canon": fc["S_canon"], "J": fc["J"],
                "sum_WJ": fc["sum_WJ"], "source": source,
                "thm4_3_ok": fc["thm4_3_ok"], "mono": fc["all_mono_cert"],
            }
        if not fc["Ec2J_inc"]:
            stats["n_Ec2J_fail"] += 1
        if not fc["EU2J_inc"]:
            stats["n_EU2J_fail"] += 1
        if not fc["thm4_3_ok"]:
            stats["n_thm4_3_fail"] += 1
            if not fc["cond_last_pos"]:
                stats["n_last_pos_fail"] += 1
            if not fc["cond_no_drop"]:
                stats["n_no_drop_fail"] += 1
            if not fc["cond_sum_clause"]:
                stats["n_sum_clause_fail"] += 1
            wit = {
                "k": k, "K": K_t, "a": a, "Y": Y,
                "S_canon": fc["S_canon"], "S_raw": fc["S_raw"],
                "J": fc["J"], "Ec2J": fc["Ec2J"], "EU2J": fc["EU2J"],
                "sum_WJ": fc["sum_WJ"], "dS_dR": fc["dS_dR"],
                "cond_last_pos": fc["cond_last_pos"],
                "cond_no_drop": fc["cond_no_drop"],
                "drop_pair": fc["drop_pair"],
                "cond_sum_clause": fc["cond_sum_clause"],
                "active_c1": fc["active_c1"], "Ks_minus_d": fc["Ks_minus_d"],
                "raw_eq_canon": fc["raw_eq_canon"], "mono": fc["all_mono_cert"],
                "source": source,
            }
            if stats["best_viol_witness"] is None or fc["J"][-1] < stats["best_viol_witness"]["J"][-1]:
                stats["best_viol_witness"] = wit
            if (not fc["cond_no_drop"]) and stats["best_nonmono_pair_viol"] is None:
                stats["best_nonmono_pair_viol"] = wit
        return fc

    # (A) Random sampling (both near-staircase and skewed-a)
    for t in range(n_rand):
        if local_only:
            a = [float(np.clip(x * math.exp(rng.normal(0, 0.12)), 0.01, 0.5)) for x in a_cur]
            s = float(np.clip((1.0 - x_cur) * math.exp(rng.normal(0, 0.12)), 0.02, 0.25))
            R = [float(rng.uniform(0.95, 1.0)) for _ in range(m - 1)]
        else:
            mode = t % 4
            if mode == 0:
                # Near staircase a, moderate off-diag R
                a = [float(np.clip(x * math.exp(rng.normal(0, 0.35)), 1e-3, 0.65)) for x in a_cur]
                s = float(np.clip((1.0 - x_cur) * math.exp(rng.normal(0, 0.30)), 0.02, 0.30))
                R = [float(rng.uniform(0.85, 1.0)) for _ in range(m - 1)]
            elif mode == 1:
                # Tiny a_1, rest near a_D^(k-1)
                a1 = 10.0 ** float(rng.uniform(-3.0, -0.9))
                rest = [float(np.clip(x * math.exp(rng.normal(0, 0.3)), 0.01, 0.70)) for x in a_prev]
                a = [a1] + rest
                s = float(rng.uniform(0.03, 0.25))
                R = [float(rng.uniform(0.75, 1.0)) for _ in range(m - 1)]
            elif mode == 2:
                # Geometric skew a_1 << ... << a_m
                a1 = 10.0 ** float(rng.uniform(-3.0, -1.0))
                am = float(rng.uniform(0.20, 0.60))
                ratio = (am / a1) ** (1.0 / (m - 1))
                a = [float(np.clip(a1 * (ratio ** i) * math.exp(rng.normal(0, 0.2)), 1e-3, 0.75)) for i in range(m)]
                s = float(rng.uniform(0.03, 0.28))
                R = [float(rng.uniform(0.75, 1.0)) for _ in range(m - 1)]
            else:
                # Wide uniform-ish hazards
                a = [float(np.clip(10.0 ** rng.uniform(-2.0, -0.35), 1e-3, 0.65)) for _ in range(m)]
                s = float(rng.uniform(0.03, 0.30))
                R = [float(rng.uniform(0.75, 1.0)) for _ in range(m - 1)]
        Y = [1.0 - s]
        for ri in R:
            Y.append(Y[-1] * ri)
        check_point(a, Y, f"rand_{mode if not local_only else 'loc'}")

    # (B) Adversarial optimization minimizing J_{k-1}^(k) subject to S >= S_thresh & active ordered
    for tr in range(n_opt):
        if local_only:
            a0 = [float(np.clip(x * math.exp(rng.normal(0, 0.10)), 0.01, 0.45)) for x in a_cur]
            s0 = float(np.clip((1.0 - x_cur) * math.exp(rng.normal(0, 0.10)), 0.02, 0.22))
            R0 = [float(rng.uniform(0.95, 0.999)) for _ in range(m - 1)]
        else:
            if tr < n_opt // 2:
                a1 = 10.0 ** float(rng.uniform(-3.0, -1.0))
                if tr % 2 == 0:
                    rest = [float(np.clip(x * math.exp(rng.normal(0, 0.25)), 0.02, 0.68)) for x in a_prev]
                else:
                    am = float(rng.uniform(0.28, 0.60))
                    ratio = (am / a1) ** (1.0 / (m - 1))
                    rest = [float(np.clip(a1 * (ratio ** i), 1e-3, 0.72)) for i in range(1, m)]
                a0 = [a1] + rest
            elif tr < 3 * n_opt // 4:
                # Reverse skew check too: large a_1, small a_m!
                a0 = [float(rng.uniform(0.25, 0.55))] + [float(rng.uniform(0.02, 0.25)) for _ in range(m - 1)]
            else:
                a0 = [float(np.clip(x * math.exp(rng.normal(0, 0.45)), 0.005, 0.65)) for x in a_cur]
            s0 = float(rng.uniform(0.04, 0.25))
            R0 = [float(rng.uniform(0.80, 0.995)) for _ in range(m - 1)]

        def obj_jlast(z):
            a = [1.0 / (1.0 + math.exp(-float(np.clip(z[i], -12.0, 12.0)))) for i in range(m)]
            if local_only:
                if any(abs(a[i] / a_cur[i] - 1.0) > 0.25 for i in range(m)):
                    return 1e5
            else:
                if any(ai < 1e-4 or ai > 0.85 for ai in a):
                    return 1e5
            s = 1.0 / (1.0 + math.exp(-float(np.clip(z[m], -12.0, 12.0))))
            if s < 0.005 or s > 0.60:
                return 1e5
            Y = [1.0 - s]
            for ri in range(m - 1):
                r = 1.0 / (1.0 + math.exp(-float(np.clip(z[m + 1 + ri], -12.0, 12.0))))
                if local_only and r < 0.90:
                    return 1e5
                Y.append(Y[-1] * r)
            rr = eval_ordered_raw_and_J(a, Y, K_t)
            if rr is None or not rr["active_c1"]:
                return 1e5
            if rr["S_raw"] < S_thresh:
                return 100.0 * (S_thresh - rr["S_raw"]) + 50.0
            # Penalize tiny Ks-d slightly so we stay strictly active
            return rr["J"][-1]

        z0 = np.array(
            [math.log(ai / (1.0 - ai)) for ai in a0]
            + [math.log(s0 / (1.0 - s0))]
            + [math.log(ri / (1.0 - ri)) for ri in R0]
        )
        res = minimize(obj_jlast, z0, method="Nelder-Mead", options={"maxiter": 260})
        z = res.x
        a = [1.0 / (1.0 + math.exp(-float(np.clip(z[i], -12.0, 12.0)))) for i in range(m)]
        s = 1.0 / (1.0 + math.exp(-float(np.clip(z[m], -12.0, 12.0))))
        Y = [1.0 - s]
        for ri in range(m - 1):
            r = 1.0 / (1.0 + math.exp(-float(np.clip(z[m + 1 + ri], -12.0, 12.0))))
            Y.append(Y[-1] * r)
        check_point(a, Y, f"opt_jlast_{tr}")

        # Also check a second objective for k >= 4: violate no-drop or sum_clause!
        if k >= 4 and tr < 4 and not local_only:
            def obj_drop(z):
                a = [1.0 / (1.0 + math.exp(-float(np.clip(z[i], -12.0, 12.0)))) for i in range(m)]
                if any(ai < 1e-4 or ai > 0.85 for ai in a):
                    return 1e5
                s = 1.0 / (1.0 + math.exp(-float(np.clip(z[m], -12.0, 12.0))))
                if s < 0.005 or s > 0.60:
                    return 1e5
                Y = [1.0 - s]
                for ri in range(m - 1):
                    r = 1.0 / (1.0 + math.exp(-float(np.clip(z[m + 1 + ri], -12.0, 12.0))))
                    Y.append(Y[-1] * r)
                rr = eval_ordered_raw_and_J(a, Y, K_t)
                if rr is None or not rr["active_c1"]:
                    return 1e5
                if rr["S_raw"] < S_thresh:
                    return 100.0 * (S_thresh - rr["S_raw"]) + 50.0
                # Try to push some earlier J_i1 > 0 and some later J_i2 <= 0!
                best_gap = 1e4
                for i1 in range(m):
                    for i2 in range(i1 + 1, m):
                        # Want J[i1] > 0 and J[i2] < 0 -> minimize max(-J[i1], J[i2])
                        g = max(-rr["J"][i1], rr["J"][i2])
                        if g < best_gap:
                            best_gap = g
                return best_gap

            res2 = minimize(obj_drop, z0, method="Nelder-Mead", options={"maxiter": 260})
            z = res2.x
            a = [1.0 / (1.0 + math.exp(-float(np.clip(z[i], -12.0, 12.0)))) for i in range(m)]
            s = 1.0 / (1.0 + math.exp(-float(np.clip(z[m], -12.0, 12.0))))
            Y = [1.0 - s]
            for ri in range(m - 1):
                r = 1.0 / (1.0 + math.exp(-float(np.clip(z[m + 1 + ri], -12.0, 12.0))))
                Y.append(Y[-1] * r)
            check_point(a, Y, f"opt_drop_{tr}")

    # Also test if the min_J_last witness breaks H2d!
    if stats["min_J_last_witness"] is not None:
        w = stats["min_J_last_witness"]
        Sd_P, _ = real_sup_diag(w["a"], K_t, allow_above_1=True, n_grid=64)
        w["sup_diag_0_1overP1"] = Sd_P
        w["h2d_broken"] = w["S_canon"] > Sd_P + 1e-10
    if stats["best_viol_witness"] is not None:
        w = stats["best_viol_witness"]
        Sd_P, _ = real_sup_diag(w["a"], K_t, allow_above_1=True, n_grid=64)
        w["sup_diag_0_1overP1"] = Sd_P
        w["h2d_broken"] = w["S_canon"] > Sd_P + 1e-10

    return stats


# ---------------------------------------------------------------------------
# Part 1d: Adversarial H4 stress test (k = 3..8) under skewed a_1 & off-diagonal Y
# ---------------------------------------------------------------------------

def stress_test_h4(k_list: List[int], K_exact_map: Dict[int, float], bench: Dict, rng: np.random.Generator) -> List[Dict]:
    print("\n=== [1d] Adversarial H4 stress test (k=3..8) under skewed a_1, off-diagonal, and bypasses ===")
    results = []
    for k in k_list:
        m = k - 1
        K_t = K_exact_map[k]
        a_cur = bench[str(k)]["a_float"]
        x_cur = bench[str(k)]["x_float"]
        a_prev = bench[str(k - 1)]["a_float"] if str(k - 1) in bench else a_cur[1:]
        x_prev = bench[str(k - 1)]["x_float"] if str(k - 1) in bench else x_cur

        best_S = -1.0
        best_info = None
        t0 = time.time()

        # Quick sanity baseline
        S_base = ck.float_score_aY(a_cur, [x_cur] * m, K_t, n_grid=96)
        n_evals = 0

        def eval_cand(a: List[float], Y: List[float], tag: str, ng: int = 48):
            nonlocal best_S, best_info, n_evals
            s_obj = ck.float_seller_from_aY(a, Y)
            if s_obj is None:
                return -1.0
            S = ck.FloatCanonicalEnv(s_obj, K_t, n_grid=ng).score()[0]
            n_evals += 1
            if S > best_S:
                # Re-verify with finer grid
                S_fine = ck.FloatCanonicalEnv(s_obj, K_t, n_grid=128).score()[0]
                if S_fine > best_S:
                    best_S = S_fine
                    best_info = {"a": list(a), "Y": list(Y), "S_fine": S_fine, "tag": tag}
            return S

        # (1) Skewed a_1 -> 0 multi-start Nelder-Mead / Powell (ordered Y)
        n_restarts = 14 if k <= 6 else 10
        for tr in range(n_restarts):
            if tr < 4:
                a1 = 10.0 ** float(rng.uniform(-4.5, -1.5))
                a0 = [a1] + [float(np.clip(x * math.exp(rng.normal(0, 0.25)), 1e-3, 0.6)) for x in a_prev]
                s0 = float(np.clip((1.0 - x_prev) * rng.uniform(0.7, 1.3), 0.01, 0.25))
                R0 = [float(rng.uniform(0.85, 0.999)) for _ in range(m - 1)]
            elif tr < 8:
                a1 = 10.0 ** float(rng.uniform(-3.5, -1.0))
                am = float(rng.uniform(0.15, 0.55))
                ratio = (am / a1) ** (1.0 / (m - 1))
                a0 = [float(np.clip(a1 * (ratio ** i), 1e-4, 0.7)) for i in range(m)]
                s0 = float(rng.uniform(0.03, 0.22))
                R0 = [float(rng.uniform(0.80, 0.999)) for _ in range(m - 1)]
            else:
                a0 = [float(np.clip(x * math.exp(rng.normal(0, 0.35)), 1e-4, 0.6)) for x in a_cur]
                s0 = float(np.clip((1.0 - x_cur) * math.exp(rng.normal(0, 0.35)), 0.01, 0.25))
                R0 = [float(rng.uniform(0.88, 0.999)) for _ in range(m - 1)]

            def obj_ord(z):
                a = [1.0 / (1.0 + math.exp(-float(np.clip(z[i], -14.0, 14.0)))) for i in range(m)]
                if any(ai < 1e-5 or ai > 0.85 for ai in a):
                    return 10.0
                s = 1.0 / (1.0 + math.exp(-float(np.clip(z[m], -14.0, 14.0))))
                Y = [1.0 - s]
                for ri in range(m - 1):
                    r = 1.0 / (1.0 + math.exp(-float(np.clip(z[m + 1 + ri], -14.0, 14.0))))
                    Y.append(Y[-1] * r)
                s_obj = ck.float_seller_from_aY(a, Y)
                if s_obj is None:
                    return 10.0
                return -ck.FloatCanonicalEnv(s_obj, K_t, n_grid=40).score()[0]

            z0 = np.array(
                [math.log(ai / (1.0 - ai)) for ai in a0]
                + [math.log(s0 / (1.0 - s0))]
                + [math.log(ri / (1.0 - ri)) for ri in R0]
            )
            res = minimize(obj_ord, z0, method="Nelder-Mead", options={"maxiter": 280 if k <= 6 else 180})
            z = res.x
            a = [1.0 / (1.0 + math.exp(-float(np.clip(z[i], -14.0, 14.0)))) for i in range(m)]
            s = 1.0 / (1.0 + math.exp(-float(np.clip(z[m], -14.0, 14.0))))
            Y = [1.0 - s]
            for ri in range(m - 1):
                Y.append(Y[-1] / (1.0 + math.exp(-float(np.clip(z[m + 1 + ri], -14.0, 14.0)))))
            eval_cand(a, Y, f"skew_ord_{tr}", ng=64)

        # (2) Unrestricted bypass optimization (allowing Y_i < Y_{i+1} and Y_i > 1)
        for tr in range(8 if k <= 6 else 4):
            if tr < 4:
                a0 = [float(np.clip(x * math.exp(rng.normal(0, 0.25)), 1e-4, 0.6)) for x in a_cur]
                Y0 = [float(np.clip(x_cur * math.exp(rng.normal(0, 0.08)), 0.5, 1.05)) for _ in range(m)]
            else:
                a1 = 10.0 ** float(rng.uniform(-4.0, -1.5))
                a0 = [a1] + [float(np.clip(x * math.exp(rng.normal(0, 0.25)), 1e-3, 0.6)) for x in a_prev]
                Y0 = [float(rng.uniform(0.6, 1.02))] + [float(np.clip(x_prev * math.exp(rng.normal(0, 0.06)), 0.6, 1.02)) for _ in range(m - 1)]
            if ck.float_seller_from_aY(a0, Y0) is None:
                continue

            def obj_byp(z):
                a = [1.0 / (1.0 + math.exp(-float(np.clip(z[i], -14.0, 14.0)))) for i in range(m)]
                if any(ai < 1e-5 or ai > 0.85 for ai in a):
                    return 10.0
                Y = [math.exp(float(np.clip(z[m + i], -4.0, 0.4))) for i in range(m)]
                s_obj = ck.float_seller_from_aY(a, Y)
                if s_obj is None:
                    return 10.0
                return -ck.FloatCanonicalEnv(s_obj, K_t, n_grid=36).score()[0]

            z0 = np.array([math.log(ai / (1.0 - ai)) for ai in a0] + [math.log(yi) for yi in Y0])
            res = minimize(obj_byp, z0, method="Nelder-Mead", options={"maxiter": 260 if k <= 6 else 160})
            z = res.x
            a = [1.0 / (1.0 + math.exp(-float(np.clip(z[i], -14.0, 14.0)))) for i in range(m)]
            Y = [math.exp(float(np.clip(z[m + i], -4.0, 0.4))) for i in range(m)]
            eval_cand(a, Y, f"bypass_{tr}", ng=64)

        elapsed = time.time() - t0
        viol = best_S > 1.0 + 1e-12
        print(
            f"  k={k} K={K_t:.12f} ({elapsed:.1f}s): baseline={S_base:.12f}, "
            f"best_S={best_S:.12f} (diff={best_S - 1.0:+.3e}), tag={best_info['tag']}, viol={viol}"
        )
        results.append({
            "k": k, "K_tested": K_t, "S_baseline": S_base, "best_S": best_S,
            "best_diff_from_1": best_S - 1.0, "best_info": best_info, "viol": viol,
        })
    return results


def main() -> None:
    t_start = time.time()
    rng = np.random.default_rng(202612192)
    w_data = json.loads((HERE / "witnesses_k8_9_10.json").read_text())
    bench = w_data["benchmarks_k3_to_k10_float"]
    K_D = {int(ks): rec["K_float"] for ks, rec in bench.items()}
    # Exact upper-bound K values from repo witnesses (for k=4..8) and float opt for k=3
    K_exact_map = {
        3: K_D[3],
        4: K_D[4],
        5: K_D[5],
        6: K_D[6],
        7: K_D[7],
        8: w_data["exact_verified_witnesses"]["8"]["K_upper_float"],
    }
    K_D[2] = 6.729031554449

    self_check_J()

    results: Dict = {"K_D": K_D}

    # Part 1b: k=3 interior peak
    results["k3_peak"] = analyze_k3_peak()

    # Part 1a: Skewed a_1 -> 0 H2d attack at k=4 (inside (K_D^(4), K_D^(3))) and k=5 (inside (K_D^(5), K_D^(4)))
    k4_K_list = [5.25, 5.40, 5.50, 5.55, 5.58, 5.60, 5.61, 5.62, 5.635, 5.645, 5.649]
    results["h2d_skew_k4"] = attack_h2d_skew(4, k4_K_list, K_D, bench, rng, n_restarts=28)

    k5_K_list = [5.05, 5.12, 5.15, 5.160, 5.165, 5.168]
    results["h2d_skew_k5"] = attack_h2d_skew(5, k5_K_list, K_D, bench, rng, n_restarts=28)

    # Also locate k=3 exact H2d onset K_crit inside (K_D^(3), K_D^(2))
    k3_K_list = [5.66, 5.75, 5.85, 5.95, 6.00, 6.05, 6.08, 6.10, 6.20, 6.50]
    results["h2d_skew_k3"] = attack_h2d_skew(3, k3_K_list, K_D, bench, rng, n_restarts=20)

    # Part 1c: Critical K-band mapping for Theorem 4(3) (k = 3, 4, 5, 6, 7)
    print("\n=== [1c] Mapping critical K-band for Theorem 4(3) (Single-Crossing of J^(k)) ===")
    band_results: Dict[str, List[Dict]] = {}
    for k in (3, 4, 5, 6, 7):
        Kd_lo = K_D[k]
        Kd_hi = K_D[k - 1]
        gap = Kd_hi - Kd_lo
        # Grid of K values: Kd_lo (with S>=0.999), and fractions of gap (with S>=1.0 and S>=0.999)
        fracs = [0.0, 0.01, 0.05, 0.15, 0.30, 0.50, 0.70, 0.85, 0.92, 0.97, 0.99]
        print(f"\n  --- k = {k}: (K_D^({k})={Kd_lo:.6f}, K_D^({k-1})={Kd_hi:.6f}), gap={gap:.6f} ---")
        k_rows = []
        for fr in fracs:
            K_t = Kd_lo + fr * gap
            s_thr = 0.999 if fr == 0.0 else 1.0
            st = attack_thm4_3_at_K(
                k, K_t, s_thr, bench, rng,
                n_rand=160 if k <= 5 else 100,
                n_opt=12 if k <= 5 else 8,
                local_only=False,
            )
            # For fr=0.05,0.50,0.85 also check S>=0.999 at fr=0.01? Do quick note on local-only at fr=0.0,0.50,0.97
            loc_fail = None
            if fr in (0.0, 0.50, 0.97):
                st_loc = attack_thm4_3_at_K(
                    k, K_t, s_thr, bench, rng,
                    n_rand=60, n_opt=6, local_only=True,
                )
                loc_fail = st_loc["n_thm4_3_fail"]
            st["local_thm4_3_fail"] = loc_fail
            vw = st["best_viol_witness"]
            vstr = (
                f"FAIL({st['n_thm4_3_fail']}/{st['n_active']}: last={st['n_last_pos_fail']},drop={st['n_no_drop_fail']},sum={st['n_sum_clause_fail']}; "
                f"minJ_last={st['min_J_last']:+.4f}, h2d_b={vw['h2d_broken']}, S={vw['S_canon']:.5f}, a={[round(x,4) for x in vw['a']]})"
                if st["n_thm4_3_fail"] > 0
                else f"OK(0/{st['n_active']}; minJ_last={st['min_J_last']:+.4f})"
            )
            print(
                f"    fr={fr:4.2f} K={K_t:.5f} S>={s_thr:.3f}: {vstr} | "
                f"Ec2J_fail={st['n_Ec2J_fail']} EU2J_fail={st['n_EU2J_fail']} mono={st['n_raw_mono']}/{st['n_active']} loc_fail={loc_fail}"
            )
            k_rows.append(st)
        band_results[str(k)] = k_rows
    results["thm4_3_bands"] = band_results

    # Also test S >= 0.999 at K = K_D^(k) + 0.0005? No, already tested fr=0.0 with S>=0.999.
    # Let's specifically check if Theorem 4(3) fails for S >= 0.999 at K = K_D^(k) with tiny a_1!

    # Part 1d: H4 stress test k = 3..8
    results["h4_stress"] = stress_test_h4([3, 4, 5, 6, 7, 8], K_exact_map, bench, rng)

    out_path = HERE / "wave2_results.json"
    out_path.write_text(json.dumps(results, indent=2))
    print(f"\nDone in {time.time() - t_start:.1f}s. Saved {out_path}")


if __name__ == "__main__":
    main()
