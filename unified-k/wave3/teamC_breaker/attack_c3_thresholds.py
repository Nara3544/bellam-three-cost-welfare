#!/usr/bin/env python3
"""(C3) Map exact breakdown thresholds near K_D^(k) for k = 3, 4, 5, 6, 7, 8.

Probes K = K_D^(k) + delta for delta in {1e-1, 1e-2, 1e-3, 1e-4, 0} (filtered to K < K_D^(k-1))
plus finer continuation in delta (down to 1e-5) for any property that breaks near K_D^(k)!
Tests aggressive pinch pairs (a_r -> 1e-5), skewed a_1 -> 1e-5, and near-boundary perturbations
constrained to: ordered Y (1 > Y_1 >= ... >= Y_{k-1} > 0), active first cost (s > d/K),
S(a, Y; K) >= 1 (and S >= 1 - 1e-5 at delta=0), and n_raw == n_K (except when testing #4 n_raw' >= 0).

Properties tracked:
  1. Thm4_3   : Theorem 4(3) single-crossing of J^(k) (last, no_drop, sum)
  2. EU2J_mono: strict increase of E(U_j)^2 J_j^(k)
  3. Ec2J_mono: strict increase of E(c_j)^2 J_j^(k)
  4. nraw_mono: n_raw' >= 0 on [s, U_{k-1}] (checked on valid ordered active sellers with S_canon >= 1)
  5. H2d      : sup_{bar Y in (0, 1)} S(a, bar Y; K) >= S(a, Y; K)

Saves results and tightest witnesses to c3_results.json for exact Fraction verification.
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
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
BREAKER_DIR = HERE.parent.parent / "breaker"
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(BREAKER_DIR))
import canonical_k as ck  # noqa: E402


# ---------------------------------------------------------------------------
# Fast exact ordered n_raw, n_raw', J^(k), E(c_j)^2 J_j, E(U_j)^2 J_j
# ---------------------------------------------------------------------------

def eval_raw_and_deriv_ordered(seller, K: float, v: float, row: Optional[int] = None) -> Tuple[float, float]:
    """Evaluate raw n_raw(v) and rational derivative n_raw'(v) for an ordered seller."""
    k, a, Y, P, q, c, F, f, fc_pref, M, d, w, Fbar = seller
    ell = d / K
    if v <= ell:
        return 0.0, 0.0
    if row is None:
        # Left-limit row: largest j with c[j-1] < v
        j = bisect_right(c, v)
        while j > 1 and c[j - 1] >= v:
            j -= 1
    else:
        j = row
    if j <= 1:
        return K - d / v, d / (v * v)
    Ev = v * F[j - 1] - fc_pref[j]
    if Ev <= 0.0:
        return 0.0, 0.0
    sh = 0.0
    sh_d = 0.0
    for l in range(1, j):
        al = a[l - 1]
        rho = al / (1.0 - al)
        tl = c[l] - rho * (v - c[l])
        if tl <= ell:
            nc, npc = 0.0, 0.0
        else:
            # Since seller is ordered, tl in [c_{l-1}, c_l), so row=l!
            nc, npc = eval_raw_and_deriv_ordered(seller, K, tl, row=l)
        sh += f[l] * (v - c[l]) * nc
        sh_d += f[l] * (nc - (v - c[l]) * rho * npc)
    nv = K + (sh - M) / Ev
    npv = ((K - nv) * F[j - 1] + sh_d) / Ev
    return nv, npv


def compute_raw_info(seller, K: float, n_pts_per_seg: int = 36) -> Dict:
    """Compute S_raw, J^(k), E(c_j)^2 J_j, E(U_j)^2 J_j, min n_raw' on [s, U_{k-1}]."""
    k, a, Y, P, q, c, F, f, fc_pref, M, d, w, Fbar = seller
    m = k - 1
    s = 1.0 - Y[0]
    ell = d / K
    if s <= ell + 1e-13:
        return {"active": False}
    U = [0.0] + [1.0 - P[i - 1] * Y[i - 1] for i in range(1, k)]

    # Build full descending binary tree T_k^full (2^{k-1} nodes)
    # Accumulate the 3 brackets of eq. (5)
    b1 = [0.0] * (m + 1)  # (1+Y)n
    b2 = [0.0] * (m + 1)  # D/lam
    b3 = [0.0] * (m + 1)  # w n'
    S_raw = 0.0
    sum_all_w = 0.0

    # Stack entries: (v_w, w_w, last_w) where root is (1.0, 1.0, m+1)
    # Store nonroot nodes to accumulate sum_{w != ()} w_w
    def visit(v_w: float, w_w: float, last_w: int, is_root: bool) -> None:
        nonlocal S_raw, sum_all_w
        for l in range(1, last_w):
            al = a[l - 1]
            rho = al / (1.0 - al)
            tl = c[l] - rho * (v_w - c[l])
            El = tl * F[l - 1] - fc_pref[l]
            if El <= 0.0:
                continue
            wl = w_w * f[l] * (v_w - c[l]) / El
            nl, npl = eval_raw_and_deriv_ordered(seller, K, tl, row=l)
            if is_root:
                S_raw += f[l] * (1.0 - c[l]) * nl
                b1[l] += nl
                b3[l] += ((1.0 - c[l]) / (1.0 - al)) * npl
            else:
                b1[l] += w_w * nl
                b3[l] += w_w * ((v_w - c[l]) / (1.0 - al)) * npl
            sum_all_w += wl
            # Contribution of this nonroot node u=(w, l) to all j < last(u) = l!
            if l > 1:
                add_b2 = wl * (K - nl)
                for j in range(1, l):
                    b2[j] += add_b2
                visit(tl, wl, l, False)

    visit(1.0, 1.0, m + 1, True)
    J = [b1[j] + sum_all_w + b2[j] - b3[j] for j in range(1, m + 1)]
    W = [a[j - 1] * Y[j - 1] for j in range(1, m + 1)]
    sum_WJ = sum(W[i] * J[i] for i in range(m))

    # E(c_j) and E(U_j)
    Ec = [c[j] * F[j - 1] - fc_pref[j] for j in range(1, m + 1)]
    EU = [U[j] * F[j - 1] - fc_pref[j] for j in range(1, m + 1)]
    Ec2J = [Ec[i] * Ec[i] * J[i] for i in range(m)]
    EU2J = [EU[i] * EU[i] * J[i] for i in range(m)]

    # Check Theorem 4(3)
    fail_last = J[-1] <= 0.0
    fail_nodrop = any(J[i1] > 0.0 >= J[i2] for i1 in range(m) for i2 in range(i1 + 1, m))
    fail_sum = (sum_WJ >= 0.0) and any(J[r] <= 0.0 for r in range(1, m)) and (J[0] >= 0.0)
    fail_thm43 = fail_last or fail_nodrop or fail_sum

    fail_EU2J = any(EU2J[i] >= EU2J[i + 1] for i in range(m - 1))
    fail_Ec2J = any(Ec2J[i] >= Ec2J[i + 1] for i in range(m - 1))

    # Check n_raw' >= 0 on [s, U_{k-1}] (and verify monotone values)
    min_np = float("inf")
    min_np_u = s
    # Also track any non-monotone pair n_raw(u1) > n_raw(u2)
    max_dip = 0.0
    for j in range(2, k):
        lo = max(s, c[j - 1])
        hi = min(U[m], c[j])
        if hi <= lo + 1e-15:
            continue
        eps = 1e-7 * (hi - lo)
        us = np.linspace(lo + eps, hi - eps, n_pts_per_seg)
        prev_n = -1.0
        for u in us:
            nu, npu = eval_raw_and_deriv_ordered(seller, K, float(u), row=j)
            if npu < min_np:
                min_np = npu
                min_np_u = float(u)
            if prev_n - nu > max_dip:
                max_dip = prev_n - nu
            if nu > prev_n:
                prev_n = nu
    # Also include right endpoint U_m if U_m > c_1
    fail_nraw = (min_np < -1e-7) or (max_dip > 1e-9)

    return {
        "active": True,
        "S_raw": S_raw,
        "J": J,
        "W": W,
        "sum_WJ": sum_WJ,
        "Ec2J": Ec2J,
        "EU2J": EU2J,
        "fail_thm43": fail_thm43,
        "fail_last": fail_last,
        "fail_nodrop": fail_nodrop,
        "fail_sum": fail_sum,
        "fail_EU2J": fail_EU2J,
        "fail_Ec2J": fail_Ec2J,
        "min_np": min_np,
        "min_np_u": min_np_u,
        "max_dip": max_dip,
        "fail_nraw": fail_nraw,
    }


def sup_diag_score(a: List[float], K: float, n_pts: int = 72) -> Tuple[float, float]:
    """Compute sup_{bar Y in (0, 1)} S(a, [bar Y]*m; K) accurately (no 1-ULP tie loss!)."""
    m = len(a)
    P = [1.0] * (m + 1)
    for i in range(m):
        P[i + 1] = P[i] * (1.0 - a[i])
    q = P[m]
    A = sum(a)
    # Active condition K*(1 - Y) >= d = (1/q - 1) - A*Y <=> Y <= (K - 1/q + 1) / (K - A)
    # Note 1/q - 1 >= A, so upper bound Y_hi < 1!
    invq_m1 = 1.0 / q - 1.0
    if K <= A:
        return 0.0, 0.5
    y_max = min(1.0 - 1e-8, (K - invq_m1) / (K - A))
    if y_max <= 1e-6:
        return 0.0, 0.5

    def eval_y(y: float) -> float:
        if not (1e-7 < y < 1.0):
            return -1.0
        st = ck.float_seller_from_aY(a, [y] * m)
        if st is None:
            return -1.0
        # Exact diagonal tree raw evaluation if monotone; else FloatCanonicalEnv
        info = eval_diag_raw_S(st, K)
        if info[1]:  # monotone verified
            return info[0]
        env = ck.FloatCanonicalEnv(st, K, n_grid=96)
        return env.score()[0]

    def eval_diag_raw_S(st, K_val: float) -> Tuple[float, bool]:
        # Check quick monotonicity on [s, U_m]
        k_, a_, Y_, P_, q_, c_, F_, f_, fc_p, M_, d_, w_, Fb_ = st
        s_ = 1.0 - Y_[0]
        if s_ <= d_ / K_val + 1e-13:
            return 0.0, True
        # Fast direct staircase tree sum (exact, zero tie loss!)
        S_val = 0.0
        stack = [(1.0, 1.0, m + 1, True)]
        while stack:
            vw, ww, lw, isr = stack.pop()
            max_l = lw if isr else lw - 1
            for l in range(1, max_l + 1):
                if not isr and l == lw:
                    continue
                if l >= k_:
                    continue
                al = a_[l - 1]
                tl = c_[l] - al * (vw - c_[l]) / (1.0 - al)
                if tl <= d_ / K_val:
                    continue
                nl, _ = eval_raw_and_deriv_ordered(st, K_val, tl, row=l)
                if isr:
                    S_val += f_[l] * (1.0 - c_[l]) * nl
                    cmax = l - 2
                else:
                    cmax = l - 1
                if cmax >= 1:
                    El = tl * F_[l - 1] - fc_p[l]
                    if El > 0.0:
                        stack.append((tl, ww * f_[l] * (vw - c_[l]) / El, cmax + 1, False))
        # Quick check monotonicity using FloatCanonicalEnv.seg_mono or small sample
        mono_ok = True
        U_m = 1.0 - P_[m - 1] * Y_[m - 1]
        for jj in range(2, k_):
            lo = max(s_, c_[jj - 1])
            hi = min(U_m, c_[jj])
            if hi <= lo + 1e-14:
                continue
            for tfrac in (0.05, 0.25, 0.5, 0.75, 0.95):
                uu = lo + tfrac * (hi - lo)
                _, npu = eval_raw_and_deriv_ordered(st, K_val, uu, row=jj)
                if npu < -1e-8:
                    mono_ok = False
                    break
            if not mono_ok:
                break
        return S_val, mono_ok

    # Sample coarse grid focused near y_max and typical [0.5, y_max]
    ys = sorted(set(
        list(np.linspace(max(1e-4, y_max * 0.1), y_max - 1e-7, n_pts))
        + list(np.linspace(max(1e-4, y_max * 0.75), y_max - 1e-7, 25))
    ))
    vals = [eval_y(float(y)) for y in ys]
    best_idx = int(np.argmax(vals))
    best_s = vals[best_idx]
    best_y = float(ys[best_idx])
    # Refine top 2 local peaks with golden section
    peaks = [best_idx]
    for i in range(1, len(ys) - 1):
        if i != best_idx and vals[i] >= vals[i - 1] and vals[i] >= vals[i + 1]:
            peaks.append(i)
    peaks.sort(key=lambda i: -vals[i])
    phi = 0.6180339887498949
    for pi in peaks[:2]:
        ga = float(ys[max(0, pi - 1)])
        gb = float(ys[min(len(ys) - 1, pi + 1)])
        if gb <= ga:
            continue
        x1 = gb - phi * (gb - ga)
        x2 = ga + phi * (gb - ga)
        f1 = eval_y(x1)
        f2 = eval_y(x2)
        for _ in range(36):
            if f1 < f2:
                ga = x1
                x1, f1 = x2, f2
                x2 = ga + phi * (gb - ga)
                f2 = eval_y(x2)
            else:
                gb = x2
                x2, f2 = x1, f1
                x1 = gb - phi * (gb - ga)
                f1 = eval_y(x1)
        for ux, fx in ((x1, f1), (x2, f2)):
            if fx > best_s:
                best_s = fx
                best_y = ux
    return best_s, best_y


def _self_test_J() -> None:
    print("Self-testing exact ordered J^(k) vs central FD...")
    for k, a, Y, K in [
        (3, [0.03, 0.37], [0.865, 0.820], 6.5),
        (4, [0.02349, 0.24717, 0.12957], [0.88542, 0.87539, 0.87535], 5.635),
        (5, [0.087, 0.113, 0.129, 0.142], [0.902, 0.895, 0.890, 0.888], 5.10),
        (8, [0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.095], [0.916, 0.915, 0.914, 0.913, 0.912, 0.911, 0.910], 4.60),
    ]:
        st = ck.float_seller_from_aY(a, Y)
        info = compute_raw_info(st, K)
        q = st[4]
        h = 1e-7
        max_err = 0.0
        for j in range(k - 1):
            Yp = list(Y); Yp[j] += h
            Ym = list(Y); Ym[j] -= h
            sp = compute_raw_info(ck.float_seller_from_aY(a, Yp), K)["S_raw"]
            sm = compute_raw_and_err = compute_raw_info(ck.float_seller_from_aY(a, Ym), K)["S_raw"]
            J_fd = (sp - sm) / (2.0 * h * q * a[j])
            max_err = max(max_err, abs(J_fd - info["J"][j]))
        assert max_err < 1e-6, f"k={k} J err={max_err}"
    print("  PASS (J^(k) matches FD to < 1e-6 for k=3,4,5,8)")


def probe_k_delta(
    k: int,
    K: float,
    delta: float,
    a_D: np.ndarray,
    s_D: float,
    rng: np.random.Generator,
    n_random: int,
    run_opt: bool = True,
) -> Dict:
    """Probe all 5 properties at (k, K = K_D^(k) + delta)."""
    m = k - 1
    x_D = 1.0 - s_D
    S_thresh = 1.0 - 1e-5 if delta == 0.0 else 1.0

    # Track failures: best = smallest min(a_r) failure, AND largest S / clearest witness
    props = ["Thm4_3", "EU2J_mono", "Ec2J_mono", "nraw_mono", "H2d"]
    res_props: Dict[str, Dict] = {
        p: {"n_fail": 0, "min_a_r": None, "witness": None} for p in props
    }
    n_valid_mono_S = 0
    n_valid_all_S = 0
    n_h2d_checked = 0

    def eval_and_record(a: List[float], Y: List[float], tag: str, check_h2d: bool = False):
        nonlocal n_valid_mono_S, n_valid_all_S, n_h2d_checked
        # Check strict ordering of Y (weakly decreasing) and valid seller
        if not all(0.0 < ai < 1.0 for ai in a):
            return None
        if not (1.0 > Y[0] and all(Y[i] >= Y[i + 1] - 1e-14 and Y[i + 1] > 0.0 for i in range(m - 1))):
            return None
        Y_cl = [Y[0]]
        for i in range(1, m):
            Y_cl.append(min(Y_cl[-1], Y[i]))
        st = ck.float_seller_from_aY(a, Y_cl)
        if st is None:
            return None
        info = compute_raw_info(st, K, n_pts_per_seg=32)
        if not info["active"]:
            return None

        # Check #4 (n_raw' >= 0) on active ordered sellers with S_canon >= S_thresh
        S_val = info["S_raw"]
        if info["fail_nraw"]:
            env = ck.FloatCanonicalEnv(st, K, n_grid=128)
            S_canon = env.score()[0]
            if S_canon >= S_thresh:
                n_valid_mono_S  # unchanged
                n_valid_all_S += 1
                min_ar = min(a)
                rec_p = res_props["nraw_mono"]
                rec_p["n_fail"] += 1
                if rec_p["min_a_r"] is None or min_ar < rec_p["min_a_r"]:
                    rec_p["min_a_r"] = min_ar
                    rec_p["witness"] = {
                        "k": k, "K": K, "delta": delta, "tag": tag,
                        "a": [float(x) for x in a], "Y": [float(x) for x in Y_cl],
                        "S_canon": float(S_canon), "S_raw": float(info["S_raw"]),
                        "min_np": float(info["min_np"]), "min_np_u": float(info["min_np_u"]),
                        "max_dip": float(info["max_dip"]),
                    }
            return info

        if S_val < S_thresh:
            return info

        n_valid_mono_S += 1
        n_valid_all_S += 1
        min_ar = min(a)

        for pname, flag in [
            ("Thm4_3", info["fail_thm43"]),
            ("EU2J_mono", info["fail_EU2J"]),
            ("Ec2J_mono", info["fail_Ec2J"]),
        ]:
            if flag:
                rec_p = res_props[pname]
                rec_p["n_fail"] += 1
                if rec_p["min_a_r"] is None or min_ar < rec_p["min_a_r"]:
                    rec_p["min_a_r"] = min_ar
                    rec_p["witness"] = {
                        "k": k, "K": K, "delta": delta, "tag": tag,
                        "a": [float(x) for x in a], "Y": [float(x) for x in Y_cl],
                        "S": float(S_val),
                        "J": [float(x) for x in info["J"]],
                        "EU2J": [float(x) for x in info["EU2J"]],
                        "Ec2J": [float(x) for x in info["Ec2J"]],
                        "sum_WJ": float(info["sum_WJ"]),
                        "fail_last": info["fail_last"],
                        "fail_nodrop": info["fail_nodrop"],
                        "fail_sum": info["fail_sum"],
                    }

        if check_h2d:
            n_h2d_checked += 1
            sd, yd = sup_diag_score(a, K, n_pts=56)
            if S_val > sd + 1e-9:
                rec_p = res_props["H2d"]
                rec_p["n_fail"] += 1
                if rec_p["min_a_r"] is None or min_ar < rec_p["min_a_r"]:
                    rec_p["min_a_r"] = min_ar
                    rec_p["witness"] = {
                        "k": k, "K": K, "delta": delta, "tag": tag,
                        "a": [float(x) for x in a], "Y": [float(x) for x in Y_cl],
                        "S": float(S_val), "S_diag_sup": float(sd), "bar_Y_opt": float(yd),
                        "margin": float(S_val - sd),
                    }
        return info

    # 1. Targeted structured perturbations: pinch pairs, skewed a_1, near-boundary s
    # Pinch a_r down across a log grid for EVERY r = 0..m-2 (and skewed a_1)
    a_grid = [1e-5, 5e-5, 2e-4, 1e-3, 3e-3, 0.01, 0.025, 0.05]
    # 1a. Push a_r small with compensating bump in a_{r+1} (keep sum(a) roughly similar)
    for r in range(m - 1):
        for ar in a_grid:
            if ar >= a_D[r] * 0.9:
                continue
            a = list(a_D)
            a[r] = ar
            a[r + 1] = min(0.65, float(a_D[r + 1] + (a_D[r] - ar)))
            # Sweep s slightly around s_D and slight drop across (r, r+1)
            for ds in (-0.015, -0.005, 0.0, 0.005, 0.015, 0.03):
                s0 = float(np.clip(s_D + ds, 0.01, 0.45))
                for drop in (0.0, 0.001, 0.01, 0.03):
                    Y = [1.0 - s0 if i <= r else (1.0 - s0) * (1.0 - drop) for i in range(m)]
                    eval_and_record(a, Y, f"pinch_r{r+1}_a{ar}", check_h2d=(drop > 0 and r == 0))

    # 1b. Skewed a_1 with global Y_1 > Y_2.. (classic H2d breaker)
    for a1 in [1e-5, 1e-4, 1e-3, 5e-3, 0.01, 0.02, 0.04]:
        for a2 in [0.12, 0.18, 0.25, 0.35, 0.45]:
            a = list(a_D)
            a[0] = a1
            if m >= 2:
                a[1] = a2
            for s0 in [max(0.02, s_D - 0.03), s_D, min(0.4, s_D + 0.03)]:
                for drop in (0.0, 0.005, 0.02, 0.06, 0.12):
                    Y = [1.0 - s0] + [(1.0 - s0) * (1.0 - drop)] * (m - 1)
                    eval_and_record(a, Y, f"skew_a1_{a1}_a2_{a2}", check_h2d=(drop > 0))

    # 1c. Random near-boundary, pinch-pair, and skewed draws
    for idx in range(n_random):
        mode = idx % 4
        if mode == 0:
            a = list(np.clip(a_D * np.exp(rng.normal(0.0, 0.55, m)), 1e-5, 0.6))
            s0 = float(np.clip(s_D + rng.normal(0.0, 0.04), 0.01, 0.45))
            Rs = np.where(rng.random(m - 1) < 0.35, 1.0, rng.uniform(0.85, 1.0, m - 1))
            Y = [1.0 - s0]
            for rv in Rs:
                Y.append(Y[-1] * float(rv))
            tag = "rand_near"
        elif mode == 1:
            # Forced pinch pair
            a = list(np.clip(a_D * np.exp(rng.normal(0.0, 0.3, m)), 1e-4, 0.5))
            r = int(rng.integers(0, m - 1))
            a[r] = float(10.0 ** rng.uniform(-5.0, -1.3))
            a[r + 1] = float(rng.uniform(a_D[r + 1], min(0.65, a_D[r + 1] + 0.3)))
            s0 = float(np.clip(s_D + rng.normal(0.0, 0.03), 0.01, 0.40))
            drop = float(10.0 ** rng.uniform(-4.0, -1.0)) if rng.random() < 0.7 else 0.0
            Y = [1.0 - s0 if i <= r else (1.0 - s0) * (1.0 - drop) for i in range(m)]
            tag = f"rand_pinch_r{r+1}"
        elif mode == 2:
            # Skewed a_1 with large a_m
            a = list(np.clip(a_D * np.exp(rng.normal(0.0, 0.4, m)), 1e-4, 0.6))
            a[0] = float(10.0 ** rng.uniform(-5.0, -1.2))
            if m >= 2:
                a[1] = float(rng.uniform(0.12, 0.55))
            s0 = float(np.clip(s_D + rng.normal(0.0, 0.04), 0.01, 0.40))
            Y = [1.0 - s0]
            for _ in range(m - 1):
                Y.append(Y[-1] * float(rng.uniform(0.88, 1.0)))
            tag = "rand_skew"
        else:
            # Near-boundary s (close to d/K or high s) with slight non-monotone threat
            a = list(np.clip(a_D * np.exp(rng.normal(0.0, 0.8, m)), 1e-4, 0.65))
            a[0] = float(rng.uniform(0.15, 0.55))  # Large a_1 triggers psi_2 dip (n_raw' < 0)!
            s0 = float(np.clip(s_D + rng.normal(0.0, 0.06), 0.01, 0.45))
            Y = [1.0 - s0]
            for _ in range(m - 1):
                Y.append(Y[-1] * float(rng.uniform(0.85, 1.0)))
            tag = "rand_large_a1"
        eval_and_record(a, Y, tag, check_h2d=(mode in (1, 2) and idx % 3 == 0))

    # 2. Targeted Nelder-Mead optimization for each property that has NOT failed yet (when delta > 0 or always for EU2J/Thm4_3/nraw)!
    if run_opt:
        # 2a. Optimize to break Thm4_3 (maximize min(J_r - J_{r+1}) for each pair r) & EU2J & Ec2J & nraw!
        for r in range(m - 1):
            def obj_drop(u: np.ndarray) -> float:
                aa = [float(x) for x in u[:m]]
                s0 = float(u[m])
                Rs = [float(x) for x in u[m + 1 :]]
                if any(x < 1e-5 or x > 0.7 for x in aa) or not (0.005 < s0 < 0.5):
                    return 100.0
                if any(x < 0.2 or x > 1.0 for x in Rs):
                    return 100.0
                YY = [1.0 - s0]
                for rv in Rs:
                    YY.append(YY[-1] * rv)
                st = ck.float_seller_from_aY(aa, YY)
                if st is None:
                    return 100.0
                inf = compute_raw_info(st, K, n_pts_per_seg=20)
                if not inf["active"]:
                    return 100.0
                pen = 0.0
                if inf["S_raw"] < S_thresh:
                    pen += 200.0 * (S_thresh - inf["S_raw"]) + 0.5
                if inf["fail_nraw"]:
                    pen += 50.0 * max(0.0, -inf["min_np"]) + 0.5
                # Break no_drop (r, r+1): want J[r] > 0 > J[r+1]
                # Minimize max(0, 0.05 - J[r]) + max(0, J[r+1] + 0.05)
                target = max(-inf["J"][r], inf["J"][r + 1])
                return target + pen

            if res_props["Thm4_3"]["n_fail"] == 0:
                a0 = list(a_D)
                a0[r] = min(a0[r], 0.005)
                a0[r + 1] = min(0.5, a0[r + 1] + 0.05)
                u0 = np.array(a0 + [s_D] + [0.995] * (m - 1), dtype=float)
                opt_r = minimize(obj_drop, u0, method="Nelder-Mead", options={"maxiter": 280})
                aa_o = [float(x) for x in opt_r.x[:m]]
                s_o = float(opt_r.x[m])
                YY_o = [1.0 - s_o]
                for rv in opt_r.x[m + 1 :]:
                    YY_o.append(YY_o[-1] * float(rv))
                eval_and_record(aa_o, YY_o, f"opt_thm43_r{r+1}", check_h2d=True)

            # Optimize specifically to break EU2J monotonicity at pair (r, r+1)!
            if res_props["EU2J_mono"]["n_fail"] == 0 and r <= min(2, m - 2):
                def obj_eu2j(u: np.ndarray) -> float:
                    aa = [float(x) for x in u[:m]]
                    s0 = float(u[m])
                    Rs = [float(x) for x in u[m + 1 :]]
                    if any(x < 1e-5 or x > 0.7 for x in aa) or not (0.005 < s0 < 0.5):
                        return 100.0
                    if any(x < 0.2 or x > 1.0 for x in Rs):
                        return 100.0
                    YY = [1.0 - s0]
                    for rv in Rs:
                        YY.append(YY[-1] * rv)
                    st = ck.float_seller_from_aY(aa, YY)
                    if st is None:
                        return 100.0
                    inf = compute_raw_info(st, K, n_pts_per_seg=20)
                    if not inf["active"]:
                        return 100.0
                    pen = 0.0
                    if inf["S_raw"] < S_thresh:
                        pen += 200.0 * (S_thresh - inf["S_raw"]) + 0.5
                    if inf["fail_nraw"]:
                        pen += 50.0 * max(0.0, -inf["min_np"]) + 0.5
                    return (inf["EU2J"][r + 1] - inf["EU2J"][r]) + pen

                a0 = list(a_D)
                a0[r] = min(a0[r], 0.002)
                a0[r + 1] = min(0.5, a0[r + 1] + 0.1)
                u0 = np.array(a0 + [s_D] + [0.995] * (m - 1), dtype=float)
                opt_e = minimize(obj_eu2j, u0, method="Nelder-Mead", options={"maxiter": 280})
                aa_o = [float(x) for x in opt_e.x[:m]]
                s_o = float(opt_e.x[m])
                YY_o = [1.0 - s_o]
                for rv in opt_e.x[m + 1 :]:
                    YY_o.append(YY_o[-1] * float(rv))
                eval_and_record(aa_o, YY_o, f"opt_eu2j_r{r+1}", check_h2d=False)

        # 2b. Optimize to break n_raw' >= 0 (only if not yet broken)
        if res_props["nraw_mono"]["n_fail"] == 0:
            def obj_nraw(u: np.ndarray) -> float:
                aa = [float(x) for x in u[:m]]
                s0 = float(u[m])
                Rs = [float(x) for x in u[m + 1 :]]
                if any(x < 1e-4 or x > 0.8 for x in aa) or not (0.005 < s0 < 0.5):
                    return 100.0
                if any(x < 0.2 or x > 1.0 for x in Rs):
                    return 100.0
                YY = [1.0 - s0]
                for rv in Rs:
                    YY.append(YY[-1] * rv)
                st = ck.float_seller_from_aY(aa, YY)
                if st is None:
                    return 100.0
                inf = compute_raw_info(st, K, n_pts_per_seg=24)
                if not inf["active"]:
                    return 100.0
                pen = 0.0
                if inf["S_raw"] < S_thresh:
                    pen += 50.0 * (S_thresh - inf["S_raw"]) + 0.5
                return inf["min_np"] + pen

            a0 = list(a_D)
            a0[0] = min(0.55, a0[0] * 2.5)
            u0 = np.array(a0 + [s_D] + [0.995] * (m - 1), dtype=float)
            opt_n = minimize(obj_nraw, u0, method="Nelder-Mead", options={"maxiter": 260})
            aa_o = [float(x) for x in opt_n.x[:m]]
            s_o = float(opt_n.x[m])
            YY_o = [1.0 - s_o]
            for rv in opt_n.x[m + 1 :]:
                YY_o.append(YY_o[-1] * float(rv))
            eval_and_record(aa_o, YY_o, "opt_nraw", check_h2d=False)

    return {
        "k": k,
        "K": K,
        "delta": delta,
        "S_thresh": S_thresh,
        "n_valid_mono_S": n_valid_mono_S,
        "n_valid_all_S": n_valid_all_S,
        "n_h2d_checked": n_h2d_checked,
        "properties": res_props,
    }


def main() -> None:
    t0 = time.time()
    _self_test_J()
    rng = np.random.default_rng(20261222)
    w_data = json.loads((BREAKER_DIR / "witnesses_k8_9_10.json").read_text())
    c1_path = HERE / "c1_results.json"
    c1_data = json.loads(c1_path.read_text()) if c1_path.exists() else None

    K_D = {2: 6.729031554449}
    refs = {}
    for k in range(3, 9):
        if c1_data and str(k) in c1_data["refined_staircases"]:
            rk = c1_data["refined_staircases"][str(k)]
            refs[k] = {"a": rk["a"], "s": rk["s"], "K": rk["K"]}
            K_D[k] = rk["K"]
        else:
            b = w_data["benchmarks_k3_to_k10_float"][str(k)]
            refs[k] = {"a": b["a_float"], "s": b["s_float"], "K": b["K_float"]}
            K_D[k] = b["K_float"]

    deltas_base = [1e-1, 1e-2, 1e-3, 1e-4, 0.0]
    results: Dict[str, List[Dict]] = {}
    summary_table = []

    print("\n=== (C3) Probing breakdown thresholds near K_D^(k) for k = 3..8 ===")
    for k in range(3, 9):
        a_D = np.array(refs[k]["a"], dtype=float)
        s_D = float(refs[k]["s"])
        Kd = K_D[k]
        Kprev = K_D[k - 1]
        n_rand = {3: 320, 4: 320, 5: 260, 6: 220, 7: 180, 8: 150}[k]
        k_rows = []
        print(f"\n--- k={k}: K_D={Kd:.8f}, K_prev={Kprev:.8f}, gap={Kprev-Kd:.6f} ---", flush=True)
        for delta in deltas_base:
            K = Kd + delta
            if K >= Kprev - 1e-9:
                print(f"  delta={delta:.0e}: SKIPPED (K={K:.6f} >= K_prev={Kprev:.6f})", flush=True)
                continue
            row = probe_k_delta(k, K, delta, a_D, s_D, rng, n_random=n_rand, run_opt=True)
            k_rows.append(row)
            parts = []
            for p in ("Thm4_3", "EU2J_mono", "Ec2J_mono", "nraw_mono", "H2d"):
                pr = row["properties"][p]
                if pr["n_fail"] > 0:
                    parts.append(f"{p}:{pr['n_fail']}(a>={pr['min_a_r']:.1e})")
                else:
                    parts.append(f"{p}:0")
            print(
                f"  delta={delta:7.1e} K={K:.6f} (valid={row['n_valid_mono_S']:3d}, h2d={row['n_h2d_checked']:2d}): "
                + " | ".join(parts),
                flush=True,
            )
            summary_table.append((k, delta, K, row["n_valid_mono_S"], {p: (row["properties"][p]["n_fail"], row["properties"][p]["min_a_r"]) for p in ("Thm4_3", "EU2J_mono", "Ec2J_mono", "nraw_mono", "H2d")}))
        results[str(k)] = k_rows

    # Extra bisection: if Thm4_3 or EU2J_mono failed at delta=1e-4 (or 1e-2) and NOT at 0, probe 3e-5, 1e-5, 3e-6!
    extra_probes = {}
    print("\n=== (C3b) Ultra-close continuation (delta down to 1e-6) where near-K_D breaks occurred ===")
    for k in range(3, 9):
        k_rows = results[str(k)]
        # Find smallest positive delta with EU2J or Thm4_3 failure
        near_fail = any(
            (r["delta"] > 0 and r["delta"] <= 1e-2)
            and (r["properties"]["Thm4_3"]["n_fail"] > 0 or r["properties"]["EU2J_mono"]["n_fail"] > 0 or r["properties"]["nraw_mono"]["n_fail"] > 0)
            for r in k_rows
        )
        if not near_fail:
            continue
        a_D = np.array(refs[k]["a"], dtype=float)
        s_D = float(refs[k]["s"])
        Kd = K_D[k]
        ex_list = []
        for delta in (3e-3, 3e-4, 3e-5, 1e-5, 1e-6):
            K = Kd + delta
            if K >= K_D[k - 1]:
                continue
            row = probe_k_delta(k, K, delta, a_D, s_D, rng, n_random=100, run_opt=True)
            ex_list.append(row)
            parts = [
                f"{p}:{row['properties'][p]['n_fail']}"
                + (f"(a>={row['properties'][p]['min_a_r']:.1e})" if row["properties"][p]["n_fail"] > 0 else "")
                for p in ("Thm4_3", "EU2J_mono", "Ec2J_mono", "nraw_mono", "H2d")
            ]
            print(f"  k={k} delta={delta:7.1e}: " + " | ".join(parts), flush=True)
        extra_probes[str(k)] = ex_list

    # Also run a targeted pinch continuation for k=3,4,5: test tiny a_r = 1e-6, 1e-5, 1e-4 at delta=0.01, 0.001, 0.0001!
    out = {
        "K_D": {str(k): v for k, v in K_D.items()},
        "results": results,
        "extra_probes": extra_probes,
        "elapsed_sec": time.time() - t0,
    }
    out_path = HERE / "c3_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
