#!/usr/bin/env python3
"""Wave 2 deep targeted scan:
1. Proper 2-phase active-{S >= S_thr} attacks on Theorem 4(3) (all 3 clauses),
   Ec2J, EU2J, and H2d for k = 5, 6, 7 across (K_D^(k), K_D^(k-1)) and at K_D^(k) (S>=0.999).
2. Tight bisection / continuation of the onset K_crit for H2d and Theorem 4(3) at k = 3, 4
   (and k = 5 if broken!).
3. Purification of clean exact-rational counterexample candidates (maximized margins for
   k=4 H2d in-gap, k=4 Thm 4(3) both (-,+,-) and (+,-,+), k=3 low-K Thm 4(3) and (+,-)).
4. Independent Gauss-Legendre quadrature check of Candidate A's K_P(c_j) for k = 3, 4, 5.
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

sys.set_int_max_str_digits(50000)
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import canonical_k as ck  # noqa: E402
import wave2_single_crossing_and_skew as w2  # noqa: E402


def z_to_aY(z: np.ndarray, m: int) -> Tuple[List[float], List[float], float, List[float]]:
    a = [1.0 / (1.0 + math.exp(-float(np.clip(z[i], -12.0, 12.0)))) for i in range(m)]
    s = 1.0 / (1.0 + math.exp(-float(np.clip(z[m], -12.0, 12.0))))
    Y = [1.0 - s]
    R = []
    for ri in range(m - 1):
        r = 1.0 / (1.0 + math.exp(-float(np.clip(z[m + 1 + ri], -12.0, 12.0))))
        R.append(r)
        Y.append(Y[-1] * r)
    return a, Y, s, R


def aY_to_z(a: List[float], s: float, R: List[float]) -> np.ndarray:
    vals = [max(1e-5, min(1.0 - 1e-5, x)) for x in a] + [max(1e-5, min(1.0 - 1e-5, s))] + [
        max(1e-6, min(1.0 - 1e-6, x)) for x in R
    ]
    return np.array([math.log(x / (1.0 - x)) for x in vals])


def phase_push_above(k: int, K_t: float, S_thr: float, z_init: np.ndarray) -> Optional[Tuple[np.ndarray, Dict]]:
    m = k - 1

    def obj(z):
        a, Y, s, _ = z_to_aY(z, m)
        if any(ai < 1e-4 or ai > 0.85 for ai in a) or s < 0.002 or s > 0.65:
            return 10.0
        rr = w2.eval_ordered_raw_and_J(a, Y, K_t)
        if rr is None or not rr["active_c1"]:
            return 10.0
        if rr["S_raw"] >= S_thr + 1e-4:
            return -0.01 - min(rr["S_raw"] - S_thr, 0.05)
        return S_thr + 1e-4 - rr["S_raw"]

    res = minimize(obj, z_init, method="Nelder-Mead", options={"maxiter": 180})
    a, Y, _, _ = z_to_aY(res.x, m)
    rr = w2.eval_ordered_raw_and_J(a, Y, K_t)
    if rr is not None and rr["active_c1"] and rr["S_raw"] >= S_thr:
        return res.x, rr
    return None


def deep_attack_k(k: int, K_t: float, S_thr: float, bench: Dict, rng: np.random.Generator, n_seeds: int = 24) -> Dict:
    m = k - 1
    a_cur = bench[str(k)]["a_float"]
    x_cur = bench[str(k)]["x_float"]
    a_prev = bench[str(k - 1)]["a_float"] if str(k - 1) in bench else [0.3249]
    x_prev = bench[str(k - 1)]["x_float"] if str(k - 1) in bench else 1.0 / (1.0 + 0.57 ** 3)

    best_jlast = float("inf")
    best_jlast_w = None
    best_drop = float("inf")
    best_drop_w = None
    best_h2d = -1e9
    best_h2d_w = None
    n_active = 0
    n_fail = 0
    n_ec2_fail = 0
    n_eu2_fail = 0
    n_mono = 0
    n_nonraw = 0

    def record(a: List[float], Y: List[float], tag: str, check_h2d: bool = False):
        nonlocal best_jlast, best_jlast_w, best_drop, best_drop_w, best_h2d, best_h2d_w
        nonlocal n_active, n_fail, n_ec2_fail, n_eu2_fail, n_mono, n_nonraw
        fc = w2.eval_full_check(a, Y, K_t, n_grid=64)
        if fc is None or not fc["active_c1"] or fc["S_canon"] < S_thr:
            return
        if not fc["raw_eq_canon"]:
            n_nonraw += 1
            return
        n_active += 1
        if fc["all_mono_cert"]:
            n_mono += 1
        if not fc["Ec2J_inc"]:
            n_ec2_fail += 1
        if not fc["EU2J_inc"]:
            n_eu2_fail += 1
        if not fc["thm4_3_ok"]:
            n_fail += 1
        if fc["J"][-1] < best_jlast:
            best_jlast = fc["J"][-1]
            best_jlast_w = {
                "a": a, "Y": Y, "S": fc["S_canon"], "J": fc["J"], "Ec2J": fc["Ec2J"], "EU2J": fc["EU2J"],
                "sum_WJ": fc["sum_WJ"], "ok": fc["thm4_3_ok"], "mono": fc["all_mono_cert"], "tag": tag,
                "drop_pair": fc["drop_pair"], "last": fc["cond_last_pos"], "drop": fc["cond_no_drop"], "sum": fc["cond_sum_clause"],
            }
        # Drop score: min_{i1 < i2} max(-J[i1], J[i2]) (negative means J[i1] > 0 > J[i2]!)
        dg = min(max(-fc["J"][i1], fc["J"][i2]) for i1 in range(m) for i2 in range(i1 + 1, m))
        if dg < best_drop:
            best_drop = dg
            best_drop_w = {
                "a": a, "Y": Y, "S": fc["S_canon"], "J": fc["J"], "Ec2J": fc["Ec2J"], "EU2J": fc["EU2J"],
                "sum_WJ": fc["sum_WJ"], "ok": fc["thm4_3_ok"], "mono": fc["all_mono_cert"], "tag": tag,
                "drop_pair": fc["drop_pair"], "last": fc["cond_last_pos"], "drop": fc["cond_no_drop"], "sum": fc["cond_sum_clause"],
                "drop_score": dg,
            }
        if check_h2d and fc["S_canon"] >= 1.0:
            Sd, yd = w2.real_sup_diag(a, K_t, allow_above_1=True, n_grid=64)
            diff = fc["S_canon"] - Sd
            if diff > best_h2d:
                best_h2d = diff
                best_h2d_w = {
                    "a": a, "Y": Y, "S": fc["S_canon"], "Sd": Sd, "yd": yd, "diff": diff,
                    "J": fc["J"], "mono": fc["all_mono_cert"], "tag": tag,
                }

    for tr in range(n_seeds):
        mode = tr % 6
        if mode == 0:
            # Near staircase a_D^(k)
            a0 = [float(np.clip(x * math.exp(rng.normal(0, 0.2)), 1e-3, 0.6)) for x in a_cur]
            s0 = float(np.clip((1.0 - x_cur) * math.exp(rng.normal(0, 0.15)), 0.02, 0.25))
            R0 = [float(rng.uniform(0.92, 0.999)) for _ in range(m - 1)]
        elif mode == 1:
            # Tiny a_1 + a_D^(k-1)
            a1 = 10.0 ** float(rng.uniform(-3.0, -1.0))
            a0 = [a1] + [float(np.clip(x * math.exp(rng.normal(0, 0.2)), 0.01, 0.65)) for x in a_prev]
            s0 = float(np.clip((1.0 - x_prev) * rng.uniform(0.7, 1.3), 0.03, 0.22))
            R0 = [float(rng.uniform(0.90, 0.999)) for _ in range(m - 1)]
        elif mode == 2:
            # Tiny a_1, large a_2, smaller a_3..a_m (the k=4 killer pattern!)
            a1 = 10.0 ** float(rng.uniform(-2.6, -1.2))
            a2 = float(rng.uniform(0.20, 0.36))
            rest = [float(np.clip(x * rng.uniform(0.5, 1.3), 0.03, 0.25)) for x in a_cur[2:]]
            a0 = [a1, a2] + rest
            s0 = float(rng.uniform(0.08, 0.18))
            R0 = [float(rng.uniform(0.90, 0.995))] + [float(rng.uniform(0.90, 0.999)) for _ in range(m - 2)]
        elif mode == 3:
            # Tiny a_1, tiny a_2, ..., large a_m (the k=3 killer pattern lifted!)
            a0 = [float(np.clip(x * rng.uniform(0.15, 0.6), 1e-3, 0.15)) for x in a_cur[:-1]] + [float(rng.uniform(0.20, 0.45))]
            s0 = float(rng.uniform(0.05, 0.20))
            R0 = [float(rng.uniform(0.90, 0.999)) for _ in range(m - 1)]
        elif mode == 4:
            # Exact staircase baseline (guaranteed active near K_D!)
            a0 = list(a_cur)
            s0 = 1.0 - x_cur
            R0 = [0.995] * (m - 1)
        else:
            # Tiny a_1, larger a_2, smaller a_3..a_m with lower Y_m (for (+,-,+) pattern!)
            a1 = 10.0 ** float(rng.uniform(-2.5, -1.2))
            a2 = float(rng.uniform(0.18, 0.32))
            rest = [float(np.clip(x * rng.uniform(0.7, 1.5), 0.04, 0.30)) for x in a_cur[2:]]
            a0 = [a1, a2] + rest
            s0 = float(rng.uniform(0.08, 0.18))
            R0 = [float(rng.uniform(0.95, 0.999))] * (m - 2) + [float(rng.uniform(0.85, 0.98))]

        z0 = aY_to_z(a0, s0, R0)
        # First check directly, else push into S >= S_thr
        a_t, Y_t, _, _ = z_to_aY(z0, m)
        rr0 = w2.eval_ordered_raw_and_J(a_t, Y_t, K_t)
        if rr0 is not None and rr0["active_c1"] and rr0["S_raw"] >= S_thr:
            z_act = z0
            record(a_t, Y_t, f"seed_{mode}", check_h2d=(mode in (1, 2, 3)))
        else:
            pushed = phase_push_above(k, K_t, S_thr, z0)
            if pushed is None:
                continue
            z_act, _ = pushed
            ap, Yp, _, _ = z_to_aY(z_act, m)
            record(ap, Yp, f"pushed_{mode}", check_h2d=(mode in (1, 2, 3)))

        # Phase 2a: Minimize J_{m}
        def make_obj(kind: str):
            def obj(z):
                a, Y, s, _ = z_to_aY(z, m)
                if any(ai < 1e-4 or ai > 0.85 for ai in a) or s < 0.003 or s > 0.60:
                    return 1e5
                rr = w2.eval_ordered_raw_and_J(a, Y, K_t)
                if rr is None or not rr["active_c1"]:
                    return 1e5
                if rr["S_raw"] < S_thr:
                    return 200.0 * (S_thr - rr["S_raw"]) + 50.0
                if kind == "jlast":
                    return rr["J"][-1]
                elif kind == "drop":
                    return min(max(-rr["J"][i1], rr["J"][i2]) for i1 in range(m) for i2 in range(i1 + 1, m))
                elif kind == "h2d":
                    if rr["S_raw"] < 1.0:
                        return 200.0 * (1.0 - rr["S_raw"]) + 10.0
                    Sd, _ = w2.real_sup_diag(a, K_t, allow_above_1=False, n_grid=48)
                    return -(min(rr["S_raw"], 1.005) - Sd)
                return 0.0
            return obj

        for kind in ("jlast", "drop"):
            res = minimize(make_obj(kind), z_act, method="Nelder-Mead", options={"maxiter": 260})
            af, Yf, _, _ = z_to_aY(res.x, m)
            record(af, Yf, f"opt_{kind}_{mode}", check_h2d=(kind == "drop" and mode in (1, 2, 3)))
        if S_thr >= 1.0 and mode in (1, 2, 3) and tr < 12:
            res = minimize(make_obj("h2d"), z_act, method="Nelder-Mead", options={"maxiter": 240})
            af, Yf, _, _ = z_to_aY(res.x, m)
            record(af, Yf, f"opt_h2d_{mode}", check_h2d=True)

    return {
        "k": k, "K": K_t, "S_thr": S_thr,
        "n_active": n_active, "n_mono": n_mono, "n_nonraw": n_nonraw,
        "n_fail": n_fail, "n_ec2_fail": n_ec2_fail, "n_eu2_fail": n_eu2_fail,
        "best_jlast": best_jlast if best_jlast_w else None,
        "best_jlast_w": best_jlast_w,
        "best_drop": best_drop if best_drop_w else None,
        "best_drop_w": best_drop_w,
        "best_h2d_diff": best_h2d if best_h2d_w else None,
        "best_h2d_w": best_h2d_w,
    }


def purify_k4_and_k3(bench: Dict, rng: np.random.Generator) -> Dict:
    """Find crisp, large-margin candidates for exact pure-Fraction verification."""
    out: Dict = {}

    # 1. k=4 H2d in-gap: K = 564/100 = 141/25 = 5.64 (strictly < K_D^(3) = 5.6504089...)
    # Maximize min(S_o - 1, 1 - S_d) over (a, s, R)!
    for label, K_t, seed_a, seed_Y in [
        ("k4_h2d_K564", 5.64, [0.02474, 0.24987, 0.12748], [0.88363, 0.87484, 0.87472]),
        ("k4_h2d_K5635", 5.635, [0.02474, 0.24987, 0.12748], [0.88363, 0.87484, 0.87472]),
        ("k4_h2d_K562", 5.62, [0.03674, 0.26711, 0.11544], [0.87753, 0.87209, 0.87184]),
    ]:
        s0 = 1.0 - seed_Y[0]
        R0 = [seed_Y[1] / seed_Y[0], seed_Y[2] / seed_Y[1]]
        z0 = aY_to_z(seed_a, s0, R0)

        def obj(z):
            a, Y, s, _ = z_to_aY(z, 3)
            if any(x < 0.005 or x > 0.75 for x in a) or s < 0.02 or s > 0.35:
                return 10.0
            rr = w2.eval_ordered_raw_and_J(a, Y, K_t)
            if rr is None or not rr["active_c1"]:
                return 10.0
            S_o = rr["S_raw"]
            S_d, _ = w2.real_sup_diag(a, K_t, allow_above_1=False, n_grid=64)
            return -min(S_o - 1.0, 1.0 - S_d)

        res = minimize(obj, z0, method="Nelder-Mead", options={"maxiter": 400})
        a, Y, _, _ = z_to_aY(res.x, 3)
        fc = w2.eval_full_check(a, Y, K_t, n_grid=96)
        Sd, yd = w2.real_sup_diag(a, K_t, allow_above_1=True, n_grid=96)
        out[label] = {
            "K": K_t, "a": a, "Y": Y, "S_canon": fc["S_canon"], "Sd_P": Sd, "yd_P": yd,
            "margin_min": min(fc["S_canon"] - 1.0, 1.0 - Sd), "J": fc["J"],
            "mono": fc["all_mono_cert"], "theta1": fc["theta1"], "v_act": fc["v_act"],
        }
        print(f"  [PURIFY {label}] margin={out[label]['margin_min']:+.3e} S_o={fc['S_canon']:.8f} Sd={Sd:.8f} a={[round(x,5) for x in a]} Y={[round(x,5) for x in Y]} J={[round(x,4) for x in fc['J']]}")

    # 2. Check k=4 H2d exact onset K_crit (lower end where S_o > 1 > S_d breaks)
    print("\n=== Bisecting k=4 H2d onset K_crit inside (K_D^(4), K_D^(3)) ===")
    for K_t in [5.60, 5.58, 5.56, 5.54, 5.52, 5.50]:
        best_gap = -1e9
        best_rec = None
        seeds = [
            ([0.02998, 0.26469, 0.16403], 0.132, [0.9899, 0.9999]),
            ([0.02474, 0.24987, 0.12748], 0.116, [0.9901, 0.9998]),
            ([0.04, 0.28, 0.15], 0.13, [0.985, 0.999]),
            ([0.02, 0.24, 0.20], 0.13, [0.985, 0.999]),
            ([0.05, 0.27, 0.12], 0.125, [0.988, 0.999]),
            ([0.03, 0.30, 0.08], 0.12, [0.985, 0.999]),
        ]
        for sa, ss, sR in seeds:
            z0 = aY_to_z(sa, ss, sR)
            def obj_b(z):
                a, Y, s, _ = z_to_aY(z, 3)
                if any(x < 1e-4 or x > 0.80 for x in a) or s < 0.01 or s > 0.4:
                    return 10.0
                rr = w2.eval_ordered_raw_and_J(a, Y, K_t)
                if rr is None or not rr["active_c1"]:
                    return 10.0
                S_o = rr["S_raw"]
                S_d, _ = w2.real_sup_diag(a, K_t, allow_above_1=False, n_grid=56)
                return -min(S_o - 1.0, 1.0 - S_d)
            res = minimize(obj_b, z0, method="Nelder-Mead", options={"maxiter": 350})
            a, Y, _, _ = z_to_aY(res.x, 3)
            fc = w2.eval_full_check(a, Y, K_t, n_grid=80)
            if fc and fc["active_c1"] and fc["raw_eq_canon"]:
                Sd, _ = w2.real_sup_diag(a, K_t, allow_above_1=True, n_grid=80)
                mg = min(fc["S_canon"] - 1.0, 1.0 - Sd)
                if mg > best_gap:
                    best_gap = mg
                    best_rec = (a, Y, fc["S_canon"], Sd)
        if best_rec and best_gap > 0:
            a, Y, So, Sd = best_rec
            print(f"  K={K_t:.3f}: BROKEN! min_margin={best_gap:+.3e} S_o={So:.7f} > 1 > S_d={Sd:.7f} a={[round(x,4) for x in a]} Y={[round(x,4) for x in Y]}")
        else:
            print(f"  K={K_t:.3f}: survived (best min_margin={best_gap:+.3e})")
    return out


def check_candidateA_quadrature() -> None:
    """Independent composite Gauss-Legendre quadrature check of K_P(c_j) for k=3,4,5."""
    print("\n=== Independent Gauss-Legendre quadrature verification of Candidate A K_P(c_j) ===")
    import verify_wave2_candidateA as ca
    from fractions import Fraction as Q

    gl_x, gl_w = np.polynomial.legendre.leggauss(24)
    saved = json.loads((HERE / "wave2_candidateA.json").read_text())
    saved_map = {r["label"]: r for r in saved}

    for label, s, K in ca.load_staircase_sellers()[:4]:  # k3_exp, k3_opt, k4, k5
        lam = 1.0 / (1.0 + float(K))
        tau = 1.0 - lam
        Kf = float(K)
        cf = [float(x) for x in s.c]
        ff = [float(x) for x in s.f]
        Ff = [float(x) for x in s.F]
        af = [float(x) for x in s.a]
        Mf = float(s.M)
        ell = Mf / (ff[0] * Kf)

        # Build exact float tree
        tree = [(1.0, 1.0)]
        def grow(vu, wu, maxr, root):
            for l in range(1, maxr + 1):
                al = af[l - 1]
                tl = cf[l] - (al / (1.0 - al)) * (vu - cf[l])
                El = sum(ff[r] * (tl - cf[r]) for r in range(l))
                wl = wu * ff[l] * (vu - cf[l]) / El
                tree.append((tl, wl))
                cm = l - 2 if root else l - 1
                if cm >= 1:
                    grow(tl, wl, cm, False)
        grow(1.0, 1.0, s.m, True)
        Q1 = [(v, w) for v, w in tree if v < 1.0]
        b = sum(w for _, w in Q1)

        def eval_P_dP(x: float) -> Tuple[float, float]:
            if x <= ell:
                return 0.0, 0.0
            j = 1
            while j < s.k and cf[j] < x - 1e-15:
                j += 1
            if j <= 1:
                return lam * (Kf - Mf / (ff[0] * x)), lam * Mf / (ff[0] * x * x)
            Ev = sum(ff[l] * (x - cf[l]) for l in range(j))
            sh = sh_d = 0.0
            for l in range(1, j):
                rho = af[l - 1] / (1.0 - af[l - 1])
                tl = cf[l] - rho * (x - cf[l])
                pl, dpl = eval_P_dP(tl)
                nl, dnl = pl / lam, dpl / lam
                sh += ff[l] * (x - cf[l]) * nl
                sh_d += ff[l] * nl - ff[l] * (x - cf[l]) * rho * dnl
            nv = Kf + (sh - Mf) / Ev
            dnv = ((Kf - nv) * Ff[j - 1] + sh_d) / Ev
            return lam * nv, lam * dnv

        P_Q1 = [(v, w, eval_P_dP(v)[0]) for v, w in Q1]
        # Collect ALL breakpoints in [0, c_m] (costs, ell, Q1 atoms, and 1-step/2-step preimages of ell & costs)
        bps = set(cf + [ell] + [v for v, _ in Q1])
        for _ in range(s.k):
            new_bps = set(bps)
            for l in range(1, s.k):
                rho = af[l - 1] / (1.0 - af[l - 1])
                for z in list(bps):
                    if 0.0 <= z < cf[l]:
                        u = cf[l] + (cf[l] - z) / rho
                        if cf[l] < u < cf[-1]:
                            new_bps.add(u)
            bps = new_bps
        bps_sorted = sorted(x for x in bps if 0.0 <= x <= cf[-1])

        def J_P_at(x: float) -> float:
            P, dP = eval_P_dP(x)
            YM = sum(w for v, w, _ in P_Q1 if v > x)
            DP = lam * b + sum(w * (tau - pv) for v, w, pv in P_Q1 if v > x)
            wx = sum(w * (v - x) for v, w in tree if v > x)
            return (1.0 + YM) * P + DP - wx * dP

        max_err = 0.0
        for row in saved_map[label]["motion3"]:
            j = row["j"]
            cj = cf[j]
            tot = 0.0
            for lo, hi in zip(bps_sorted[:-1], bps_sorted[1:]):
                if hi > cj + 1e-15 or hi - lo < 1e-15:
                    continue
                mid = 0.5 * (lo + hi)
                hl = 0.5 * (hi - lo)
                idx = bisect_right(cf, mid) - 1
                Fval = Ff[idx]
                acc = 0.0
                for xi, wi in zip(gl_x, gl_w):
                    acc += wi * J_P_at(mid + hl * xi)
                tot += Fval * hl * acc
            err = abs(tot - row["KP_cj"])
            max_err = max(max_err, err)
        print(f"  {label}: max |quad - exact_KP| = {max_err:.3e}")
        assert max_err < 1e-10, f"Quadrature mismatch on {label}: {max_err}"


def main() -> None:
    t0 = time.time()
    rng = np.random.default_rng(202612193)
    w_data = json.loads((HERE / "witnesses_k8_9_10.json").read_text())
    bench = w_data["benchmarks_k3_to_k10_float"]
    K_D = {int(ks): rec["K_float"] for ks, rec in bench.items()}
    K_D[2] = 6.729031554449

    check_candidateA_quadrature()

    print("\n=== Purifying k=4 H2d in-gap candidates & bisecting onset ===")
    purified = purify_k4_and_k3(bench, rng)

    print("\n=== Bisecting k=3 Theorem 4(3) & H2d onset inside (K_D^(3)=5.650409, K_D^(2)=6.729032) ===")
    k3_onset = []
    for K_t in [5.72, 5.74, 5.76, 5.78, 5.80, 5.88, 5.90, 5.92, 5.94]:
        st = deep_attack_k(3, K_t, 1.0, bench, rng, n_seeds=18)
        k3_onset.append(st)
        print(f"  k=3 K={K_t:.3f}: act={st['n_active']} fail={st['n_fail']} minJl={st['best_jlast']:+.4f} best_h2d={st['best_h2d_diff']}")

    print("\n=== Bisecting k=4 Theorem 4(3) onset inside (K_D^(4)=5.169624, K_D^(3)=5.650409) ===")
    k4_onset = []
    for K_t in [5.50, 5.52, 5.54, 5.55, 5.56, 5.57]:
        st = deep_attack_k(4, K_t, 1.0, bench, rng, n_seeds=24)
        k4_onset.append(st)
        dw = st["best_drop_w"]
        dstr = f"drop={st['best_drop']:+.4f} J={[round(x,3) for x in dw['J']]}" if dw else "none"
        print(f"  k=4 K={K_t:.3f}: act={st['n_active']} fail={st['n_fail']} minJl={st['best_jlast']:+.4f} {dstr} h2d={st['best_h2d_diff']}")

    print("\n=== Proper 2-phase deep attack for k = 5, 6, 7 across (K_D^(k), K_D^(k-1)) & K_D^(k) (S>=0.999) ===")
    deep_k567: Dict[str, List[Dict]] = {}
    for k in (5, 6, 7):
        Kd_lo = K_D[k]
        Kd_hi = K_D[k - 1]
        gap = Kd_hi - Kd_lo
        rows = []
        fracs = [0.0, 0.05, 0.30, 0.60, 0.85, 0.95, 0.99] if k <= 6 else [0.0, 0.30, 0.70, 0.95, 0.99]
        print(f"\n  --- k = {k}: ({Kd_lo:.6f}, {Kd_hi:.6f}) ---")
        for fr in fracs:
            K_t = Kd_lo + fr * gap
            s_thr = 0.999 if fr == 0.0 else 1.0
            st = deep_attack_k(k, K_t, s_thr, bench, rng, n_seeds=24 if k <= 6 else 18)
            rows.append(st)
            dw = st["best_drop_w"]
            dstr = f"drop={st['best_drop']:+.4f}" if dw else "drop=None"
            jl = f"{st['best_jlast']:+.4f}" if st["best_jlast"] is not None else "None"
            h2d_s = f"{st['best_h2d_diff']:+.3e}" if st["best_h2d_diff"] is not None else "None"
            print(
                f"    fr={fr:4.2f} K={K_t:.5f} S>={s_thr:.3f}: act={st['n_active']:3d} mono={st['n_mono']:3d} nonraw={st['n_nonraw']:2d} "
                f"fail={st['n_fail']:2d} Ec2={st['n_ec2_fail']:2d} EU2={st['n_eu2_fail']:2d} minJl={jl} {dstr} h2d={h2d_s}"
            )
            if st["n_fail"] > 0 and dw and not dw["ok"]:
                print(f"      -> VIOL WITNESS: a={[round(x,4) for x in dw['a']]} Y={[round(x,4) for x in dw['Y']]} J={[round(x,3) for x in dw['J']]} S={dw['S']:.6f}")
            if st["best_h2d_diff"] is not None and st["best_h2d_diff"] > 0:
                hw = st["best_h2d_w"]
                print(f"      -> H2d BROKEN: a={[round(x,4) for x in hw['a']]} Y={[round(x,4) for x in hw['Y']]} S={hw['S']:.6f} > Sd={hw['Sd']:.6f}")
        deep_k567[str(k)] = rows

    # Also test k=5 very close to K_D^(4) = 5.169624!
    print("\n  --- Extra k=5 right below K_D^(4) = 5.169624 ---")
    for K_t in [5.168, 5.169, 5.1695]:
        st = deep_attack_k(5, K_t, 1.0, bench, rng, n_seeds=30)
        deep_k567["5"].append(st)
        print(f"    K={K_t:.5f}: act={st['n_active']:3d} fail={st['n_fail']:2d} Ec2={st['n_ec2_fail']:2d} EU2={st['n_eu2_fail']:2d} minJl={st['best_jlast']:+.4f} drop={st['best_drop']:+.4f} h2d={st['best_h2d_diff']:+.3e}")
        if st["best_h2d_diff"] is not None and st["best_h2d_diff"] > 0:
            hw = st["best_h2d_w"]
            print(f"      -> H2d BROKEN: a={[round(x,5) for x in hw['a']]} Y={[round(x,5) for x in hw['Y']]} S={hw['S']:.7f} > Sd={hw['Sd']:.7f}")
        if st["n_fail"] > 0:
            dw = st["best_drop_w"]
            print(f"      -> VIOL: a={[round(x,5) for x in dw['a']]} Y={[round(x,5) for x in dw['Y']]} J={[round(x,3) for x in dw['J']]} S={dw['S']:.7f}")

    out_path = HERE / "wave2_deep_results.json"
    out_path.write_text(json.dumps({
        "purified": purified, "k3_onset": k3_onset, "k4_onset": k4_onset, "deep_k567": deep_k567,
    }, indent=2))
    print(f"\nDone in {time.time() - t0:.1f}s. Saved {out_path}")


if __name__ == "__main__":
    main()
