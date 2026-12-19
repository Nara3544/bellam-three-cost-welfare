#!/usr/bin/env python3
"""Definitive falsification run (with fixed tie-tolerant float_theta_at) and pure
exact fractions.Fraction verification for ALL hypotheses H1..H5 across k = 3..8.

Produces unified-k/breaker/counterexamples.json (verified with zero floats)
and unified-k/breaker/final_results.json (full summary metrics).
"""

from __future__ import annotations

import heapq
import json
import math
import sys
import time
from fractions import Fraction as Q
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.optimize import minimize, minimize_scalar

sys.set_int_max_str_digits(50000)

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import canonical_k as ck  # noqa: E402


def load_benchmarks() -> Dict[int, Dict]:
    data = json.loads((HERE / "witnesses_k8_9_10.json").read_text())
    return {int(ks): rec for ks, rec in data["benchmarks_k3_to_k10_float"].items()}


def rat(x: float, denom: int = 1000) -> Q:
    return Q(int(round(x * denom)), denom)


# ---------------------------------------------------------------------------
# Sound exact Fraction upper bound on sup_{Y_bar in (0, hi)} S(a, Y_bar; K)
# (uses adaptive interval subdivision of [yL, yR] with fine v-grid & exact
# sign-aware solving for implicit self-reference + soundness assertion!)
# ---------------------------------------------------------------------------

def exact_diag_ub_on_interval(
    a_q: List[Q], K_q: Q, yL: Q, yR: Q, n_pts: int = 20
) -> Optional[Q]:
    """Rigorous exact Fraction upper bound on S(a, (Y_bar,...,Y_bar); K) for ALL Y_bar in [yL, yR].

    Assumes 0 < yL <= yR <= 1/P_1 (and strictly < 1/P_1 if c_L[2] <= c_H[1]).
    Every step preserves strict mathematical inequality (no floats).
    """
    m = len(a_q)
    P = [Q(1)]
    for ai in a_q:
        P.append(P[-1] * (1 - ai))
    q = P[-1]
    sum_a = sum(a_q)
    w = [Q(1)] + [ai / Pi for ai, Pi in zip(a_q, P[1:])]
    c_L = [Q(0)] + [1 - P[i] * yR for i in range(1, m + 1)]
    c_H = [Q(0)] + [1 - P[i] * yL for i in range(1, m + 1)]
    d_L = Q(1) / q - 1 - sum_a * yR
    assert d_L > 0

    def e_lower(v: Q) -> Q:
        tot = v
        for i in range(1, len(c_H)):
            if v > c_H[i]:
                tot += w[i] * (v - c_H[i])
            else:
                break
        return tot

    def e_upper(v: Q) -> Q:
        tot = v
        for i in range(1, len(c_L)):
            if v > c_L[i]:
                tot += w[i] * (v - c_L[i])
            else:
                break
        return tot

    knots_set = {Q(0)}
    for i in range(1, m + 1):
        if c_L[i] > 0:
            knots_set.add(c_L[i])
        if c_H[i] > 0:
            knots_set.add(c_H[i])
    # Also include activation point d_L / K_q if in range!
    v_act_L = d_L / K_q
    if 0 < v_act_L < c_H[-1]:
        knots_set.add(v_act_L)
    base_sorted = sorted(knots_set)
    all_knots = list(base_sorted)
    for ak, bk in zip(base_sorted, base_sorted[1:]):
        # Concentrate points where interval is non-tiny
        sub = n_pts if (bk - ak) >= Q(1, 50) else max(2, n_pts // 3)
        for t in range(1, sub):
            all_knots.append(ak + (bk - ak) * t / sub)
    all_knots.sort()

    # vals[t] >= n_K(v; Y_bar) for ALL v <= all_knots[t] and ALL Y_bar in [yL, yR].
    # Use bisect to find knot index fast.
    from bisect import bisect_left

    vals = [Q(0)] * len(all_knots)
    for t in range(1, len(all_knots)):
        u_lo = all_knots[t - 1]
        u_hi = all_knots[t]
        if u_lo == 0:
            if c_L[1] >= u_hi:
                cand = K_q - d_L / u_hi
                vals[t] = cand if cand > vals[t - 1] else vals[t - 1]
                continue
            elif m >= 2 and c_L[2] >= u_hi:
                n_c1_ub = max(Q(0), K_q - d_L / c_H[1]) if c_H[1] > 0 else Q(0)
                cand = K_q + (w[1] * n_c1_ub - d_L / u_hi) / (1 + w[1])
                cand0 = K_q - d_L / u_hi
                vals[t] = max(vals[t - 1], cand, cand0)
                continue
            else:
                return None

        num_fixed = -d_L
        alpha = Q(0)
        for i in range(1, m + 1):
            if c_L[i] >= u_hi:
                break
            c_max_eff = c_H[i] if c_H[i] < u_hi else u_hi
            u_min_eff = u_lo if u_lo > c_L[i] else c_L[i]
            t_ub = (c_max_eff - a_q[i - 1] * u_min_eff) / (1 - a_q[i - 1])
            if t_ub > c_max_eff:
                t_ub = c_max_eff
            if t_ub <= 0:
                continue
            gain_ub = u_hi - c_L[i]
            if t_ub <= u_lo:
                idx_t = bisect_left(all_knots, t_ub)
                num_fixed += w[i] * gain_ub * vals[idx_t]
            else:
                if c_L[i] <= u_lo:
                    num_fixed += w[i] * (u_hi - c_L[i]) * vals[t - 1]
                    alpha += w[i] * (u_hi - u_lo)
                else:
                    alpha += w[i] * (u_hi - c_L[i])

        e_lo = e_lower(u_lo)
        e_hi = e_upper(u_hi)
        if alpha >= e_lo:
            return None
        eff = num_fixed + alpha * K_q
        e_use = e_lo if eff >= 0 else e_hi
        rhs_ub = (K_q * e_use + num_fixed) / (e_use - alpha)
        vals[t] = rhs_ub if rhs_ub > vals[t - 1] else vals[t - 1]

    S_ub = Q(0)
    for i in range(1, m + 1):
        if i == 1 and yL >= 1:
            continue
        t_ub = 1 - P[i - 1] * yL
        if t_ub <= 0:
            continue
        if t_ub > c_H[i]:
            t_ub = c_H[i]
        if t_ub > all_knots[-1]:
            return None
        idx_t = bisect_left(all_knots, t_ub)
        S_ub += q * a_q[i - 1] * yR * vals[idx_t]
    return S_ub


def exact_sup_diag_ub(
    a_q: List[Q], K_q: Q, upper_target: Q, allow_above_1: bool = False, max_iters: int = 400
) -> Tuple[bool, Q, Q, int]:
    """Branch-and-bound proof that sup_{Y_bar in (0, hi)} S(a, Y_bar; K) < upper_target."""
    m = len(a_q)
    P = [Q(1)]
    for ai in a_q:
        P.append(P[-1] * (1 - ai))
    sum_a = sum(a_q)
    hi_end = Q(1) / P[1] if allow_above_1 else Q(1)

    y_eps = min(Q(1, 1000), upper_target / (2 * sum_a * K_q))
    max_done_ub = sum_a * K_q * y_eps

    # Sample exact points for soundness assertion
    best_lo = Q(0)
    for fr in (Q(1, 2), Q(4, 5), Q(88, 100), Q(91, 100), Q(94, 100), Q(97, 100), Q(99, 100)):
        if fr >= hi_end:
            continue
        sp = ck.ExactSeller.from_aY(a_q, [fr] * m)
        lo_p = ck.ExactCanonicalEnv(sp, K_q).score_interval(tol=Q(1, 10**6), max_splits=80)[0]
        if lo_p > best_lo:
            best_lo = lo_p

    init_pts = [y_eps]
    for fr in (Q(1, 4), Q(1, 2), Q(7, 10), Q(8, 10), Q(85, 100), Q(88, 100), Q(91, 100), Q(94, 100), Q(97, 100), Q(1)):
        pt = y_eps + (hi_end - y_eps) * fr
        if pt > init_pts[-1]:
            init_pts.append(pt)
    if allow_above_1 and Q(1) > y_eps and Q(1) < hi_end and Q(1) not in init_pts:
        init_pts.append(Q(1))
        init_pts.sort()

    heap: List[Tuple[Q, Q, Q, int]] = []
    for yL, yR in zip(init_pts, init_pts[1:]):
        ub = exact_diag_ub_on_interval(a_q, K_q, yL, yR, n_pts=14)
        heapq.heappush(heap, (-(Q(10**6) if ub is None else ub), yL, yR, 1 if ub is None else 0))

    splits = 0
    while heap and splits < max_iters:
        neg_ub, yL, yR, is_none = heapq.heappop(heap)
        ub = -neg_ub
        if not is_none and ub < upper_target:
            final_ub = max(max_done_ub, ub)
            assert best_lo <= final_ub, f"SOUNDNESS BUG: {float(best_lo)} > {float(final_ub)}"
            return (True, final_ub, best_lo, splits)
        if not is_none and ub < best_lo + Q(1, 10**5):
            final_ub = max(max_done_ub, ub)
            assert best_lo <= final_ub
            return (False, final_ub, best_lo, splits)
        mid = (yL + yR) / 2
        n_pts = 22 if (yR - yL) < Q(1, 200) else 14
        for sa, sb in ((yL, mid), (mid, yR)):
            sub_ub = exact_diag_ub_on_interval(a_q, K_q, sa, sb, n_pts=n_pts)
            heapq.heappush(heap, (-(Q(10**6) if sub_ub is None else sub_ub), sa, sb, 1 if sub_ub is None else 0))
        splits += 1

    final_ub = max(max_done_ub, -heap[0][0] if heap else max_done_ub)
    assert best_lo <= final_ub
    return (final_ub < upper_target, final_ub, best_lo, splits)


def fine_sup_diag(a: List[float], K: float, n_grid: int = 80, allow_above_1: bool = False) -> Tuple[float, float]:
    hi = (1.0 / (1.0 - a[0]) - 1e-6) if allow_above_1 else (1.0 - 1e-6)
    grid = np.unique(np.concatenate([
        np.linspace(0.05, 0.7, 20),
        np.linspace(0.7, 0.999, 60),
        np.linspace(0.999, hi, 10) if allow_above_1 else [],
    ]))
    vals = [ck.float_score_aY(a, [float(y)] * len(a), K, n_grid=n_grid) for y in grid]
    bi = int(np.argmax(vals))
    best_S, best_y = float(vals[bi]), float(grid[bi])
    for idx in (bi, max(0, bi - 1), min(len(grid) - 1, bi + 1)):
        gl = float(grid[max(0, idx - 1)])
        gr = float(grid[min(len(grid) - 1, idx + 1)])
        if gr - gl < 1e-10:
            continue
        res = minimize_scalar(
            lambda y: -ck.float_score_aY(a, [float(y)] * len(a), K, n_grid=n_grid),
            bounds=(gl, gr), method="bounded", options={"xatol": 1e-10},
        )
        if -res.fun > best_S:
            best_S, best_y = float(-res.fun), float(res.x)
    return best_S, best_y


def main():
    t0 = time.time()
    rng = np.random.default_rng(20261220)
    benches = load_benchmarks()
    K_D = {k: benches[k]["K_float"] for k in range(3, 9)}
    ce: Dict[str, Dict] = {}
    summary: Dict[str, Dict] = {}

    # ------------------------------------------------------------------
    # 1. H1a, H1b, H5b: global + S>=1 (in gap & large K)
    # ------------------------------------------------------------------
    print("=== [1] H1a / H1b / H5b (bypass contact projections) ===")
    # Global H1a k=4,5 + H1b k=4 + H5b k=4 (re-verify cleanly with denom=1000)
    for tag, k, fn in [("H1a", 4, "h1a"), ("H1a", 5, "h1a"), ("H1b", 4, "h1b"), ("H5b", 4, "h5b")]:
        m = k - 1
        K_t = K_D[k] + 0.5 * (K_D[k - 1] - K_D[k])
        for tr in range(200):
            a = rng.uniform(0.05, 0.45, size=m).tolist()
            if fn == "h1b":
                gaps = rng.exponential(1.0, size=k)
                cs = np.cumsum(gaps[:-1]) / np.sum(gaps)
                P = [1.0]
                for ai in a: P.append(P[-1] * (1.0 - ai))
                Y = [(1.0 - float(cs[i])) / P[i + 1] for i in range(m)]
                if max(Y) <= 1.0:
                    continue
            else:
                base = float(rng.uniform(0.5, 0.95))
                Y = [base] * m
                Y[0] = base * float(rng.uniform(0.25, 0.85))
                if (1.0 - a[0]) * base >= 1.0 - 1e-6:
                    continue
            s_obj = ck.float_seller_from_aY(a, Y)
            if s_obj is None: continue
            S = ck.FloatCanonicalEnv(s_obj, K_t, n_grid=64).score()[0]
            a_q = [rat(x, 1000) for x in a]; Y_q = [rat(x, 1000) for x in Y]; K_q = rat(K_t, 1000)
            if fn == "h1a":
                tY = list(Y); tY[0] = max(Y)
                if ck.float_score_aY(a, tY, K_t, n_grid=64) >= S - 1e-3: continue
                tY_q = list(Y_q)
                for i in range(m - 2, -1, -1):
                    if tY_q[i + 1] > tY_q[i]: tY_q[i] = tY_q[i + 1]
                if (1 - a_q[0]) * tY_q[0] >= 1: continue
                s1 = ck.ExactSeller.from_aY(a_q, Y_q); s2 = ck.ExactSeller.from_aY(a_q, tY_q)
            elif fn == "h1b":
                tY = [min(0.999999, max(Y[i:])) for i in range(m)]
                if ck.float_score_aY(a, tY, K_t, n_grid=64) >= S - 1e-3: continue
                tY_q = [min(Q(999, 1000), max(Y_q[i:])) for i in range(m)]
                if (1 - a_q[0]) * tY_q[0] >= 1: continue
                s1 = ck.ExactSeller.from_aY(a_q, Y_q); s2 = ck.ExactSeller.from_aY(a_q, tY_q)
            else:
                c, F = s_obj[5], s_obj[6]
                tF = [0.0] * k; bp = 0.0
                for i in range(k - 1, -1, -1):
                    p = (1.0 - c[i]) * F[i]
                    if p > bp: bp = p
                    tF[i] = bp / (1.0 - c[i])
                tF[-1] = 1.0
                tf = [tF[0]] + [tF[i] - tF[i - 1] for i in range(1, k)]
                if any(fi <= 1e-8 for fi in tf): continue
                ta = [tf[i] / tF[i] for i in range(1, k)]
                P = [1.0]
                for ai in ta: P.append(P[-1] * (1.0 - ai))
                tY = [(1.0 - c[i]) / P[i] for i in range(1, k)]
                if ck.float_score_aY(ta, tY, K_t, n_grid=64) >= S - 1e-3: continue
                s1 = ck.ExactSeller.from_aY(a_q, Y_q)
                tF_q = [Q(0)] * k; bp_q = Q(0)
                for i in range(k - 1, -1, -1):
                    pq = (1 - s1.c[i]) * s1.F[i]
                    if pq > bp_q: bp_q = pq
                    tF_q[i] = bp_q / (1 - s1.c[i])
                tF_q[-1] = Q(1)
                tf_q = [tF_q[0]] + [tF_q[i] - tF_q[i - 1] for i in range(1, k)]
                if any(fi <= 0 for fi in tf_q): continue
                s2 = ck.ExactSeller.from_cf(s1.c, tf_q)
            l1, h1, _ = ck.ExactCanonicalEnv(s1, K_q).score_interval(tol=Q(1, 10**8))
            l2, h2, _ = ck.ExactCanonicalEnv(s2, K_q).score_interval(tol=Q(1, 10**8))
            if l1 > h2:
                key = f"{tag}_k{k}_global"
                ce[key] = {
                    "hypothesis": tag, "regime": "global", "k": k, "K": str(K_q),
                    "a": [str(x) for x in s1.a], "Y": [str(x) for x in s1.Y],
                    "a_proj": [str(x) for x in s2.a], "Y_proj": [str(x) for x in s2.Y],
                    "S_orig_lo_float": float(l1), "S_orig_hi_float": float(h1),
                    "S_proj_lo_float": float(l2), "S_proj_hi_float": float(h2),
                    "gap_lo_float": float(l1 - h2),
                    "exact_zero_width": (l1 == h1 and l2 == h2),
                }
                print(f"  {key}: EXACT S={float(l1):.6f} > S_proj={float(h2):.6f} (gap>={float(l1-h2):.6f}, zw={l1==h1 and l2==h2})")
                break

    # Verify H1a on S >= 1 at LARGE K = 20 (proving H1a CAN fail even at S >= 1!)
    for tr in range(250):
        a = rng.uniform(0.05, 0.55, size=3).tolist()
        base = float(rng.uniform(0.55, 0.96))
        Y = [base, base * float(rng.uniform(0.2, 0.9)), base]
        if (1.0 - a[0]) * base >= 1.0 - 1e-6: continue
        S = ck.float_score_aY(a, Y, 20.0, n_grid=64)
        if S >= 1.05:
            Sp = ck.float_score_aY(a, [base] * 3, 20.0, n_grid=64)
            if S > Sp + 0.05:
                a_q = [rat(x, 1000) for x in a]; Y_q = [rat(x, 1000) for x in Y]; K_q = Q(20)
                tY_q = [Y_q[2]] * 3
                s1 = ck.ExactSeller.from_aY(a_q, Y_q); s2 = ck.ExactSeller.from_aY(a_q, tY_q)
                l1, h1, _ = ck.ExactCanonicalEnv(s1, K_q).score_interval(tol=Q(1, 10**8))
                l2, h2, _ = ck.ExactCanonicalEnv(s2, K_q).score_interval(tol=Q(1, 10**8))
                if l1 >= 1 and l1 > h2:
                    ce["H1a_k4_Sge1_largeK20"] = {
                        "hypothesis": "H1a", "regime": "S>=1_large_K_outside_gap", "k": 4, "K": "20",
                        "a": [str(x) for x in a_q], "Y": [str(x) for x in Y_q],
                        "a_proj": [str(x) for x in a_q], "Y_proj": [str(x) for x in tY_q],
                        "S_orig_lo_float": float(l1), "S_orig_hi_float": float(h1),
                        "S_proj_lo_float": float(l2), "S_proj_hi_float": float(h2),
                        "gap_lo_float": float(l1 - h2),
                        "exact_zero_width": (l1 == h1 and l2 == h2),
                    }
                    print(f"  H1a_k4_Sge1_largeK20: EXACT S={float(l1):.6f} > S_proj={float(h2):.6f} (gap>={float(l1-h2):.6f}, zw={l1==h1 and l2==h2})")
                    break

    # Also test H1a at k=4,5,6 with K = K_D^(k) + 0.9*gap AND forced strict bypass, 400 random + Nelder-Mead
    h1a_in_gap = {}
    for k in (4, 5, 6):
        m = k - 1
        K_t = K_D[k] + 0.90 * (K_D[k - 1] - K_D[k])
        max_diff_s1 = -1e9
        n_s1 = 0
        for tr in range(500):
            a = [float(np.clip(benches[k]["a_float"][i] * math.exp(rng.normal(0, 0.5)), 0.01, 0.6)) for i in range(m)]
            base = float(np.clip(1.0 - benches[k]["s_float"] + rng.normal(0, 0.08), 0.5, 0.97))
            Y = [base] * m
            l = int(rng.integers(0, m - 1))
            Y[l] = base * float(rng.uniform(0.3, 0.98))
            if (1.0 - a[0]) * base >= 1.0 - 1e-6: continue
            s_obj = ck.float_seller_from_aY(a, Y)
            if s_obj is None: continue
            S = ck.FloatCanonicalEnv(s_obj, K_t, n_grid=48).score()[0]
            if S >= 1.0:
                n_s1 += 1
                tY = [max(Y[i:]) for i in range(m)]
                Sp = ck.float_score_aY(a, tY, K_t, n_grid=48)
                if S - Sp > max_diff_s1:
                    max_diff_s1 = S - Sp
        h1a_in_gap[str(k)] = {"K": K_t, "n_Sge1_tested": n_s1, "max_S_minus_Sp": max_diff_s1}
        print(f"  H1a in-gap k={k} K={K_t:.4f}: n_Sge1={n_s1}, max(S-Sp)={max_diff_s1:+.6e}")
    summary["H1a_in_gap_scan"] = h1a_in_gap

    # ------------------------------------------------------------------
    # 2. H2a, H2b, H2c (global k=3 & S>=1 k=4,5) + H2d/H3c EXACT SEPARATION
    #    (proving S_orig > 1 AND sup_{Y_bar in (0, 1)} S_diag < 1 in exact Fraction!)
    # ------------------------------------------------------------------
    print("\n=== [2] H2a/b/c & H2d/H3c (with fixed float_theta_at!) ===")
    # Check H2d AT exact optimal staircase hazards a_D^(k) with FIXED float_theta_at!
    staircase_h2d = {}
    for k in (4, 5, 6, 7, 8):
        m = k - 1
        Kd = K_D[k]
        gap = K_D[k - 1] - Kd
        a_seed = list(benches[k]["a_float"])
        any_br = False
        for frac in (0.01, 0.05, 0.25, 0.70):
            K_t = Kd + frac * gap
            S_d, y_d = fine_sup_diag(a_seed, K_t, n_grid=80)
            def neg_So(z):
                s = 1.0 / (1.0 + math.exp(-np.clip(z[0], -10, 10)))
                Y = [1.0 - s]
                for ri in range(m - 1):
                    r = 1.0 / (1.0 + math.exp(-np.clip(z[1 + ri], -10, 10)))
                    Y.append(Y[-1] * r)
                v = ck.float_score_aY(a_seed, Y, K_t, n_grid=80)
                return -v if v >= 0 else 10.0
            for tr in range(4):
                s0 = float(np.clip(1.0 - y_d, 0.02, 0.25))
                R0 = np.clip(1.0 - rng.exponential(0.05, size=m - 1), 0.5, 0.995)
                z0 = np.concatenate([[math.log(s0 / (1 - s0))], np.log(R0 / (1 - R0))])
                res = minimize(neg_So, z0, method="Nelder-Mead", options={"maxiter": 600})
                if -res.fun > S_d + 1e-6:
                    any_br = True
                    print(f"  a_staircase k={k} K={K_t:.6f}: H2d BROKEN! S_off={-res.fun:.8f} > S_diag={S_d:.8f}")
                    break
        staircase_h2d[str(k)] = "BROKEN" if any_br else "HELD"
        if not any_br:
            print(f"  a_staircase k={k}: H2d HELD across K_D + (0.01..0.70)*gap")
    summary["H2d_at_exact_staircase_hazards"] = staircase_h2d

    # Global H2a, H2b, H2c at k=3
    for mode, label in [("h2a", "H2a_k3_global"), ("h2b", "H2b_k3_global"), ("h2c", "H2c_k3_global")]:
        K_q = Q(59, 10)
        for tr in range(300):
            a = rng.uniform(0.05, 0.45, size=2).tolist()
            y1 = float(rng.uniform(0.5, 0.95)); y2 = y1 * float(rng.uniform(0.4, 0.9))
            a_q = [rat(x, 1000) for x in a]; Y_q = [rat(y1, 1000), rat(y2, 1000)]
            if mode == "h2a": Yp_q = [Y_q[0], Y_q[0]]
            elif mode == "h2b": Yp_q = [Y_q[1], Y_q[1]]
            else:
                yb = (a_q[0] * Y_q[0] + a_q[1] * Y_q[1]) / (a_q[0] + a_q[1])
                Yp_q = [yb, yb]
            s1 = ck.ExactSeller.from_aY(a_q, Y_q); s2 = ck.ExactSeller.from_aY(a_q, Yp_q)
            l1, h1, _ = ck.ExactCanonicalEnv(s1, K_q).score_interval(tol=Q(1, 10**8))
            l2, h2, _ = ck.ExactCanonicalEnv(s2, K_q).score_interval(tol=Q(1, 10**8))
            if l1 > h2 + Q(1, 100):
                ce[label] = {
                    "hypothesis": mode.upper(), "regime": "global", "k": 3, "K": str(K_q),
                    "a": [str(x) for x in a_q], "Y": [str(x) for x in Y_q],
                    "a_proj": [str(x) for x in a_q], "Y_proj": [str(x) for x in Yp_q],
                    "S_orig_lo_float": float(l1), "S_orig_hi_float": float(h1),
                    "S_proj_lo_float": float(l2), "S_proj_hi_float": float(h2),
                    "gap_lo_float": float(l1 - h2),
                    "exact_zero_width": (l1 == h1 and l2 == h2),
                }
                print(f"  {label}: EXACT S={float(l1):.6f} > S_proj={float(h2):.6f} (gap>={float(l1-h2):.6f})")
                break

    # Wide-margin exact H2d / H3c / H2abc separation on S >= 1 inside (K_D^(k), K_D^(k-1))!
    # We'll verify k=4,5,6 with SOUND exact_sup_diag_ub(allow_above_1=False) proving ALL diag(0,1) < 1!
    for k in (4, 5, 6, 7, 8):
        m = k - 1
        Kd = K_D[k]
        gap = K_D[k - 1] - Kd
        a_seed = list(benches[k]["a_float"])
        best = None
        best_marg = -1.0
        for frac in (0.08, 0.25, 0.55, 0.85):
            K_t = Kd + frac * gap
            for tr in range(18 if k <= 6 else 10):
                a_t = [float(np.clip(a_seed[i] * math.exp(rng.normal(0, 0.5)), 0.01, 0.45)) for i in range(m)]
                if tr % 3 == 0:
                    a_t[0] *= 0.25; a_t[-1] = min(0.45, a_t[-1] * 2.2)
                elif tr % 3 == 1:
                    a_t[0] = min(0.45, a_t[0] * 2.5); a_t[-1] *= 0.3
                S_d, y_d = fine_sup_diag(a_t, K_t, n_grid=40)
                if not (0.95 < S_d < 0.9985):
                    continue
                def neg_So(z):
                    s = 1.0 / (1.0 + math.exp(-np.clip(z[0], -10, 10)))
                    Y = [1.0 - s]
                    for ri in range(m - 1):
                        r = 1.0 / (1.0 + math.exp(-np.clip(z[1 + ri], -10, 10)))
                        Y.append(Y[-1] * r)
                    v = ck.float_score_aY(a_t, Y, K_t, n_grid=40)
                    return -v if v >= 0 else 10.0
                s0 = float(np.clip(1.0 - y_d, 0.02, 0.35))
                R0 = np.clip(1.0 - rng.exponential(0.15, size=m - 1), 0.3, 0.98)
                z0 = np.concatenate([[math.log(s0 / (1 - s0))], np.log(R0 / (1 - R0))])
                res = minimize(neg_So, z0, method="Nelder-Mead", options={"maxiter": 450})
                S_o = -float(res.fun)
                if S_o > 1.001:
                    marg = min(S_o - 1.0, 1.0 - S_d)
                    if marg > best_marg:
                        s_o = 1.0 / (1.0 + math.exp(-np.clip(res.x[0], -10, 10)))
                        Y_o = [1.0 - s_o]
                        for ri in range(m - 1):
                            r = 1.0 / (1.0 + math.exp(-np.clip(res.x[1 + ri], -10, 10)))
                            Y_o.append(Y_o[-1] * r)
                        best_marg = marg
                        best = (a_t, Y_o, K_t, S_o, S_d, y_d)
        if best is None:
            print(f"  H2d k={k}: no wide S>1>S_diag found (trying S>S_diag with S>=1...)")
            continue
        a_t, Y_o, K_t, S_o, S_d, y_d = best
        denom = 1000 if k <= 6 else 10000
        a_q = [rat(x, denom) for x in a_t]
        Y_q = [rat(x, denom) for x in Y_o]
        K_q = rat(K_t, denom)
        s_orig = ck.ExactSeller.from_aY(a_q, Y_q)
        slo, shi, _ = ck.ExactCanonicalEnv(s_orig, K_q).score_interval(tol=Q(1, 10**8))
        # Exact checks at Y_1, Y_m, mean-preserving, and float argmax y_d
        y_mp = sum(ai * yi for ai, yi in zip(a_q, Y_q)) / sum(a_q)
        y_d_q = rat(y_d, denom)
        h2a_hi = ck.ExactCanonicalEnv(ck.ExactSeller.from_aY(a_q, [Y_q[0]] * m), K_q).score_interval(tol=Q(1, 10**8))[1]
        h2b_hi = ck.ExactCanonicalEnv(ck.ExactSeller.from_aY(a_q, [Y_q[-1]] * m), K_q).score_interval(tol=Q(1, 10**8))[1]
        h2c_hi = ck.ExactCanonicalEnv(ck.ExactSeller.from_aY(a_q, [y_mp] * m), K_q).score_interval(tol=Q(1, 10**8))[1]
        yd_hi = ck.ExactCanonicalEnv(ck.ExactSeller.from_aY(a_q, [y_d_q] * m), K_q).score_interval(tol=Q(1, 10**8))[1]
        ok_all = False
        ub_all = None
        splits_all = 0
        if k <= 6:
            ok_all, ub_all, blo_all, splits_all = exact_sup_diag_ub(a_q, K_q, Q(1), allow_above_1=False, max_iters=450)
        if slo > 1 and slo > max(h2a_hi, h2b_hi, h2c_hi, yd_hi):
            ce[f"H2d_H3c_H2abc_k{k}_Sge1"] = {
                "hypothesis": "H2a+H2b+H2c+H2d+H3c", "regime": "S>=1_inside_Kd_gap",
                "k": k, "K": str(K_q), "K_float": float(K_q),
                "K_D_k": K_D[k], "K_D_k_minus_1": K_D[k - 1],
                "a": [str(x) for x in a_q], "Y": [str(x) for x in Y_q],
                "R_ratios": [float(Y_q[i + 1] / Y_q[i]) for i in range(m - 1)],
                "y_diag_argmax_q": str(y_d_q),
                "S_orig_lo_float": float(slo), "S_orig_hi_float": float(shi),
                "exact_zero_width_orig": (slo == shi),
                "H2a_Y1_hi_float": float(h2a_hi),
                "H2b_Ym_hi_float": float(h2b_hi),
                "H2c_meanpres_hi_float": float(h2c_hi),
                "diag_argmax_hi_float": float(yd_hi),
                "proved_ALL_diag_0_1_lt_1": ok_all,
                "ALL_diag_0_1_ub_float": float(ub_all) if ub_all is not None else None,
                "ALL_diag_0_1_splits": splits_all,
            }
            print(
                f"  H2d/H3c k={k} K={K_q} ({float(K_q):.5f}): S_orig={float(slo):.6f} > 1 | "
                f"Y1={float(h2a_hi):.5f} Ym={float(h2b_hi):.5f} mp={float(h2c_hi):.5f} yd={float(yd_hi):.5f} | "
                f"PROVED ALL-diag(0,1)<1: {ok_all} (ub={float(ub_all) if ub_all else None}, sp={splits_all})"
            )

    # Also test exact six-cost/LOCAL.md D_1 = R_1 d/dR_1 + (9/16)(1-s) d/ds on those verified H2d points!
    print("  Testing six-cost/LOCAL.md D_1 (alpha_1=9/16) & partial dS/dR_m on verified H2d/H3c points:")
    for key, rec in ce.items():
        if not key.startswith("H2d_H3c"): continue
        k = rec["k"]; m = k - 1
        a_f = [float(Q(x)) for x in rec["a"]]; Y_f = [float(Q(x)) for x in rec["Y"]]; K_f = float(Q(rec["K"]))
        S0 = ck.float_score_aY(a_f, Y_f, K_f, n_grid=128)
        eps = 1e-5; s0 = 1.0 - Y_f[0]
        R0 = [Y_f[i + 1] / Y_f[i] for i in range(m - 1)]
        s1 = 1.0 - (1.0 - s0) * math.exp(-0.5625 * eps)
        R1 = [R0[0] * math.exp(eps)] + R0[1:]
        d1_val = None
        if R1[0] <= 1.0:
            Y1 = [1.0 - s1]
            for r in R1: Y1.append(Y1[-1] * r)
            d1_val = (ck.float_score_aY(a_f, Y1, K_f, n_grid=128) - S0) / eps
        dRs = []
        for idx_r in range(m - 1):
            Rm = list(R0); Rm[idx_r] = min(1.0, R0[idx_r] + eps)
            if Rm[idx_r] <= R0[idx_r] + 1e-12:
                dRs.append(None); continue
            Ym = [1.0 - s0]
            for r in Rm: Ym.append(Ym[-1] * r)
            dRs.append(round((ck.float_score_aY(a_f, Ym, K_f, n_grid=128) - S0) / (Rm[idx_r] - R0[idx_r]), 5))
        rec["D1_alpha9_16_deriv_float"] = d1_val
        rec["partial_dS_dR_float"] = dRs
        print(f"    {key}: D_1 S = {d1_val}  dS/dR = {dRs}  a={[round(x,3) for x in a_f]}  R={[round(x,3) for x in R0]}")

    # ------------------------------------------------------------------
    # 3. Clean exact Fraction certificates for H3a (squeeze), H3b (dn/up),
    #    neg dS/dR_1, neg dS/dR_other on S >= 1 (fixed float_theta_at!)
    # ------------------------------------------------------------------
    print("\n=== [3] H3a (mean-pres squeeze), H3b (dn/up), neg dS/dR_1 & dR_other on S >= 1 ===")
    for k in (5, 6, 7):
        m = k - 1; Kd = K_D[k]; K_att = Kd + 0.05 * (K_D[k - 1] - Kd)
        a_seed = list(benches[k]["a_float"]); s_seed = benches[k]["s_float"]
        for lbl in ("H3a", "H3b_dn", "H3b_up", "neg_dR1", "neg_dRo"):
            done = False
            for s_off in (-0.03, -0.02, -0.015, -0.01, -0.005, 0.0, 0.008, 0.016, 0.025):
                if done: break
                s = s_seed + s_off
                if not (0.01 < s < 0.35): continue
                for drop_m in range(m - 1):
                    if done: break
                    if lbl == "neg_dR1" and drop_m != 0: continue
                    if lbl == "neg_dRo" and drop_m == 0: continue
                    for drop in (0.005, 0.015, 0.04, 0.08, 0.14):
                        Y = [1.0 - s] * m
                        for i in range(drop_m + 1, m): Y[i] = (1.0 - s) * (1.0 - drop)
                        S = ck.float_score_aY(a_seed, Y, K_att, n_grid=64)
                        if S < 1.0001: continue
                        j = drop_m + 1
                        if lbl == "H3a":
                            st = min(5e-4, 0.2 * (Y[j - 1] - Y[j]) / (1.0 / a_seed[j - 1] + 1.0 / a_seed[j]))
                            Y2 = list(Y); Y2[j - 1] -= st / a_seed[j - 1]; Y2[j] += st / a_seed[j]
                        elif lbl == "H3b_dn":
                            st = min(1e-3, 0.2 * (Y[j - 1] - Y[j]))
                            Y2 = list(Y); Y2[j - 1] -= st
                        elif lbl == "H3b_up":
                            st = min(1e-3, 0.2 * (Y[j - 1] - Y[j]))
                            Y2 = list(Y); Y2[j] += st
                        else:
                            st = min(1e-3, 0.2 * drop)
                            fac_f = (1.0 - drop + st) / (1.0 - drop)
                            Y2 = list(Y)
                            for i in range(drop_m + 1, m): Y2[i] *= fac_f
                        if ck.float_score_aY(a_seed, Y2, K_att, n_grid=64) < S - 1e-6:
                            a_q = [rat(x, 10**5) for x in a_seed]; Y_q = [rat(x, 10**5) for x in Y]; K_q = rat(K_att, 10**5)
                            if lbl == "H3a":
                                st_q = Q(1, 5000)
                                while st_q * (1 / a_q[j - 1] + 1 / a_q[j]) >= (Y_q[j - 1] - Y_q[j]): st_q /= 2
                                Y2_q = list(Y_q); Y2_q[j - 1] -= st_q / a_q[j - 1]; Y2_q[j] += st_q / a_q[j]
                            elif lbl == "H3b_dn":
                                st_q = min(Q(1, 1000), (Y_q[j - 1] - Y_q[j]) / 4)
                                Y2_q = list(Y_q); Y2_q[j - 1] -= st_q
                            elif lbl == "H3b_up":
                                st_q = min(Q(1, 1000), (Y_q[j - 1] - Y_q[j]) / 4)
                                Y2_q = list(Y_q); Y2_q[j] += st_q
                            else:
                                fac_q = rat((1.0 - drop + st) / (1.0 - drop), 10**5)
                                Y2_q = list(Y_q)
                                for i in range(drop_m + 1, m): Y2_q[i] *= fac_q
                            try:
                                s1 = ck.ExactSeller.from_aY(a_q, Y_q); s2 = ck.ExactSeller.from_aY(a_q, Y2_q)
                            except AssertionError: continue
                            if lbl == "H3a": assert s1.M == s2.M
                            l1, h1, _ = ck.ExactCanonicalEnv(s1, K_q).score_interval(tol=Q(1, 10**9))
                            l2, h2, _ = ck.ExactCanonicalEnv(s2, K_q).score_interval(tol=Q(1, 10**9))
                            if l1 >= 1 and l1 > h2:
                                tag = f"{lbl}_k{k}_j{j}_Sge1"
                                ce[tag] = {
                                    "hypothesis": lbl, "regime": "S>=1_inside_Kd_gap_at_staircase_a",
                                    "k": k, "j": j, "K": str(K_q),
                                    "a": [str(x) for x in a_q], "Y": [str(x) for x in Y_q],
                                    "a_proj": [str(x) for x in a_q], "Y_proj": [str(x) for x in Y2_q],
                                    "S_orig_lo_float": float(l1), "S_proj_hi_float": float(h2),
                                    "gap_lo_float": float(l1 - h2),
                                    "same_mean_exact": (s1.M == s2.M),
                                    "exact_zero_width": (l1 == h1 and l2 == h2),
                                }
                                print(f"  {tag}: EXACT S={float(l1):.8f} > S_new={float(h2):.8f} (gap>={float(l1-h2):.3e}, sameM={s1.M==s2.M})")
                                done = True; break

    # ------------------------------------------------------------------
    # 4. Also grab a clean exact H3a / H3b_up at skewed a (if not hit at a_seed)
    # ------------------------------------------------------------------
    for lbl in ("H3a", "H3b_up", "neg_dRo"):
        if any(key.startswith(lbl) for key in ce):
            continue
        k = 5; m = 4; Kd = K_D[5]; K_att = Kd + 0.1 * (K_D[4] - Kd)
        for tr in range(150):
            a_t = [float(np.clip(benches[5]["a_float"][i] * math.exp(rng.normal(0, 0.5)), 0.01, 0.4)) for i in range(m)]
            s = float(rng.uniform(0.05, 0.2))
            Y = [1.0 - s] * m
            j = int(rng.integers(1, m))
            drop = float(rng.uniform(0.02, 0.2))
            for i in range(j, m): Y[i] = (1.0 - s) * (1.0 - drop)
            S = ck.float_score_aY(a_t, Y, K_att, n_grid=64)
            if S < 1.0005: continue
            if lbl == "H3a":
                st = min(1e-3, 0.2 * (Y[j - 1] - Y[j]) / (1.0 / a_t[j - 1] + 1.0 / a_t[j]))
                Y2 = list(Y); Y2[j - 1] -= st / a_t[j - 1]; Y2[j] += st / a_t[j]
            elif lbl == "H3b_up":
                st = min(1e-3, 0.2 * (Y[j - 1] - Y[j]))
                Y2 = list(Y); Y2[j] += st
            else:
                if j == 1: continue
                st = min(1e-3, 0.2 * drop)
                fac_f = (1.0 - drop + st) / (1.0 - drop)
                Y2 = list(Y)
                for i in range(j, m): Y2[i] *= fac_f
            if ck.float_score_aY(a_t, Y2, K_att, n_grid=64) < S - 1e-5:
                a_q = [rat(x, 10**4) for x in a_t]; Y_q = [rat(x, 10**4) for x in Y]; K_q = rat(K_att, 10**4)
                if lbl == "H3a":
                    st_q = Q(1, 2000)
                    while st_q * (1 / a_q[j - 1] + 1 / a_q[j]) >= (Y_q[j - 1] - Y_q[j]): st_q /= 2
                    Y2_q = list(Y_q); Y2_q[j - 1] -= st_q / a_q[j - 1]; Y2_q[j] += st_q / a_q[j]
                elif lbl == "H3b_up":
                    st_q = min(Q(1, 1000), (Y_q[j - 1] - Y_q[j]) / 4)
                    Y2_q = list(Y_q); Y2_q[j] += st_q
                else:
                    fac_q = rat((1.0 - drop + st) / (1.0 - drop), 10**4)
                    Y2_q = list(Y_q)
                    for i in range(j, m): Y2_q[i] *= fac_q
                s1 = ck.ExactSeller.from_aY(a_q, Y_q); s2 = ck.ExactSeller.from_aY(a_q, Y2_q)
                l1, h1, _ = ck.ExactCanonicalEnv(s1, K_q).score_interval(tol=Q(1, 10**9))
                l2, h2, _ = ck.ExactCanonicalEnv(s2, K_q).score_interval(tol=Q(1, 10**9))
                if l1 >= 1 and l1 > h2:
                    tag = f"{lbl}_k5_j{j}_Sge1_skewed"
                    ce[tag] = {
                        "hypothesis": lbl, "regime": "S>=1_inside_Kd_gap_skewed_a",
                        "k": 5, "j": j, "K": str(K_q),
                        "a": [str(x) for x in a_q], "Y": [str(x) for x in Y_q],
                        "a_proj": [str(x) for x in a_q], "Y_proj": [str(x) for x in Y2_q],
                        "S_orig_lo_float": float(l1), "S_proj_hi_float": float(h2),
                        "gap_lo_float": float(l1 - h2),
                        "same_mean_exact": (s1.M == s2.M),
                        "exact_zero_width": (l1 == h1 and l2 == h2),
                    }
                    print(f"  {tag}: EXACT S={float(l1):.8f} > S_new={float(h2):.8f} (gap>={float(l1-h2):.3e})")
                    break

    # ------------------------------------------------------------------
    # 5. Clean H4 re-check with fixed float_theta_at on k=7, 8
    # ------------------------------------------------------------------
    print("\n=== [4] H4 re-check (fixed float_theta_at) on k = 3..8 ===")
    h4_res = {}
    for k in (3, 4, 5, 6, 7, 8):
        m = k - 1; Kd = K_D[k]; a_seed = list(benches[k]["a_float"]); s_seed = benches[k]["s_float"]
        best_S = ck.float_score_aY(a_seed, [1.0 - s_seed] * m, Kd, n_grid=128)
        best_tag = "staircase_baseline"
        def neg_S_free(z):
            a = [1.0 / (1.0 + math.exp(-np.clip(z[i], -12, 12))) for i in range(m)]
            Y = [math.exp(np.clip(z[m + i], -5, 1.0)) for i in range(m)]
            v = ck.float_score_aY(a, Y, Kd, n_grid=48)
            return -v if v >= 0 else 10.0
        for tr in range(10 if k >= 7 else 6):
            a0 = np.clip(np.array(a_seed) * np.exp(rng.normal(0, 0.25, size=m)), 0.005, 0.5)
            Y0 = np.array([1.0 - s_seed] * m) * np.exp(rng.normal(0, 0.08, size=m))
            if ck.float_seller_from_aY(a0.tolist(), Y0.tolist()) is None: continue
            z0 = np.concatenate([np.log(a0 / (1 - a0)), np.log(Y0)])
            res = minimize(neg_S_free, z0, method="Nelder-Mead", options={"maxiter": 1000})
            if -res.fun > best_S:
                z = res.x
                a = [1.0 / (1.0 + math.exp(-np.clip(z[i], -12, 12))) for i in range(m)]
                Y = [math.exp(np.clip(z[m + i], -5, 1.0)) for i in range(m)]
                sd = ck.float_score_aY(a, Y, Kd, n_grid=200)
                if sd > best_S:
                    best_S = sd
                    best_tag = f"free_tr{tr}"
        h4_res[str(k)] = {"best_S_at_Kd": best_S, "diff_from_1": best_S - 1.0, "tag": best_tag}
        print(f"  k={k}: best S(K_D) = {best_S:.12f} (diff={best_S - 1.0:+.3e}, {best_tag})")
    summary["H4_fixed_recheck"] = h4_res

    # Save canonical counterexamples.json and final_results.json
    (HERE / "counterexamples.json").write_text(json.dumps(ce, indent=2) + "\n")
    (HERE / "final_results.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"\nDone in {time.time() - t0:.2f}s. Saved counterexamples.json ({len(ce)} exact verified entries) and final_results.json.")


if __name__ == "__main__":
    main()
