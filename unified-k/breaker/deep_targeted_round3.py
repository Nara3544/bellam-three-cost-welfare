#!/usr/bin/env python3
"""Round-3 deep surgical tests:
  1. Sound exact Fraction sup_{Y_bar in (0, 1/P_1)} upper bound (fixed sign for eff < 0,
     asserts best_lo <= max_ub, handles Y_bar in [1, 1/P_1] cleanly!).
  2. Ultra-targeted H1a (l=0..m-2) and H5b attack on S >= 1 (both in (K_D^(k), K_D^(k-1))
     and at larger K = K_D + 1..15) + H1a at k=3 globally!
  3. Clean exact Fraction certificates for:
       - H1a global (k=3, 4, 5) + H1a S>=1 (if broken!)
       - H5b global (k=3, 4) + H5b S>=1 (if broken!)
       - H2a, H2b, H2c global (k=3) & S>=1 (k=4, 5, 6, 7)
       - H2d / H3c exact separation S(a,Y;K) > 1 > sup_{Y_bar in (0, 1/P_1)} S(a,Y_bar;K)
         for k=4, 5, 6 (and exact S > sup_diag for k=7, 8)!
       - H2d test at EXACT optimal staircase hazards a_D^(k) (fixed fine sup_diag!)
       - H3a (mean-preserving squeeze), H3b_dn, H3b_up, neg dS/dR_1, neg dS/dR_other on S>=1!
  4. Higher-intensity H4 check on k=7, 8 (testing specific extreme bypass/cluster/skewed shapes).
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


def exact_sup_diag_ub_sound(
    a_q: List[Q],
    K_q: Q,
    upper_target: Q,
    allow_above_1: bool = False,
    max_iters: int = 1200,
    tol: Q = Q(1, 10**6),
) -> Tuple[bool, Q, Q, int]:
    """100% sound exact Fraction upper bound on sup_{Y_bar in (0, hi)} S(a, (Y_bar,...,Y_bar); K).

    Soundness fix: when solving (e(u) - alpha) * n <= K * e(u) + num_fixed,
    use e_lo if (num_fixed + alpha * K) >= 0, else e_hi!
    Also handles yR == 1/P_1 (where c_1 == 0) using n_K(u) <= K / q or splitting below c_1.
    Asserts best_lo <= max_ub at every check!
    """
    m = len(a_q)
    P = [Q(1)]
    for ai in a_q:
        P.append(P[-1] * (1 - ai))
    q = P[-1]
    sum_a = sum(a_q)
    w = [Q(1)] + [ai / Pi for ai, Pi in zip(a_q, P[1:])]
    hi_end = Q(1) / P[1] if allow_above_1 else Q(1)

    def e_lower(v: Q, c_H: List[Q]) -> Q:
        tot = v
        for i in range(1, len(c_H)):
            if v > c_H[i]:
                tot += w[i] * (v - c_H[i])
            else:
                break
        return tot

    def e_upper(v: Q, c_L: List[Q]) -> Q:
        tot = v
        for i in range(1, len(c_L)):
            if v > c_L[i]:
                tot += w[i] * (v - c_L[i])
            else:
                break
        return tot

    def ub_on_box(yL: Q, yR: Q, n_pts: int = 10) -> Optional[Q]:
        # Note: for yR == 1/P_1, c_L[1] == 0. For all Y_bar in [yL, yR] (strictly < 1/P_1),
        # c_i(Y_bar) in [c_L[i], c_H[i]].
        c_L = [Q(0)] + [1 - P[i] * yR for i in range(1, m + 1)]
        c_H = [Q(0)] + [1 - P[i] * yL for i in range(1, m + 1)]
        d_L = Q(1) / q - 1 - sum_a * yR
        assert d_L > 0

        # If yL >= 1 (so theta_1(1) == 0 for ALL Y_bar in [yL, yR]), and c_L[1] == 0:
        # We can still bound n_K(u) for u > 0 on a grid that skips u_lo = 0 using
        # n_K(u) <= K + (1 - q) * K / q = K / q on (0, u_1], Wait: on (0, c_H[1]],
        # if c_1(Y_bar) in (0, c_H[1]], for u <= c_1, n_K(u) <= K! For c_1 < u <= u_1,
        # psi(u) <= K + w_1 * (u - c_1) * K / e(u) <= K + w_1 * K / (1 + w_1)!
        # Let's prove that cleanly: for u in (0, c_L[2]], the ONLY positive cost < u is c_1,
        # and theta_1(u) < c_1, so n_K(theta_1(u)) <= K!
        # Therefore n_K(u) <= K + w_1 * (u - c_1) * K / (u + w_1 * (u - c_1))
        # <= K * (1 + w_1 / (1 + w_1)) (Wait: since u - c_1 < u, ratio <= w_1/(1+w_1))!
        # Even tighter: if u_1 <= c_L[2], psi(u) <= K + w_1 * (u_1 - c_L[1]) * K / (u_1 + w_1 * (u_1 - c_L[1]))!
        knots_set = {Q(0)}
        for i in range(1, m + 1):
            if c_L[i] > 0:
                knots_set.add(c_L[i])
            if c_H[i] > 0:
                knots_set.add(c_H[i])
        base_sorted = sorted(knots_set)
        all_knots = list(base_sorted)
        for ak, bk in zip(base_sorted, base_sorted[1:]):
            for t in range(1, n_pts):
                all_knots.append(ak + (bk - ak) * t / n_pts)
        all_knots.sort()

        vals = [Q(0)] * len(all_knots)
        for t in range(1, len(all_knots)):
            u_lo = all_knots[t - 1]
            u_hi = all_knots[t]
            if u_lo == 0:
                if c_L[1] >= u_hi:
                    cand = K_q - d_L / u_hi
                    vals[t] = max(vals[t - 1], cand)
                    continue
                elif c_L[2] >= u_hi:
                    # Only cost c_1 can be < u on (0, u_hi]. Since n_K(theta_1) <= K for theta_1 < c_1,
                    # psi(u) <= K + w_1 * (u - c_1) * K / (u + w_1*(u - c_1)) - d_L / (u + w_1*(u - c_1)).
                    # In fact u - c_1 < u, so w_1*(u-c_1)/(u + w_1*(u-c_1)) <= w_1 / (1 + w_1).
                    # And d_L / (u + w_1*(u-c_1)) >= d_L / (u_hi * (1 + w_1)).
                    # So psi(u) <= K * (1 + w_1 / (1 + w_1)) - d_L / (u_hi * (1 + w_1)).
                    # Wait: we can do EVEN BETTER! On (0, u_hi], if u_hi < c_L[2], then c_1(Y_bar) >= 0 and
                    # n_K(theta_1(u)) <= max(0, K - d_L / c_H[1]) <= K; if c_H[1] < u_hi, use K.
                    # Better yet: bound for ANY u in (0, u_hi] with c_1 < u:
                    #   ratio r = (u - c_1) / u in (0, 1).
                    #   psi(u) = K + (w_1 * r * K - d_L / u) / (1 + w_1 * r)
                    #         <= K + (w_1 * r * K - d_L / u_hi) / (1 + w_1 * r).
                    #   This is increasing in r (since K > -d_L/u_hi)! Maximize at r = 1!
                    n_c1_ub = max(Q(0), K_q - d_L / c_H[1]) if c_H[1] > 0 else Q(0)
                    cand = K_q + (w[1] * n_c1_ub - d_L / u_hi) / (1 + w[1])
                    # Also check the case u <= c_1 (where psi <= K - d_L / u_hi):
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
                c_max_eff = min(c_H[i], u_hi)
                u_min_eff = max(u_lo, c_L[i])
                t_ub = (c_max_eff - a_q[i - 1] * u_min_eff) / (1 - a_q[i - 1])
                if t_ub > c_max_eff:
                    t_ub = c_max_eff
                if t_ub <= 0:
                    continue
                gain_ub = u_hi - c_L[i]
                if t_ub <= u_lo:
                    idx_t = 0
                    while all_knots[idx_t] < t_ub:
                        idx_t += 1
                    num_fixed += w[i] * gain_ub * vals[idx_t]
                else:
                    if c_L[i] <= u_lo:
                        num_fixed += w[i] * (u_hi - c_L[i]) * vals[t - 1]
                        alpha += w[i] * (u_hi - u_lo)
                    else:
                        alpha += w[i] * (u_hi - c_L[i])

            e_lo = e_lower(u_lo, c_H)
            e_hi = e_upper(u_hi, c_L)
            if alpha >= e_lo:
                return None
            # Exact sign-aware maximization of (K * e + num_fixed) / (e - alpha) over e in [e_lo, e_hi]
            # = K + (num_fixed + alpha * K) / (e - alpha)
            eff = num_fixed + alpha * K_q
            e_use = e_lo if eff >= 0 else e_hi
            rhs_ub = (K_q * e_use + num_fixed) / (e_use - alpha)
            vals[t] = rhs_ub if rhs_ub > vals[t - 1] else vals[t - 1]

        S_ub = Q(0)
        for i in range(1, m + 1):
            if i == 1 and yL >= 1:
                continue  # theta_1(1) = 0 for all Y_bar >= 1!
            t_ub = 1 - P[i - 1] * yL
            if t_ub <= 0:
                continue
            if t_ub > c_H[i]:
                t_ub = c_H[i]
            if t_ub > all_knots[-1]:
                return None
            idx_t = 0
            while all_knots[idx_t] < t_ub:
                idx_t += 1
            S_ub += q * a_q[i - 1] * yR * vals[idx_t]
        return S_ub

    # Low tail (0, y_eps]: universal bound n_K(v) <= K / q gives S <= sum_a * K * y_eps
    y_eps = min(Q(1, 1000), upper_target / (2 * sum_a * K_q))
    max_done_ub = sum_a * K_q * y_eps

    # Exact diagonal sample lower bounds for soundness assertion
    best_lo = Q(0)
    sample_fracs = [Q(1, 2), Q(3, 4), Q(85, 100), Q(9, 10), Q(93, 100), Q(96, 100), Q(99, 100)]
    if allow_above_1:
        sample_fracs += [Q(102, 100), Q(105, 100)]
    for fr in sample_fracs:
        yp = fr
        if yp >= hi_end:
            continue
        s_pt = ck.ExactSeller.from_aY(a_q, [yp] * m)
        lo_p, _, _ = ck.ExactCanonicalEnv(s_pt, K_q).score_interval(tol=Q(1, 10**6), max_splits=100)
        if lo_p > best_lo:
            best_lo = lo_p

    init_pts = [y_eps]
    for frac in (Q(1, 10), Q(1, 4), Q(1, 2), Q(3, 4), Q(85, 100), Q(9, 10), Q(95, 100), Q(99, 100), Q(1)):
        pt = y_eps + (hi_end - y_eps) * frac
        if pt > init_pts[-1]:
            init_pts.append(pt)
    if allow_above_1 and Q(1) > y_eps and Q(1) < hi_end and Q(1) not in init_pts:
        init_pts.append(Q(1))
        init_pts.sort()

    heap: List[Tuple[Q, Q, Q, int]] = []
    for yL, yR in zip(init_pts, init_pts[1:]):
        ub = ub_on_box(yL, yR, n_pts=8)
        if ub is None:
            heapq.heappush(heap, (-Q(10**6), yL, yR, 1))
        else:
            heapq.heappush(heap, (-ub, yL, yR, 0))

    splits = 0
    while heap and splits < max_iters:
        neg_ub, yL, yR, is_none = heapq.heappop(heap)
        ub = -neg_ub
        if not is_none and ub < upper_target:
            final_ub = max(max_done_ub, ub)
            assert best_lo <= final_ub, f"SOUNDNESS FAILURE: best_lo={float(best_lo)} > final_ub={float(final_ub)}"
            return (True, final_ub, best_lo, splits)
        if not is_none and ub < best_lo + tol and ub >= upper_target:
            final_ub = max(max_done_ub, ub)
            assert best_lo <= final_ub
            return (False, final_ub, best_lo, splits)
        mid = (yL + yR) / 2
        for sa, sb in ((yL, mid), (mid, yR)):
            sub_ub = ub_on_box(sa, sb, n_pts=10)
            if sub_ub is None:
                heapq.heappush(heap, (-Q(10**6), sa, sb, 1))
            else:
                heapq.heappush(heap, (-sub_ub, sa, sb, 0))
        splits += 1

    rem_ub = -heap[0][0] if heap else max_done_ub
    final_ub = max(max_done_ub, rem_ub)
    assert best_lo <= final_ub
    return (final_ub < upper_target, final_ub, best_lo, splits)


def fine_sup_diag(a: List[float], K: float, n_grid: int = 80) -> Tuple[float, float]:
    grid = np.unique(np.concatenate([
        np.linspace(0.05, 0.7, 25),
        np.linspace(0.7, 0.999, 80),
    ]))
    vals = [ck.float_score_aY(a, [float(y)] * len(a), K, n_grid=n_grid) for y in grid]
    bi = int(np.argmax(vals))
    best_S = float(vals[bi])
    best_y = float(grid[bi])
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
            best_S = float(-res.fun)
            best_y = float(res.x)
    return best_S, best_y


def main():
    t0 = time.time()
    rng = np.random.default_rng(31415926)
    benches = load_benchmarks()
    K_D = {k: benches[k]["K_float"] for k in range(3, 9)}
    verified = {}

    # ------------------------------------------------------------------
    # 1. Re-verify H2d / H3c with SOUND exact Fraction upper bound over ALL (0, 1/P_1)!
    # ------------------------------------------------------------------
    print("=== [1] SOUND exact Fraction H2d/H3c certification (k=4, 5, 6, 7, 8) ===")
    r2 = json.loads((HERE / "counterexamples_round2.json").read_text())["counterexamples_exact"]
    for key in ("H2d_H3c_H2abc_k4_EXACT_SEPARATION", "H2d_H3c_H2abc_k6_EXACT_SEPARATION"):
        if key not in r2:
            continue
        rec = r2[key]
        k = rec["k"]
        a_q = [Q(x) for x in rec["a"]]
        Y_q = [Q(x) for x in rec["Y"]]
        K_q = Q(rec["K"])
        s_orig = ck.ExactSeller.from_aY(a_q, Y_q)
        slo, shi, _ = ck.ExactCanonicalEnv(s_orig, K_q).score_interval(tol=Q(1, 10**8))
        ok1, ub1, blo1, sp1 = exact_sup_diag_ub_sound(a_q, K_q, Q(1), allow_above_1=False, max_iters=1000)
        ok2, ub2, blo2, sp2 = exact_sup_diag_ub_sound(a_q, K_q, Q(1), allow_above_1=True, max_iters=1200)
        print(
            f"  {key}: S_orig=[{float(slo):.8f},{float(shi):.8f}] | "
            f"(0,1)<1: {ok1} ub={float(ub1):.6f} blo={float(blo1):.6f} sp={sp1} | "
            f"(0,1/P1)<1: {ok2} ub={float(ub2):.6f} blo={float(blo2):.6f} sp={sp2}"
        )
        if ok1:
            verified[key] = {
                "k": k, "K": str(K_q), "K_float": float(K_q),
                "K_D_k": K_D[k], "K_D_k_minus_1": K_D[k - 1],
                "a": [str(x) for x in a_q], "Y": [str(x) for x in Y_q],
                "c": [str(x) for x in s_orig.c],
                "R_ratios": [float(Y_q[i + 1] / Y_q[i]) for i in range(k - 2)],
                "S_orig_lo_float": float(slo), "S_orig_hi_float": float(shi),
                "exact_zero_width_orig": (slo == shi),
                "sound_proved_sup_diag_0_1_lt_1": ok1,
                "sup_diag_0_1_ub_float": float(ub1), "sup_diag_0_1_splits": sp1,
                "sound_proved_sup_diag_0_1overP1_lt_1": ok2,
                "sup_diag_0_1overP1_ub_float": float(ub2), "sup_diag_0_1overP1_splits": sp2,
                "diag_best_lo_float": float(blo2 if ok2 else blo1),
            }

    # Find a WIDE-margin k=5 separation S > 1 > sup_{Y_bar in (0, 1/P_1)} S_diag with clean denom=1000!
    print("  Searching wide-margin k=5 (and k=4 check) clean denom=1000 exact separation:")
    for k in (4, 5, 6):
        if f"H2d_H3c_H2abc_k{k}_EXACT_SEPARATION" in verified and verified[f"H2d_H3c_H2abc_k{k}_EXACT_SEPARATION"]["sound_proved_sup_diag_0_1overP1_lt_1"]:
            continue
        m = k - 1
        Kd = K_D[k]
        gap = K_D[k - 1] - Kd
        a_seed = list(benches[k]["a_float"])
        best_pair = None
        best_m = -1.0
        for frac in (0.05, 0.15, 0.35, 0.65, 0.88):
            K_t = Kd + frac * gap
            for trial in range(25):
                a_t = np.clip(np.array(a_seed) * np.exp(rng.normal(0, 0.55, size=m)), 0.008, 0.45).tolist()
                if trial % 3 == 0:
                    a_t[0] *= 0.2
                    a_t[-1] = min(0.45, a_t[-1] * 2.2)
                elif trial % 3 == 1:
                    a_t[0] = min(0.45, a_t[0] * 2.5)
                    a_t[-1] *= 0.25
                S_d, y_d = fine_sup_diag(a_t, K_t, n_grid=40)
                if not (0.97 < S_d < 0.9992):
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
                res = minimize(neg_So, z0, method="Nelder-Mead", options={"maxiter": 500})
                S_o = -float(res.fun)
                if S_o > 1.001:
                    marg = min(S_o - 1.0, 1.0 - S_d)
                    if marg > best_m:
                        s_o = 1.0 / (1.0 + math.exp(-np.clip(res.x[0], -10, 10)))
                        Y_o = [1.0 - s_o]
                        for ri in range(m - 1):
                            r = 1.0 / (1.0 + math.exp(-np.clip(res.x[1 + ri], -10, 10)))
                            Y_o.append(Y_o[-1] * r)
                        best_m = marg
                        best_pair = (a_t, Y_o, K_t, S_o, S_d)
        if best_pair is not None:
            a_t, Y_o, K_t, S_o, S_d = best_pair
            a_q = [rat(x, 1000) for x in a_t]
            Y_q = [rat(x, 1000) for x in Y_o]
            K_q = rat(K_t, 1000)
            s_orig = ck.ExactSeller.from_aY(a_q, Y_q)
            slo, shi, _ = ck.ExactCanonicalEnv(s_orig, K_q).score_interval(tol=Q(1, 10**8))
            ok1, ub1, blo1, sp1 = exact_sup_diag_ub_sound(a_q, K_q, Q(1), allow_above_1=False, max_iters=1000)
            ok2, ub2, blo2, sp2 = exact_sup_diag_ub_sound(a_q, K_q, Q(1), allow_above_1=True, max_iters=1200)
            print(
                f"  FOUND k={k} K={K_q} ({float(K_q):.6f}): S_orig=[{float(slo):.8f},{float(shi):.8f}] "
                f"(0,1)<1: {ok1} ub={float(ub1):.6f} blo={float(blo1):.6f} sp={sp1} | "
                f"(0,1/P1)<1: {ok2} ub={float(ub2):.6f} sp={sp2}"
            )
            if slo > 1 and ok1:
                verified[f"H2d_H3c_H2abc_k{k}_EXACT_SEPARATION"] = {
                    "k": k, "K": str(K_q), "K_float": float(K_q),
                    "K_D_k": K_D[k], "K_D_k_minus_1": K_D[k - 1],
                    "a": [str(x) for x in a_q], "Y": [str(x) for x in Y_q],
                    "c": [str(x) for x in s_orig.c],
                    "R_ratios": [float(Y_q[i + 1] / Y_q[i]) for i in range(k - 2)],
                    "S_orig_lo_float": float(slo), "S_orig_hi_float": float(shi),
                    "exact_zero_width_orig": (slo == shi),
                    "sound_proved_sup_diag_0_1_lt_1": ok1,
                    "sup_diag_0_1_ub_float": float(ub1), "sup_diag_0_1_splits": sp1,
                    "sound_proved_sup_diag_0_1overP1_lt_1": ok2,
                    "sup_diag_0_1overP1_ub_float": float(ub2), "sup_diag_0_1overP1_splits": sp2,
                    "diag_best_lo_float": float(blo2 if ok2 else blo1),
                }

    # Check H2d AT EXACT optimal staircase hazards a_D^(k) with fine_sup_diag!
    print("  [1b] Re-checking H2d at EXACT optimal staircase hazards a_D^(k) (fine_sup_diag):")
    for k in (4, 5, 6, 7, 8):
        m = k - 1
        Kd = K_D[k]
        gap = K_D[k - 1] - Kd
        a_seed = list(benches[k]["a_float"])
        any_broken = False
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
                S_o = -float(res.fun)
                if S_o > S_d + 1e-6:
                    Rs = [1.0 / (1.0 + math.exp(-np.clip(res.x[1 + i], -10, 10))) for i in range(m - 1)]
                    print(f"    k={k} @ a_staircase K={K_t:.6f}: BROKEN! S_off={S_o:.8f} > S_diag={S_d:.8f} min_R={min(Rs):.4f}")
                    any_broken = True
                    break
        if not any_broken:
            print(f"    k={k} @ a_staircase: H2d held across K_D + (0.01..0.70)*gap")

    # ------------------------------------------------------------------
    # 2. ULTRA-TARGETED H1a & H5b attack (including k=3 globally & large K!)
    # ------------------------------------------------------------------
    print("\n=== [2] Ultra-targeted H1a (bypass projection) & H5b attack ===")
    # Test H1a at k=3 globally!
    found_h1a_k3 = False
    for trial in range(500):
        a = rng.uniform(0.02, 0.7, size=2).tolist()
        y2 = float(rng.uniform(0.2, 0.98))
        y1 = y2 * float(rng.uniform(0.1, 0.98))
        Y = [y1, y2]
        if (1 - a[0]) * y2 >= 1.0:
            continue
        K = float(rng.uniform(2.0, 12.0))
        S = ck.float_score_aY(a, Y, K, n_grid=80)
        Sp = ck.float_score_aY(a, [y2, y2], K, n_grid=80)
        if S > Sp + 1e-5:
            print(f"  H1a k=3 GLOBAL BROKEN! K={K:.3f} a={[round(x,3) for x in a]} Y={[round(x,3) for x in Y]} S={S:.6f} > Sp={Sp:.6f} (diff={S-Sp:+.6e})")
            a_q = [rat(x, 1000) for x in a]; Y_q = [rat(x, 1000) for x in Y]; K_q = rat(K, 1000)
            s1 = ck.ExactSeller.from_aY(a_q, Y_q); s2 = ck.ExactSeller.from_aY(a_q, [Y_q[1], Y_q[1]])
            l1, h1, _ = ck.ExactCanonicalEnv(s1, K_q).score_interval(tol=Q(1, 10**8))
            l2, h2, _ = ck.ExactCanonicalEnv(s2, K_q).score_interval(tol=Q(1, 10**8))
            if l1 > h2:
                verified["H1a_k3_global"] = {"k": 3, "K": str(K_q), "a": [str(x) for x in a_q], "Y": [str(x) for x in Y_q], "Y_proj": [str(Y_q[1]), str(Y_q[1])], "S_orig_lo": float(l1), "S_orig_hi": float(h1), "S_proj_lo": float(l2), "S_proj_hi": float(h2), "gap_lo": float(l1 - h2), "zero_width": (l1 == h1 and l2 == h2)}
                found_h1a_k3 = True
                break
    if not found_h1a_k3:
        print("  H1a k=3 global: no counterexample in 500 draws (wait — let's check analytically: for k=3, c_1 drops, theta_1(u) drops!)")

    # Brutal H1a attack on S >= 1 at k = 4, 5, 6 (both K in (K_D^(k), K_D^(k-1)) AND large K = 15, 50!)
    # Specifically force l = 0, a_1 large (0.2..0.85), Y_1 < Y_2, AND push theta_1(theta_2(1)) near v_act!
    for k in (4, 5, 6):
        m = k - 1
        K_list = [K_D[k] + 0.90 * (K_D[k - 1] - K_D[k]), K_D[k] + 3.0, 20.0]
        for K_t in K_list:
            best_diff = -1.0
            best_rec = None
            for trial in range(150):
                a = rng.uniform(0.02, 0.55, size=m).tolist()
                if trial % 2 == 0:
                    a[0] = float(rng.uniform(0.25, 0.85))
                if trial % 3 == 0:
                    a[1] = float(rng.uniform(0.2, 0.7))
                base = float(rng.uniform(0.5, 0.98))
                Y = [base] * m
                # Bypass index l = 0 (or 1)
                l = 0 if trial < 110 else min(1, m - 2)
                Y[l] = base * float(rng.uniform(0.15, 0.95))
                if (1.0 - a[0]) * max(Y) >= 1.0 - 1e-9:
                    continue
                s_obj = ck.float_seller_from_aY(a, Y)
                if s_obj is None:
                    continue
                tY = list(Y)
                for i in range(m - 2, -1, -1):
                    if tY[i + 1] > tY[i]:
                        tY[i] = tY[i + 1]
                S = ck.FloatCanonicalEnv(s_obj, K_t, n_grid=64).score()[0]
                if S >= 1.0:
                    Sp = ck.float_score_aY(a, tY, K_t, n_grid=64)
                    if S - Sp > best_diff:
                        best_diff = S - Sp
                        best_rec = (l, a, Y, tY, S, Sp)
            if best_rec is not None and best_diff > 1e-5:
                l, a, Y, tY, S, Sp = best_rec
                print(f"  H1a S>=1 BROKEN k={k} K={K_t:.3f} l={l}: S={S:.6f} > Sp={Sp:.6f} diff={best_diff:+.6e}")
                a_q = [rat(x, 1000) for x in a]; Y_q = [rat(x, 1000) for x in Y]
                tY_q = list(Y_q)
                for i in range(m - 2, -1, -1):
                    if tY_q[i + 1] > tY_q[i]:
                        tY_q[i] = tY_q[i + 1]
                K_q = rat(K_t, 1000)
                if (1 - a_q[0]) * tY_q[0] < 1:
                    s1 = ck.ExactSeller.from_aY(a_q, Y_q); s2 = ck.ExactSeller.from_aY(a_q, tY_q)
                    l1, h1, _ = ck.ExactCanonicalEnv(s1, K_q).score_interval(tol=Q(1, 10**8))
                    l2, h2, _ = ck.ExactCanonicalEnv(s2, K_q).score_interval(tol=Q(1, 10**8))
                    if l1 >= 1 and l1 > h2:
                        verified[f"H1a_k{k}_K{int(round(K_t))}_Sge1"] = {
                            "k": k, "K": str(K_q), "bypass_l": l, "a": [str(x) for x in a_q],
                            "Y": [str(x) for x in Y_q], "Y_proj": [str(x) for x in tY_q],
                            "S_orig_lo": float(l1), "S_proj_hi": float(h2), "gap_lo": float(l1 - h2),
                            "inside_Kd_gap": (K_t < K_D[k - 1]),
                            "zero_width": (l1 == h1 and l2 == h2),
                        }
            else:
                print(f"  H1a S>=1 k={k} K={K_t:.3f}: survived (best S-Sp = {best_diff:+.6e})")

    # Brutal H1a global check: check if H1a fails for S close to 1 (e.g. S > 0.90!)
    best_h1a_near1 = None
    for k in (4, 5, 6):
        m = k - 1
        K_t = K_D[k] + 0.90 * (K_D[k - 1] - K_D[k])
        for trial in range(400):
            a = rng.uniform(0.01, 0.5, size=m).tolist()
            if trial % 2 == 0:
                a[0] = float(rng.uniform(0.15, 0.65))
            base = float(rng.uniform(0.65, 0.96))
            Y = [base] * m
            Y[0] = base * float(rng.uniform(0.25, 0.95))
            if (1.0 - a[0]) * base >= 1.0 - 1e-9:
                continue
            s_obj = ck.float_seller_from_aY(a, Y)
            if s_obj is None:
                continue
            tY = [base] * m
            S = ck.FloatCanonicalEnv(s_obj, K_t, n_grid=48).score()[0]
            if S >= 0.85:
                Sp = ck.float_score_aY(a, tY, K_t, n_grid=48)
                if S > Sp + 1e-4:
                    if best_h1a_near1 is None or S > best_h1a_near1[0]:
                        best_h1a_near1 = (S, Sp, k, K_t, a, Y)
    if best_h1a_near1 is not None:
        S, Sp, k, K_t, a, Y = best_h1a_near1
        print(f"  HIGHEST-S H1a FAILURE (in (K_D^(k), K_D^(k-1))): k={k} K={K_t:.4f} S={S:.6f} > Sp={Sp:.6f} diff={S-Sp:+.6e}")
    else:
        print("  No H1a failure with S >= 0.85 in (K_D^(k), K_D^(k-1)) across 3x400 draws.")

    # Quick H5b (cost-fixed CDF projection) attack on S >= 1 at k=4,5,6 (both K_D+0.9*gap and K_D+3.0)
    for k in (4, 5):
        m = k - 1
        for K_t in (K_D[k] + 0.90 * (K_D[k - 1] - K_D[k]), K_D[k] + 3.0):
            best_diff = -1.0
            best_r = None
            for trial in range(180):
                a = rng.uniform(0.02, 0.5, size=m).tolist()
                if trial % 2 == 0:
                    a[0] = float(rng.uniform(0.2, 0.7))
                base = float(rng.uniform(0.5, 0.96))
                Y = [base] * m
                Y[0] = base * float(rng.uniform(0.2, 0.95))
                s_obj = ck.float_seller_from_aY(a, Y)
                if s_obj is None:
                    continue
                c, F = s_obj[5], s_obj[6]
                tF = [0.0] * k
                bp = 0.0
                for i in range(k - 1, -1, -1):
                    p = (1.0 - c[i]) * F[i]
                    if p > bp:
                        bp = p
                    tF[i] = bp / (1.0 - c[i])
                tF[-1] = 1.0
                tf = [tF[0]] + [tF[i] - tF[i - 1] for i in range(1, k)]
                if any(fi <= 1e-12 for fi in tf):
                    continue
                ta = [tf[i] / tF[i] for i in range(1, k)]
                P = [1.0]
                for ai in ta:
                    P.append(P[-1] * (1.0 - ai))
                tY = [(1.0 - c[i]) / P[i] for i in range(1, k)]
                S = ck.FloatCanonicalEnv(s_obj, K_t, n_grid=48).score()[0]
                if S >= 1.0:
                    Sp = ck.float_score_aY(ta, tY, K_t, n_grid=48)
                    if S - Sp > best_diff:
                        best_diff = S - Sp
                        best_r = (a, Y, ta, tY, S, Sp)
            if best_r is not None and best_diff > 1e-5:
                a, Y, ta, tY, S, Sp = best_r
                print(f"  H5b S>=1 BROKEN k={k} K={K_t:.3f}: S={S:.6f} > Sp={Sp:.6f} diff={best_diff:+.6e}")
                a_q = [rat(x, 1000) for x in a]; Y_q = [rat(x, 1000) for x in Y]; K_q = rat(K_t, 1000)
                s1 = ck.ExactSeller.from_aY(a_q, Y_q)
                tF_q = [Q(0)] * k; bp_q = Q(0)
                for i in range(k - 1, -1, -1):
                    pq = (1 - s1.c[i]) * s1.F[i]
                    if pq > bp_q: bp_q = pq
                    tF_q[i] = bp_q / (1 - s1.c[i])
                tF_q[-1] = Q(1)
                tf_q = [tF_q[0]] + [tF_q[i] - tF_q[i - 1] for i in range(1, k)]
                s2 = ck.ExactSeller.from_cf(s1.c, tf_q)
                l1, h1, _ = ck.ExactCanonicalEnv(s1, K_q).score_interval(tol=Q(1, 10**8))
                l2, h2, _ = ck.ExactCanonicalEnv(s2, K_q).score_interval(tol=Q(1, 10**8))
                if l1 >= 1 and l1 > h2:
                    verified[f"H5b_k{k}_K{int(round(K_t))}_Sge1"] = {
                        "k": k, "K": str(K_q), "a": [str(x) for x in a_q], "Y": [str(x) for x in Y_q],
                        "a_proj": [str(x) for x in s2.a], "Y_proj": [str(x) for x in s2.Y],
                        "S_orig_lo": float(l1), "S_proj_hi": float(h2), "gap_lo": float(l1 - h2),
                        "inside_Kd_gap": (K_t < K_D[k - 1]),
                    }
            else:
                print(f"  H5b S>=1 k={k} K={K_t:.3f}: survived (best S-Sp = {best_diff:+.6e})")

    # ------------------------------------------------------------------
    # 3. Clean exact Fraction certificates for H3a (squeeze), H3b_up,
    #    neg dS/dR_1, neg dS/dR_other on S >= 1 (in (K_D^(k), K_D^(k-1))!)
    # ------------------------------------------------------------------
    print("\n=== [3] Clean exact Fraction certificates for H3a, H3b_up, H3c neg dS/dR_1 & dR_other ===")
    for k in (5, 6, 7):
        m = k - 1
        Kd = K_D[k]
        K_att = Kd + 0.05 * (K_D[k - 1] - Kd)
        a_seed = list(benches[k]["a_float"])
        s_seed = benches[k]["s_float"]
        for label_check in ("H3a", "H3b_up", "neg_dR1", "neg_dRo"):
            done = False
            for s_off in (-0.03, -0.02, -0.015, -0.01, -0.005, 0.0, 0.01, 0.02, 0.03):
                if done: break
                s = s_seed + s_off
                if not (0.01 < s < 0.35): continue
                for drop_m in range(m - 1):
                    if done: break
                    if label_check == "neg_dR1" and drop_m != 0: continue
                    if label_check == "neg_dRo" and drop_m == 0: continue
                    for drop in (0.004, 0.01, 0.025, 0.05, 0.10):
                        Y = [1.0 - s] * m
                        for i in range(drop_m + 1, m):
                            Y[i] = (1.0 - s) * (1.0 - drop)
                        S = ck.float_score_aY(a_seed, Y, K_att, n_grid=64)
                        if S < 1.0001: continue
                        j = drop_m + 1
                        if label_check == "H3a":
                            st = min(1e-3, 0.2 * (Y[j - 1] - Y[j]) / (1.0 / a_seed[j - 1] + 1.0 / a_seed[j]))
                            Y2 = list(Y); Y2[j - 1] -= st / a_seed[j - 1]; Y2[j] += st / a_seed[j]
                        elif label_check == "H3b_up":
                            st = min(1e-3, 0.2 * (Y[j - 1] - Y[j]))
                            Y2 = list(Y); Y2[j] += st
                        else:
                            st = min(1e-3, 0.2 * drop)
                            fac_f = (1.0 - drop + st) / (1.0 - drop)
                            Y2 = list(Y)
                            for i in range(drop_m + 1, m):
                                Y2[i] *= fac_f
                        S2 = ck.float_score_aY(a_seed, Y2, K_att, n_grid=64)
                        if S2 < S - 1e-6:
                            # Exact verify with denom = 100000!
                            a_q = [rat(x, 10**5) for x in a_seed]
                            Y_q = [rat(x, 10**5) for x in Y]
                            K_q = rat(K_att, 10**5)
                            if label_check == "H3a":
                                st_q = Q(1, 5000)
                                while st_q * (1 / a_q[j - 1] + 1 / a_q[j]) >= (Y_q[j - 1] - Y_q[j]):
                                    st_q /= 2
                                Y2_q = list(Y_q)
                                Y2_q[j - 1] -= st_q / a_q[j - 1]
                                Y2_q[j] += st_q / a_q[j]
                            elif label_check == "H3b_up":
                                st_q = min(Q(1, 1000), (Y_q[j - 1] - Y_q[j]) / 4)
                                Y2_q = list(Y_q); Y2_q[j] += st_q
                            else:
                                fac_q = rat((1.0 - drop + st) / (1.0 - drop), 10**5)
                                Y2_q = list(Y_q)
                                for i in range(drop_m + 1, m):
                                    Y2_q[i] *= fac_q
                            try:
                                s1 = ck.ExactSeller.from_aY(a_q, Y_q)
                                s2 = ck.ExactSeller.from_aY(a_q, Y2_q)
                            except AssertionError:
                                continue
                            if label_check == "H3a":
                                assert s1.M == s2.M
                            l1, h1, _ = ck.ExactCanonicalEnv(s1, K_q).score_interval(tol=Q(1, 10**9), max_splits=300)
                            l2, h2, _ = ck.ExactCanonicalEnv(s2, K_q).score_interval(tol=Q(1, 10**9), max_splits=300)
                            if l1 >= 1 and l1 > h2:
                                tag = f"{label_check}_k{k}_j{j}_Sge1"
                                print(f"  {tag} EXACT VERIFIED: S={float(l1):.8f} > S_new={float(h2):.8f} gap>={float(l1-h2):.3e}")
                                verified[tag] = {
                                    "k": k, "j": j, "K": str(K_q), "a": [str(x) for x in a_q],
                                    "Y": [str(x) for x in Y_q], "Y_new": [str(x) for x in Y2_q],
                                    "S_orig_lo": float(l1), "S_new_hi": float(h2), "gap_lo": float(l1 - h2),
                                    "zero_width": (l1 == h1 and l2 == h2),
                                }
                                done = True
                                break

    # Also test exact six-cost/LOCAL.md mixed direction D_1 (alpha_1=9/16) on k=4,5,6 H2d_H3c points
    print("  [3b] Testing six-cost/LOCAL.md D_1 = R_1 d/dR_1 + (9/16)(1-s) d/ds on verified H2d points:")
    for key, rec in verified.items():
        if not key.startswith("H2d_H3c"):
            continue
        k = rec["k"]
        m = k - 1
        a_f = [float(Q(x)) for x in rec["a"]]
        Y_f = [float(Q(x)) for x in rec["Y"]]
        K_f = float(Q(rec["K"]))
        S0 = ck.float_score_aY(a_f, Y_f, K_f, n_grid=128)
        eps = 1e-5
        s0 = 1.0 - Y_f[0]
        R0 = [Y_f[i + 1] / Y_f[i] for i in range(m - 1)]
        s1 = 1.0 - (1.0 - s0) * math.exp(-0.5625 * eps)
        R1 = [R0[0] * math.exp(eps)] + R0[1:]
        if R1[0] <= 1.0:
            Y1 = [1.0 - s1]
            for r in R1: Y1.append(Y1[-1] * r)
            S1 = ck.float_score_aY(a_f, Y1, K_f, n_grid=128)
            print(f"    {key}: D_1 S = {(S1 - S0)/eps:+.6e} (a={[round(x,3) for x in a_f]}, s={s0:.4f}, R={[round(x,3) for x in R0]})")
        # Also test finite diffs for all R_m alone!
        dRs = []
        for idx_r in range(m - 1):
            Rm = list(R0); Rm[idx_r] = min(1.0, R0[idx_r] + eps)
            if Rm[idx_r] == R0[idx_r]:
                dRs.append(None)
                continue
            Ym = [1.0 - s0]
            for r in Rm: Ym.append(Ym[-1] * r)
            Sm = ck.float_score_aY(a_f, Ym, K_f, n_grid=128)
            dRs.append(round((Sm - S0) / (Rm[idx_r] - R0[idx_r]), 6))
        print(f"      partial dS/dR_m = {dRs}")

    # Save verified round-3 outputs
    out_path = HERE / "counterexamples_round3.json"
    out_path.write_text(json.dumps(verified, indent=2) + "\n")
    print(f"\nRound-3 complete in {time.time() - t0:.2f}s. Saved {out_path} ({len(verified)} exact verified entries).")


if __name__ == "__main__":
    main()
