#!/usr/bin/env python3
"""Round-2 surgical adversarial falsification & rigorous exact Fraction verification.

Focuses on:
  1. Surgical attack on H1a / H1b / H5b on S >= 1 (strict bypass forced, especially
     l = 0 where c_1 is bypassed by c_2, and l = 1..m-2).
  2. Rigorous exact Fraction certification of H2d / H3c failure on S >= 1 inside
     (K_D^(k), K_D^(k-1)), including an EXHAUSTIVE exact Fraction branch-and-bound
     proof that sup_{Y_bar in (0, 1/P_1)} S(a, (Y_bar,...,Y_bar); K) < 1 (for k=5,
     and < S_orig for k=4,5,6,7,8)! Also probes how close K can get to K_D^(k)
     and whether H2d fails even at the optimal staircase hazards a_D^(k) or inside
     the five-cost/six-cost/seven-cost contact box!
  3. Clean small-denominator exact Fraction certificates for H2a, H2b, H2c, H3a,
     H3b (down & up), dS/dR_1 < 0, dS/dR_other < 0 on S >= 1.
  4. Intense global H4 attack across k = 4, 5, 6, 7, 8 (DE on k=4,5 + high-budget
     bypass/ordered/skewed/cluster multi-start on k=4..8).
  5. Sharp H5a test (inactive first positive cost with S >= 1, both near K_D^(k)
     and near K_D^(k-1)).
"""

from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction as Q
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.optimize import differential_evolution, minimize, minimize_scalar

sys.set_int_max_str_digits(50000)

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import canonical_k as ck  # noqa: E402


def load_benchmarks() -> Dict[int, Dict]:
    data = json.loads((HERE / "witnesses_k8_9_10.json").read_text())
    out = {int(ks): rec for ks, rec in data["benchmarks_k3_to_k10_float"].items()}
    for ks, rec in data["exact_verified_witnesses"].items():
        out[int(ks)]["K_exact_upper"] = rec["K_upper_float"]
        out[int(ks)]["tau_exact_upper"] = rec["tau_upper_float"]
    return out


def rat(x: float, denom: int = 10**4) -> Q:
    return Q(int(round(x * denom)), denom)


def proj_h1a_exact(a: List[Q], Y: List[Q]) -> Optional[List[Q]]:
    tY = list(Y)
    for i in range(len(tY) - 2, -1, -1):
        if tY[i + 1] > tY[i]:
            tY[i] = tY[i + 1]
    if (1 - a[0]) * tY[0] >= 1:
        return None
    return tY


def proj_h1a_float(a: List[float], Y: List[float]) -> Optional[List[float]]:
    tY = list(Y)
    for i in range(len(tY) - 2, -1, -1):
        if tY[i + 1] > tY[i]:
            tY[i] = tY[i + 1]
    if (1.0 - a[0]) * tY[0] >= 1.0 - 1e-12:
        return None
    return tY


def proj_h5b_float(c: List[float], F: List[float]) -> Optional[Tuple[List[float], List[float]]]:
    k = len(c)
    tF = [0.0] * k
    best_p = 0.0
    for i in range(k - 1, -1, -1):
        p = (1.0 - c[i]) * F[i]
        if p > best_p:
            best_p = p
        tF[i] = best_p / (1.0 - c[i])
    if tF[0] <= 1e-14 or tF[-1] > 1.0 + 1e-12:
        return None
    tF[-1] = 1.0
    tf = [tF[0]] + [tF[i] - tF[i - 1] for i in range(1, k)]
    if any(fi <= 1e-14 for fi in tf):
        return None
    ta = [tf[i] / tF[i] for i in range(1, k)]
    P = [1.0]
    for ai in ta:
        P.append(P[-1] * (1.0 - ai))
    tY = [(1.0 - c[i]) / P[i] for i in range(1, k)]
    return ta, tY


def exact_sup_diag_upper_bound(
    a_q: List[Q],
    K_q: Q,
    upper_target: Q,
    allow_above_1: bool = True,
    max_iters: int = 800,
    tol: Q = Q(1, 10**6),
) -> Tuple[bool, Q, Q, int]:
    """Rigorous exact Fraction proof that sup_{Y_bar in (0, hi)} S(a, (Y_bar,...,Y_bar); K) < upper_target.

    Uses exact interval monotonicity on diagonal sellers:
      - As Y_bar increases in [yL, yR]:
          * M = 1 - q(1 + sum(a_i) * Y_bar) DECREASES (so d decreases, d_lo = d(yR), d_hi = d(yL)).
          * c_i = 1 - P_i * Y_bar DECREASES (so c_i in [1 - P_i yR, 1 - P_i yL]).
          * E(v) = v F_j - sum_{l<=j} f_l c_l INCREASES as Y_bar increases.
          * For y_bar <= 1: theta_i(1) = 1 - P_{i-1} * Y_bar DECREASES as Y_bar increases.
          * For y_bar > 1: theta_1(1) = 0, and for i>=2, theta_i(1) = 1 - P_{i-1}*Y_bar (or 0 if <0).
      - Even simpler exact upper bound on n_K(v; Y_bar) for ALL Y_bar in [yL, yR]:
          * Use seller_hi_env constructed from (c_lo = c(yR), d_lo = d(yR))? Wait: lowering c_i
            and lowering d: at fixed v, for any Y_bar in [yL, yR],
            - f_i = q a_i / P_i is CONSTANT (independent of Y_bar!).
            - c_i(Y_bar) in [c_i(yR), c_i(yL)].
            - e(v; Y_bar) >= e(v; yL) (since c_i <= c_i(yL), v - c_i >= v - c_i(yL)!).
            - v - c_i(Y_bar) <= v - c_i(yR).
            - theta_i(v; Y_bar) = c_i(Y_bar) - a_i(v - c_i(Y_bar))/(1-a_i) <= c_i(yL) - a_i(v - c_i(yL))/(1-a_i) = theta_i(v; yL)!
            - d(Y_bar) >= d(yR)!
          * Wait: check! Does that give a 100% rigorous, valid upper bound for ALL Y_bar in [yL, yR]?!
            CHECK EVERY TERM:
            For any fixed v in (0, c_{k-1}(yL)], let j_max = #{i : c_i(yR) < v} (all costs that COULD be < v for some Y_bar in [yL, yR]).
            For each i in 1..j_max-1:
              - v - c_i(Y_bar) <= max(0, v - c_i(yR))!
              - theta_i(v; Y_bar) = v - (v - c_i(Y_bar))/(1-a_i)  [WAIT: on the diagonal, Y_i == Y_j for all i,j, so profits (v - c_m) F_m = q Y_bar - (1-v) F_m strictly DECREASE in m for ALL v <= 1 and ALL Y_bar > 0! NO bypasses ever occur on the diagonal!!]
              - So theta_i(v; Y_bar) <= max(0, v - (v - c_i(yL))/(1-a_i)) = theta_i(v; yL) (WAIT: check! If c_i(Y_bar) < v <= c_i(yL), then (v - c_i(yL))/(1-a_i) <= 0, so v - (v - c_i(yL))/(1-a_i) >= v > c_i(Y_bar) >= theta_i(v; Y_bar)! Still a valid upper bound, though even tighter: theta_i(v; Y_bar) < c_i(Y_bar) <= c_i(yL), so cap at c_i(yL)!!).
            - e(v; Y_bar) >= e(v; yL) (Wait: if v <= c_1(yL), e(v; Y_bar) >= v = e(v; yL)! Always >= e(v; yL) > 0 since v > 0!).
            - numerator = sum w_i * max(0, v - c_i(Y_bar)) * n_K(theta_i(v; Y_bar); Y_bar) - d(Y_bar)
                        <= sum w_i * max(0, v - c_i(yR)) * n_hi(min(c_i(yL), theta_i(v; yL))) - d(yR)!
            - And since psi_hi(u) uses max(0, u - c_i(yR)) (nondecreasing in u), min(c_i(yL), ...) (Wait: theta_i(u; yL) is DECREASING in u!), and e(u; yL) (increasing in u), on any [uL, uR] we have a rigorous exact upper bound on sup_{u in [uL, uR], Y_bar in [yL, yR]} psi(u; Y_bar)!
    Even simpler! We can build a step-function upper bound `U_step` on `n_K(v; Y_bar)` over `Y_bar in [yL, yR]` on a small grid of `v` values, OR just recurse on `[yL, yR]` using a 1-line upper bound `score_diag_ub(a_q, yL, yR, K_q)`!
    Returns (proved_below_target, max_ub_remaining, best_lo_found, n_splits).
    """
    import heapq

    m = len(a_q)
    P = [Q(1)]
    for ai in a_q:
        P.append(P[-1] * (1 - ai))
    q = P[-1]
    sum_a = sum(a_q)
    Fbar = [Q(1) / Pi for Pi in P]
    w = [Q(1)] + [ai / Pi for ai, Pi in zip(a_q, P[1:])]
    hi_end = Q(1) / P[1] if allow_above_1 else Q(1)
    # Note: for Y_bar very close to 1/P_1, c_1 -> 0; we handle [0, hi_end] cleanly (use exact yL = 1/1000 since for y<=1/1000, S<=0!).
    # Quick exact check: for Y_bar <= y_min where K * (1 - y_min) <= d(y_min), wait:
    # Actually d(Y_bar) = 1/q - 1 - sum_a * Y_bar.
    # For Y_bar >= 1: theta_1(1) = 0, and if Y_bar >= 1/P_1 it's infeasible.
    # On [yL, yR] (strictly inside (0, 1/P_1)):
    #   c_L[i] = 1 - P[i] * yR (lowest possible cost)
    #   c_H[i] = 1 - P[i] * yL (highest possible cost)
    #   d_L = 1/q - 1 - sum_a * yR (lowest possible d)
    #   theta_i(1; Y_bar) <= 1 - P[i-1] * yL (highest possible theta_i(1); 0 if <= 0)
    #   Wait: for Y_bar near 1/P_1, 1 - P[0]*yL <= 0 so i=1 is inactive, and we also cap S trivially by
    #   n_K <= K + 1? Wait: we only know n_K <= K + 1 if K <= K_D^(k-1), OR in general on [0, 1]:
    #   For ANY finite seller, n_K(v) <= K + 1 is NOT universally true without (k-1) bound,
    #   WAIT: N_K(v) <= 1 holds at v <= c_{k-1} whenever K < K_D^(k-1) (proved for k<=8? For k=5, gamma_4 = tau_D^(4) IS PROVED!).
    #   Even better: our recursive UB doesn't even need N_K <= 1 — it bounds n_K directly from K and d_L!
    #   Because at Y_bar -> 1/P_1, c_1 -> 0, e(v; Y_bar) = v * Fbar[j] - ... >= sum w_i max(0, v - c_H[i])!
    #   Wait: check when Y_bar >= 1/P_1 - eps! If we use the universal bound from finite-support:
    #   n_K(v) <= K / f_0? Actually at R=0, loss <= (1 - f_0) E(v), wait W = M + E, so psi(u) <= K + (1 - f_0) * n_K(max theta) ...
    #   Even simpler: for any Y_bar in [yL, yR] with yR = 1/P_1, c_1(Y_bar) in (0, c_H[1]], e(v; yL) >= v > 0 for all v > 0!
    #   And on v in (0, c_1(Y_bar)], n_K(v) = max(0, K - d(Y_bar)/v) <= K.
    #   For i = 2..k-1, n_K(theta_i(1)) <= ub computed recursively using c_L, c_H, d_L!
    #   Wait: we don't even have to assume Y_bar is strictly below 1/P_1 — at Y_bar = 1/P_1, c_1 = 0,
    #   which gives a valid (k-1)-cost limit whose score is bounded by the same formula!
    #   Actually even simpler: check S_ub on [yL, yR] for ALL subintervals covering (0, hi_end].

    def e_lower(v: Q, c_H: List[Q]) -> Q:
        if v <= 0:
            return Q(0)
        tot = v  # i = 0, c_0 = 0, w_0 = 1
        for i in range(1, len(c_H)):
            if v > c_H[i]:
                tot += w[i] * (v - c_H[i])
            else:
                break
        return tot

    def make_ub_func(yL: Q, yR: Q, n_pts: int = 12):
        # Compute monotone upper envelope function n_ub(v) for ALL Y_bar in [yL, yR]
        c_L = [Q(0)] + [1 - P[i] * yR for i in range(1, m + 1)]
        c_H = [Q(0)] + [1 - P[i] * yL for i in range(1, m + 1)]
        d_L = Q(1) / q - 1 - sum_a * yR
        assert d_L > 0, f"d_L <= 0 at yR={yR}"

        # Build breakpoints per cost interval using a small grid of v in [c_L[j], c_H[j+1]]
        # Actually use a single sorted list of knots covering (0, c_H[-1]] so n_ub(v) is a
        # right-continuous nondecreasing step upper bound: on (knots[t], knots[t+1]], n <= vals[t+1].
        # Wait: simpler recursive upper bound with memoization on [0, c_H[-1]]:
        # For any v <= c_L[1]: exact max(0, K - d_L / v).
        # More generally, store a step table per segment j: intervals (v_a, v_b] -> ub.
        knots_set = {Q(0)}
        for i in range(1, m + 1):
            if c_L[i] > 0:
                knots_set.add(c_L[i])
            if c_H[i] > 0:
                knots_set.add(c_H[i])
        # Add intermediate knots between c_L[i] and c_H[i+1] for tighter bounds
        base_sorted = sorted(knots_set)
        all_knots = list(base_sorted)
        for a_k, b_k in zip(base_sorted, base_sorted[1:]):
            for t in range(1, n_pts):
                all_knots.append(a_k + (b_k - a_k) * t / n_pts)
        all_knots.sort()

        #vals[t] upper bounds n_K(v; Y_bar) for ALL v <= all_knots[t] and ALL Y_bar in [yL, yR]
        vals = [Q(0)] * len(all_knots)
        for t in range(1, len(all_knots)):
            u_lo = all_knots[t - 1]
            u_hi = all_knots[t]
            # Upper bound sup_{u in (u_lo, u_hi], Y_bar in [yL, yR]} psi(u; Y_bar):
            #Wait: psi(u; Y_bar) = K + (sum_{i: c_i(Y_bar)<u} w_i (u - c_i(Y_bar)) n_K(theta_i(u; Y_bar)) - d(Y_bar)) / e(u; Y_bar)
            #Note: for u in (u_lo, u_hi]:
            #  - if u_hi <= c_L[1], no positive cost is < u, so psi <= K - d_L / u_hi.
            #  - otherwise, e(u; Y_bar) >= e_lower(u_lo, c_H) (if u_lo > 0, else handle carefully).
            #  - for each i >= 1 with c_L[i] < u_hi:
            #      gain u - c_i(Y_bar) <= u_hi - c_L[i]
            #      threshold theta_i(u; Y_bar) = c_i(Y_bar) - a_i/(1-a_i)*(u - c_i(Y_bar))
            #        <= min(c_H[i], c_H[i] - a_i/(1-a_i)*max(0, u_lo - c_H[i]))
            #      LOOK! Check monotonicity of theta_i in Y_bar and u!
            #      theta_i(u; Y_bar) = (c_i(Y_bar) - a_i * u) / (1 - a_i).
            #      It is MAXIMIZED when c_i(Y_bar) is largest (= c_H[i]) and u is smallest (= u_lo)!
            #      AND since cost i is only included when c_i(Y_bar) < u, theta_i < c_i(Y_bar) <= c_H[i]!
            #      So t_ub = min(c_H[i], (c_H[i] - a_i * u_lo) / (1 - a_i))!
            #      Wait: look up vals at the smallest knot >= t_ub (strictly <= u_lo? Wait: if t_ub >= all_knots[t],
            #      we can cap at vals[t-1] ONLY if t_ub <= u_lo! Since c_H[i] - c_L[i] = P[i]*(yR - yL),
            #      when u_lo is right above c_L[i] and yR - yL > 0, we could have t_ub > u_lo!
            #      Wait: for cost i to be ACTIVE at u, we MUST have c_i(Y_bar) < u <= u_hi, so
            #      theta_i(u; Y_bar) = c_i(Y_bar) - a_i/(1-a_i)*(u - c_i(Y_bar)) < c_i(Y_bar) < u <= u_hi!
            #      In fact, if c_i(Y_bar) < u_lo, theta_i < u_lo; if c_i(Y_bar) in [u_lo, u_hi), u - c_i > 0
            #      and gain u - c_i(Y_bar) <= u_hi - u_lo!
            #      So for any Y_bar in [yL, yR] where c_i(Y_bar) < u in (u_lo, u_hi]:
            #        - either c_i(Y_bar) <= u_lo -> theta_i <= u_lo -> n <= vals[t-1]
            #        - or u_lo < c_i(Y_bar) < u_hi -> gain <= u_hi - u_lo, and theta_i < c_i(Y_bar) < u_hi!
            #          Using the implicit linear inequality n_new <= K + (alpha * n_new + beta) / e_lo
            #          with alpha = sum_{i: c_L[i]<u_hi and c_H[i]>u_lo} w_i * (u_hi - u_lo) < e_lo!
            #          WHOA! That solves (e_lo - alpha) * n_new <= K * e_lo + beta EXACTLY without circularity!
            #          (Just ensure u_hi - u_lo is tiny enough, or simply split [yL, yR] so alpha < e_lo!)
            num_fixed = -d_L
            alpha = Q(0)
            for i in range(1, m + 1):
                if c_L[i] >= u_hi:
                    break
                # Bound theta_i(u; Y_bar) for u in (u_lo, u_hi] and c_i(Y_bar) < u:
                c_max_eff = min(c_H[i], u_hi)
                # theta_i = (c_i - a_i * u) / (1 - a_i) <= (c_max_eff - a_i * max(u_lo, c_L[i])) / (1 - a_i)
                u_min_eff = max(u_lo, c_L[i])
                t_ub = (c_max_eff - a_q[i - 1] * u_min_eff) / (1 - a_q[i - 1])
                if t_ub > c_max_eff:
                    t_ub = c_max_eff
                if t_ub <= 0:
                    continue
                gain_ub = u_hi - c_L[i]
                if t_ub <= u_lo:
                    # Strictly in previous table entries!
                    idx_t = 0
                    while all_knots[idx_t] < t_ub:
                        idx_t += 1
                    n_ub_i = vals[idx_t]
                    num_fixed += w[i] * gain_ub * n_ub_i
                else:
                    # Implicit self-reference (only happens on narrow strip c_L[i] < u_hi and t_ub > u_lo)
                    # Note gain_ub <= u_hi - c_L[i]; if c_H[i] > u_lo, split into:
                    #   case c_i <= u_lo: theta_i <= (u_lo - a_i*u_lo)/(1-a_i) = u_lo, gain <= u_hi - c_L[i]
                    #   case c_i > u_lo: gain <= u_hi - u_lo, n <= n_new
                    # Wait: in the first case c_i <= u_lo, theta_i = c_i - a_i(u-c_i)/(1-a_i) < u_lo, so n <= vals[t-1]!
                    # And in the second case c_i in (u_lo, u_hi), gain <= u_hi - u_lo, n <= n_new!
                    if c_L[i] <= u_lo:
                        # Worst of the two cases weighted by gain:
                        # Actually just use n <= max(vals[t-1], n_new) = n_new only for gain <= u_hi - u_lo,
                        # and vals[t-1] for gain <= u_hi - c_L[i]!
                        num_fixed += w[i] * (u_hi - c_L[i]) * vals[t - 1]
                        alpha += w[i] * (u_hi - u_lo)  # excess (n_new - vals[t-1]) only if c_i > u_lo!
                    else:
                        alpha += w[i] * (u_hi - c_L[i])

            # Check denominator e_lo for u in (u_lo, u_hi]
            if u_lo == 0:
                if c_L[1] >= u_hi:
                    cand = K_q - d_L / u_hi
                    vals[t] = max(vals[t - 1], cand)
                    continue
                else:
                    return None  # interval contains c_1 touching 0; split [yL, yR]!
            e_lo = e_lower(u_lo, c_H)
            if alpha >= e_lo:
                return None  # need smaller [yL, yR] or finer knots
            # Solve n <= K + (num_fixed + alpha * (n - vals[t-1])) / e_lo? Wait: for c_L[i] > u_lo we didn't include vals[t-1]!
            # So safely write: n <= K + (num_fixed + alpha * n) / e_lo -> (e_lo - alpha) * n <= K * e_lo + num_fixed
            # (Note that for c_L[i] <= u_lo we included vals[t-1] AND alpha*(u_hi-u_lo) >= 0, which is strictly conservative!)
            # Check monotonicity of num_fixed + alpha * n_new relative to e_lo:
            rhs_ub = (K_q * e_lo + num_fixed) / (e_lo - alpha)
            # Also handle the case where true sup on (u_lo, u_hi] has n = vals[t-1]:
            if rhs_ub < vals[t - 1]:
                vals[t] = vals[t - 1]
            else:
                vals[t] = rhs_ub

        # Now upper bound S(a, Y_bar; K) over all Y_bar in [yL, yR]!
        S_ub = Q(0)
        for i in range(1, m + 1):
            t_ub = 1 - P[i - 1] * yL
            if t_ub <= 0:
                continue
            if t_ub > c_H[i]:
                t_ub = c_H[i]
            idx_t = 0
            while idx_t < len(all_knots) - 1 and all_knots[idx_t] < t_ub:
                idx_t += 1
            if t_ub > all_knots[-1]:
                return None
            n_ub_i = vals[idx_t]
            S_ub += q * a_q[i - 1] * yR * n_ub_i
        return S_ub

    # Quick exact check on low tail [0, y_zero]: if K * (1 - y_zero) <= d(y_zero)?
    # Actually at Y_bar in (0, y_min], theta_i(1) <= 1 - P_{k-2} * y_min; wait at small Y_bar,
    # c_1 = 1 - P_1 Y_bar is close to 1, and theta_1(1) = 1 - Y_bar is close to 1, so n_K(theta_1) is large!
    # Wait: even at Y_bar = 1e-3, S_diag is tiny because coeff q * a_i * Y_bar is O(Y_bar)!
    # Exact upper bound on (0, y_eps]: using universal bound n_K(v) <= K / q! Wait: for any finite seller,
    # at R=0 loss <= (1 - q) E(v), so N_K <= ... wait: even simpler, on [0, y_eps], M >= 1 - q(1 + sum_a * y_eps),
    # and on [0, c_1], n_K <= K; inductively since 1 - c_i = P_i Y_bar <= P_i y_eps, we have
    # n_K(c_j) <= K + (sum_{i<j} w_i * (c_j - c_i) * n_K(c_i) - d) / e(c_j).
    # Actually just include yL = Q(1, 1000) and bound [0, Q(1, 1000)] trivially with n_K <= K / (1 - ...)?
    # Wait: if K < K_D^(k-1), we KNOW n_K <= K + 1; even WITHOUT that, for Y_bar <= y_eps,
    # c_i >= 1 - P_i * y_eps, so e(c_j) <= 1 + ... and psi(u) <= K + (1/q) * max_n? No,
    # for u <= c_{k-1}, E(u) = u*q + sum_{i=1}^{j-1} f_i(u-c_i). Let's derive a 1-line universal bound on n_K(u):
    # At every u, E(u) * (n_K(u) - K) <= sum_{i>=1} f_i (u - c_i)^+ n_K(c_i) - M.
    # For u <= c_1, n_K(u) <= K. For u in (c_1, c_2], n_K(u) <= K + f_1(u-c_1) K / (q u + f_1(u-c_1)) <= 2 K? No:
    # sum_{i>=1} f_i(u-c_i)^+ / E(u) <= 1 - q * u / E(u) <= 1 - q!
    # Wait: if n_K(c_{j-1}) <= B_{j-1}, then n_K(c_j) <= K + (1 - q) * B_{j-1}!
    # So n_K(c_{k-1}) <= K / q ALWAYS holds unconditionally for EVERY seller and EVERY K > 0!!
    # Check that!!
    # Prove inductively n_K(v) <= K / q for all v <= c_{k-1}:
    #   If n_K(theta_i(u)) <= K / q for all i >= 1:
    #   sum_{i>=1} f_i (u - c_i)^+ n_K(theta_i(u)) <= (K / q) * (E(u) - q u) = (K / q) E(u) - K u.
    #   Wait: divide by E(u) and add K: K + K/q - K*u/E(u) - M/E(u). Wait no! That's K + K/q!
    #   Use (1 - q) instead! For any u > 0, E(u) = q*u + sum_{i>=1} f_i (u - c_i)^+.
    #   Since u > u - c_i, we have E(u) >= q*u + sum_{i>=1} f_i (u - c_i)^+, so
    #   sum_{i>=1} f_i (u - c_i)^+ <= (1 - q) * E(u)!!
    #   Check: (1 - q) E(u) - sum_{i>=1} f_i (u - c_i)^+ = (1 - q) q u - q sum_{i>=1} f_i (u - c_i)^+
    #          = q * sum_{i>=1} f_i [u - (u - c_i)^+] >= 0!!
    #   YES!! Therefore, if n_K <= K / q inductively, then:
    #   psi(u) <= K + (1 - q) * (K / q) - M / E(u) < K + K/q - K = K / q!!
    # OH WHAT A GORGEOUS 2-LINE UNIVERSAL BOUND: n_K(v) < K / q FOR ALL v, ALL k-cost sellers, ALL K > 0!
    # (Proof: sum_{i>=1} f_i(u-c_i)^+ / E(u) <= 1 - q, because q*u >= q*(u-c_i)^+ and sum_{i>=1} f_i = 1-q!
    #  Indeed, at R=0, buyer bids 0 for profit q*v, welfare >= M + q*v >= q*(M + E(v)), so max loss fraction <= 1-q!)
    y_eps = Q(1, 1000)
    # On (0, y_eps]: S(a, Y_bar; K) <= q * sum_a * y_eps * (K / q) = sum_a * K * y_eps!
    s_low_ub = sum_a * K_q * y_eps
    max_ub = s_low_ub
    if s_low_ub >= upper_target:
        # Shrink y_eps until trivially < upper_target / 2
        y_eps = upper_target / (2 * sum_a * K_q)
        max_ub = sum_a * K_q * y_eps

    # Also evaluate exact diagonal at a few points to get best_lo
    best_lo = Q(0)
    for num in (1, 5, 8, 9, 10, 12, 15, 20, 40, 80, 90, 95, 98):
        yp = hi_end * Q(num, 100)
        if yp >= 1 / P[1]:
            continue
        s_pt = ck.ExactSeller.from_aY(a_q, [yp] * m)
        lo_p, _, _ = ck.ExactCanonicalEnv(s_pt, K_q).score_interval(tol=Q(1, 10**6), max_splits=100)
        if lo_p > best_lo:
            best_lo = lo_p

    # Priority queue over [yL, yR] covering [y_eps, hi_end]
    # Note: for high end near 1/P_1, if allow_above_1 is True, stop slightly before 1/P_1 only after proving [1/P_1 - eps, 1/P_1] < upper_target!
    # Wait: at Y_bar in [1, 1/P_1], theta_1(1) = 0, and S <= sum_{i=2}^{k-1} q a_i Y_bar n_K(theta_i(1)).
    # Our make_ub_func handles [yL, 1/P_1] directly too as long as d_L > 0! Check d(1/P_1):
    # c_1 = 0, c_2..c_{k-1} > 0, so M > 0 and d(1/P_1) > 0 strictly!
    heap: List[Tuple[Q, Q, Q, int]] = []
    # Seed with initial partition of [y_eps, hi_end]
    init_pts = [y_eps]
    for frac in (Q(1, 10), Q(1, 4), Q(1, 2), Q(3, 4), Q(85, 100), Q(9, 10), Q(95, 100), Q(99, 100), Q(1)):
        pt = y_eps + (hi_end - y_eps) * frac
        if pt > init_pts[-1]:
            init_pts.append(pt)
    if allow_above_1:
        # Ensure 1 is a clean boundary
        if Q(1) > y_eps and Q(1) < hi_end and Q(1) not in init_pts:
            init_pts.append(Q(1))
            init_pts.sort()

    for yL, yR in zip(init_pts, init_pts[1:]):
        ub = make_ub_func(yL, yR, n_pts=8)
        if ub is None:
            heapq.heappush(heap, (-Q(10**6), yL, yR, 1))
        else:
            heapq.heappush(heap, (-ub, yL, yR, 0))

    splits = 0
    while heap and splits < max_iters:
        neg_ub, yL, yR, is_none = heapq.heappop(heap)
        ub = -neg_ub
        if not is_none and ub < upper_target:
            # All remaining items have smaller ub < upper_target!
            return (True, max(max_ub, ub), best_lo, splits)
        if not is_none and ub < best_lo + tol and ub >= upper_target:
            return (False, ub, best_lo, splits)
        mid = (yL + yR) / 2
        for sa, sb in ((yL, mid), (mid, yR)):
            sub_ub = make_ub_func(sa, sb, n_pts=10)
            if sub_ub is None:
                heapq.heappush(heap, (-Q(10**6), sa, sb, 1))
            else:
                heapq.heappush(heap, (-sub_ub, sa, sb, 0))
        splits += 1

    rem_ub = -heap[0][0] if heap else max_ub
    return (rem_ub < upper_target, max(max_ub, rem_ub), best_lo, splits)


def main():
    t0 = time.time()
    rng = np.random.default_rng(7772026)
    benches = load_benchmarks()
    K_D = {k: benches[k]["K_float"] for k in range(3, 9)}
    ce_out: Dict[str, Dict] = {}

    # ------------------------------------------------------------------
    # 1. Surgical H1a / H1b / H5b attack on S >= 1 (forcing strict bypass!)
    # ------------------------------------------------------------------
    print("=== [1] Surgical H1a / H5b attack on S >= 1 (STRICT bypass forced, especially l=0!) ===")
    for k in (4, 5, 6, 7, 8):
        m = k - 1
        Kd = K_D[k]
        K_hi = Kd + 0.90 * (K_D[k - 1] - Kd)
        a_seed = list(benches[k]["a_float"])
        s_seed = benches[k]["s_float"]
        best_gap = -1.0
        best_rec = None

        for l in range(m - 1):  # bypassed cost index l: force Y_l <= rho * Y_{l+1} with rho < 0.995
            for trial in range(6):
                def obj_h1a(z):
                    a = [1.0 / (1.0 + math.exp(-np.clip(z[i], -12, 12))) for i in range(m)]
                    # Base ordered Y_hat, then pull Y[l] strictly down to rho * Y_hat[l+1]
                    s = 1.0 / (1.0 + math.exp(-np.clip(z[m], -10, 10)))
                    Y = [1.0 - s]
                    for r_i in range(m - 1):
                        r = 1.0 / (1.0 + math.exp(-np.clip(z[m + 1 + r_i], -10, 10)))
                        Y.append(Y[-1] * r)
                    # Force strict bypass at index l: pull Y[l] = rho * Y[l+1], rho in [0.3, 0.99]
                    rho = 0.3 + 0.69 / (1.0 + math.exp(-np.clip(z[2 * m], -10, 10)))
                    Y[l] = rho * Y[l + 1]
                    # Also optionally pull l+1 slightly? No, pure single bypass first!
                    seller = ck.float_seller_from_aY(a, Y)
                    if seller is None:
                        return 10.0
                    tY = proj_h1a_float(a, Y)
                    if tY is None:
                        return 10.0
                    S = ck.FloatCanonicalEnv(seller, K_hi, n_grid=48).score()[0]
                    if S < 1.0:
                        return 5.0 * (1.0 - S)
                    Sp = ck.float_score_aY(a, tY, K_hi, n_grid=48)
                    if Sp < 0.0:
                        return 10.0
                    return -(S - Sp)

                a0 = np.clip(np.array(a_seed) * np.exp(rng.normal(0, 0.35, size=m)), 0.005, 0.55)
                if l == 0 and trial % 2 == 0:
                    a0[0] = float(rng.uniform(0.15, 0.5))
                s0 = float(np.clip(s_seed * np.exp(rng.normal(0, 0.4)), 0.01, 0.25))
                R0 = np.clip(1.0 - rng.exponential(0.03, size=m - 1), 0.7, 0.999)
                rho0 = float(rng.uniform(-2.0, 2.0))
                z0 = np.concatenate([np.log(a0 / (1 - a0)), [math.log(s0 / (1 - s0))], np.log(R0 / (1 - R0)), [rho0]])
                res = minimize(obj_h1a, z0, method="Nelder-Mead", options={"maxiter": 600})
                if res.fun < 0.0 and -res.fun > best_gap:
                    z = res.x
                    a = [1.0 / (1.0 + math.exp(-np.clip(z[i], -12, 12))) for i in range(m)]
                    s = 1.0 / (1.0 + math.exp(-np.clip(z[m], -10, 10)))
                    Y = [1.0 - s]
                    for r_i in range(m - 1):
                        r = 1.0 / (1.0 + math.exp(-np.clip(z[m + 1 + r_i], -10, 10)))
                        Y.append(Y[-1] * r)
                    rho = 0.3 + 0.69 / (1.0 + math.exp(-np.clip(z[2 * m], -10, 10)))
                    Y[l] = rho * Y[l + 1]
                    tY = proj_h1a_float(a, Y)
                    S = ck.float_score_aY(a, Y, K_hi, n_grid=128)
                    Sp = ck.float_score_aY(a, tY, K_hi, n_grid=128)
                    if S >= 1.0 and S - Sp > best_gap:
                        best_gap = S - Sp
                        best_rec = (l, rho, a, Y, tY, S, Sp)
        if best_rec is not None:
            l, rho, a, Y, tY, S, Sp = best_rec
            print(f"  k={k} K={K_hi:.6f}: H1a BROKEN ON S>=1 at bypass l={l} (rho={rho:.4f})! S={S:.8f} > Sp={Sp:.8f} diff={S-Sp:+.6e}")
            # Verify exact Fraction!
            for denom in (10**5, 10**6):
                a_q = [rat(x, denom) for x in a]
                Y_q = [rat(x, denom) for x in Y]
                K_q = rat(K_hi, denom)
                tY_q = proj_h1a_exact(a_q, Y_q)
                if tY_q is None:
                    continue
                try:
                    s1 = ck.ExactSeller.from_aY(a_q, Y_q)
                    s2 = ck.ExactSeller.from_aY(a_q, tY_q)
                except AssertionError:
                    continue
                e1_lo, e1_hi, _ = ck.ExactCanonicalEnv(s1, K_q).score_interval(tol=Q(1, 10**8), max_splits=400)
                e2_lo, e2_hi, _ = ck.ExactCanonicalEnv(s2, K_q).score_interval(tol=Q(1, 10**8), max_splits=400)
                if e1_lo >= 1 and e1_lo > e2_hi:
                    print(f"    -> EXACT VERIFIED (denom={denom}): S=[{float(e1_lo):.8f},{float(e1_hi):.8f}] > Sp=[{float(e2_lo):.8f},{float(e2_hi):.8f}] gap>={float(e1_lo-e2_hi):.6e}")
                    ce_out[f"H1a_k{k}_Sge1"] = {
                        "k": k, "bypass_index_0based": l, "denom": denom, "K": str(K_q),
                        "a": [str(x) for x in a_q], "Y": [str(x) for x in Y_q],
                        "Y_proj": [str(x) for x in tY_q],
                        "S_orig_float": float((e1_lo + e1_hi) / 2),
                        "S_proj_float": float((e2_lo + e2_hi) / 2),
                        "gap_lo_float": float(e1_lo - e2_hi),
                        "zero_width": (e1_lo == e1_hi and e2_lo == e2_hi),
                    }
                    break
        else:
            print(f"  k={k} K={K_hi:.6f}: H1a survived strict-bypass S>=1 attack across all l=0..{m-2}")

    # Quick forced-bypass test for H1a at larger K (e.g. K = 8.0) just to know the mechanism!
    print("  [1b] Checking H1a on S >= 1 at larger K = K_D^(k) + 1.0 (to test if H1a fails structurally):")
    for k in (4, 5):
        m = k - 1
        K_big = K_D[k] + 1.0
        a_seed = list(benches[k]["a_float"])
        found = False
        for l in range(m - 1):
            for trial in range(10):
                a = np.clip(np.array(a_seed) * np.exp(rng.normal(0, 0.5, size=m)), 0.01, 0.6).tolist()
                if l == 0:
                    a[0] = float(rng.uniform(0.15, 0.55))
                Y = [float(rng.uniform(0.85, 0.96))] * m
                Y[l] *= float(rng.uniform(0.25, 0.92))
                seller = ck.float_seller_from_aY(a, Y)
                if seller is None:
                    continue
                tY = proj_h1a_float(a, Y)
                if tY is None:
                    continue
                S = ck.FloatCanonicalEnv(seller, K_big, n_grid=64).score()[0]
                if S >= 1.0:
                    Sp = ck.float_score_aY(a, tY, K_big, n_grid=64)
                    if S > Sp + 1e-4:
                        print(f"    k={k} K={K_big:.3f} l={l}: H1a BROKEN ON S>=1! S={S:.6f} > Sp={Sp:.6f} diff={S-Sp:+.6e}")
                        found = True
                        break
            if found:
                break
        if not found:
            print(f"    k={k} K={K_big:.3f}: no strict-bypass H1a violation found in 10x{m-1} random draws")

    # ------------------------------------------------------------------
    # 2. Exact H2d / H3c verification (with EXHAUSTIVE exact Fraction proof
    #    that sup_{Y_bar in (0, 1/P_1)} S_diag(Y_bar) < 1 at k=5!)
    #    PLUS: check H2d at a = a_D^(k) (optimal staircase hazards!) and
    #    check how close K can get to K_D^(k) while breaking H2d on S >= 1!
    # ------------------------------------------------------------------
    print("\n=== [2] Deep H2d / H3c verification & contact-box / near-K_D probe ===")
    # Load our round-1 verified H2d k=5 candidate from scan_summary_raw.json if present
    raw_prev = json.loads((HERE / "scan_summary_raw.json").read_text()) if (HERE / "scan_summary_raw.json").exists() else {}
    # Actually re-find an ultra-clean, ultra-dramatic k=4 and k=5 H2d/H3c counterexample!
    for k in (4, 5, 6, 7, 8):
        m = k - 1
        Kd = K_D[k]
        gap = K_D[k - 1] - Kd
        a_seed = list(benches[k]["a_float"])
        # (a) First test AT the exact staircase hazards a_seed with K = Kd + eps!
        for frac in (0.01, 0.05, 0.2, 0.6):
            K_t = Kd + frac * gap
            # sup diag at a_seed
            grid = np.linspace(0.75, 0.99, 60)
            vals = [ck.float_score_aY(a_seed, [float(y)] * m, K_t, n_grid=64) for y in grid]
            bi = int(np.argmax(vals))
            res_d = minimize_scalar(
                lambda y: -ck.float_score_aY(a_seed, [float(y)] * m, K_t, n_grid=64),
                bounds=(float(grid[max(0, bi - 1)]), float(grid[min(len(grid) - 1, bi + 1)])),
                method="bounded",
            )
            S_diag = -float(res_d.fun)
            y_diag = float(res_d.x)

            def neg_S_ord(z):
                s = 1.0 / (1.0 + math.exp(-np.clip(z[0], -10, 10)))
                Y = [1.0 - s]
                for ri in range(m - 1):
                    r = 1.0 / (1.0 + math.exp(-np.clip(z[1 + ri], -10, 10)))
                    Y.append(Y[-1] * r)
                v = ck.float_score_aY(a_seed, Y, K_t, n_grid=64)
                return -v if v >= 0 else 10.0

            best_off = S_diag
            best_R = None
            for tr in range(4):
                s0 = np.clip(1.0 - y_diag, 0.02, 0.3)
                R0 = np.clip(1.0 - rng.exponential(0.05, size=m - 1), 0.5, 0.999)
                z0 = np.concatenate([[math.log(s0 / (1 - s0))], np.log(R0 / (1 - R0))])
                r_opt = minimize(neg_S_ord, z0, method="Nelder-Mead", options={"maxiter": 500})
                if -r_opt.fun > best_off + 1e-6:
                    best_off = -float(r_opt.fun)
                    best_R = [1.0 / (1.0 + math.exp(-np.clip(r_opt.x[1 + i], -10, 10))) for i in range(m - 1)]
            if best_R is not None:
                print(f"  k={k} @ a_staircase, K=K_D+{frac:.2f}*gap={K_t:.6f}: H2d BROKEN EVEN AT STAIRCASE a! S_off={best_off:.8f} > sup_diag={S_diag:.8f} min_R={min(best_R):.4f}")
                break
        else:
            print(f"  k={k} @ a_staircase: H2d held across K_D+(0.01..0.6)*gap")

    # (b) EXHAUSTIVE exact Fraction proof of S(a, Y; K) > 1 > sup_{Y_bar in (0, 1/P_1)} S(a, Y_bar; K) for k=4 and k=5 (and k=6,7,8)!
    print("  [2b] Building CLEAN exact Fraction certificates for H2d (S_orig > 1 > sup_diag over ALL (0, 1/P_1)!):")
    for k in (4, 5, 6):
        m = k - 1
        Kd = K_D[k]
        gap = K_D[k - 1] - Kd
        a_seed = list(benches[k]["a_float"])
        # Search for a clean (a, Y, K) where S_orig > 1.001 AND sup_diag < 0.998 (huge margin for fast exact proof!)
        best_margin = -1.0
        best_cand = None
        for frac in (0.04, 0.12, 0.25, 0.50, 0.80):
            K_t = Kd + frac * gap
            for trial in range(14):
                a_t = np.clip(np.array(a_seed) * np.exp(rng.normal(0, 0.45, size=m)), 0.01, 0.45).tolist()
                if trial % 4 == 0:
                    a_t[0] *= 0.25
                    a_t[-1] = min(0.45, a_t[-1] * 2.0)
                elif trial % 4 == 1:
                    a_t[0] = min(0.45, a_t[0] * 2.2)
                    a_t[-1] *= 0.35
                # Fast sup_diag
                grid = np.linspace(0.5, 0.999, 36)
                svals = [ck.float_score_aY(a_t, [float(y)] * m, K_t, n_grid=40) for y in grid]
                bi = int(np.argmax(svals))
                res_d = minimize_scalar(
                    lambda y: -ck.float_score_aY(a_t, [float(y)] * m, K_t, n_grid=40),
                    bounds=(float(grid[max(0, bi - 1)]), float(grid[min(len(grid) - 1, bi + 1)])),
                    method="bounded",
                )
                S_diag = -float(res_d.fun)
                if S_diag > 1.000 or S_diag < 0.96:
                    continue
                y_diag = float(res_d.x)

                def neg_S_ord(z):
                    s = 1.0 / (1.0 + math.exp(-np.clip(z[0], -10, 10)))
                    Y = [1.0 - s]
                    for ri in range(m - 1):
                        r = 1.0 / (1.0 + math.exp(-np.clip(z[1 + ri], -10, 10)))
                        Y.append(Y[-1] * r)
                    v = ck.float_score_aY(a_t, Y, K_t, n_grid=40)
                    return -v if v >= 0 else 10.0

                s0 = np.clip(1.0 - y_diag, 0.02, 0.35)
                R0 = np.clip(1.0 - rng.exponential(0.12, size=m - 1), 0.35, 0.99)
                z0 = np.concatenate([[math.log(s0 / (1 - s0))], np.log(R0 / (1 - R0))])
                res = minimize(neg_S_ord, z0, method="Nelder-Mead", options={"maxiter": 450})
                S_ord = -float(res.fun)
                if S_ord > 1.0005 and S_diag < 0.999:
                    margin = min(S_ord - 1.0, 1.0 - S_diag)
                    if margin > best_margin:
                        s_o = 1.0 / (1.0 + math.exp(-np.clip(res.x[0], -10, 10)))
                        Y_o = [1.0 - s_o]
                        for ri in range(m - 1):
                            r = 1.0 / (1.0 + math.exp(-np.clip(res.x[1 + ri], -10, 10)))
                            Y_o.append(Y_o[-1] * r)
                        best_margin = margin
                        best_cand = (a_t, Y_o, K_t, S_ord, S_diag, y_diag)
        if best_cand is not None:
            a_t, Y_o, K_t, S_ord, S_diag, y_diag = best_cand
            # Round to ultra-clean denominator 1000 (or 10000)!
            for denom in (1000, 10000):
                a_q = [rat(x, denom) for x in a_t]
                Y_q = [rat(x, denom) for x in Y_o]
                K_q = rat(K_t, denom)
                try:
                    s_orig = ck.ExactSeller.from_aY(a_q, Y_q)
                except AssertionError:
                    continue
                if not s_orig.is_ordered_Y():
                    continue
                slo, shi, _ = ck.ExactCanonicalEnv(s_orig, K_q).score_interval(tol=Q(1, 10**8), max_splits=300)
                if slo <= 1:
                    continue
                # Exhaustively prove sup_{Y_bar in (0, 1)} S_diag < 1 in exact Fraction!
                # AND also try allow_above_1=True!
                ok1, ub1, blo1, sp1 = exact_sup_diag_upper_bound(a_q, K_q, Q(1), allow_above_1=False, max_iters=600)
                ok2, ub2, blo2, sp2 = exact_sup_diag_upper_bound(a_q, K_q, Q(1), allow_above_1=True, max_iters=800) if ok1 else (False, Q(2), blo1, 0)
                print(
                    f"  k={k} denom={denom} K={K_q} ({float(K_q):.6f}): S_orig=[{float(slo):.8f},{float(shi):.8f}] > 1! "
                    f"ALL-diag(0,1)<1: {ok1} (ub={float(ub1):.6f}, best_lo={float(blo1):.6f}, splits={sp1}); "
                    f"ALL-diag(0,1/P1)<1: {ok2} (ub={float(ub2):.6f}, splits={sp2})"
                )
                if ok1:
                    # Also compute exact diagonal at Y_1, Y_{k-1}, mean-preserving Y_bar
                    s_h2a = ck.ExactSeller.from_aY(a_q, [Y_q[0]] * m)
                    s_h2b = ck.ExactSeller.from_aY(a_q, [Y_q[-1]] * m)
                    y_mp = sum(ai * yi for ai, yi in zip(a_q, Y_q)) / sum(a_q)
                    s_h2c = ck.ExactSeller.from_aY(a_q, [y_mp] * m)
                    h2a_hi = ck.ExactCanonicalEnv(s_h2a, K_q).score_interval(tol=Q(1, 10**8), max_splits=200)[1]
                    h2b_hi = ck.ExactCanonicalEnv(s_h2b, K_q).score_interval(tol=Q(1, 10**8), max_splits=200)[1]
                    h2c_hi = ck.ExactCanonicalEnv(s_h2c, K_q).score_interval(tol=Q(1, 10**8), max_splits=200)[1]
                    ce_out[f"H2d_H3c_H2abc_k{k}_EXACT_SEPARATION"] = {
                        "k": k, "denom": denom, "K": str(K_q), "K_float": float(K_q),
                        "a": [str(x) for x in a_q], "Y": [str(x) for x in Y_q],
                        "c": [str(x) for x in s_orig.c],
                        "R_ratios": [float(Y_q[i + 1] / Y_q[i]) for i in range(m - 1)],
                        "S_orig_lo": float(slo), "S_orig_hi": float(shi),
                        "exact_zero_width_orig": (slo == shi),
                        "proved_sup_diag_0_1_lt_1": ok1,
                        "sup_diag_0_1_ub": float(ub1),
                        "sup_diag_0_1_splits": sp1,
                        "proved_sup_diag_0_1overP1_lt_1": ok2,
                        "sup_diag_0_1overP1_ub": float(ub2) if ok2 else None,
                        "sup_diag_0_1overP1_splits": sp2,
                        "diag_best_lo_found": float(blo1),
                        "H2a_Y1_hi": float(h2a_hi),
                        "H2b_Ym_hi": float(h2b_hi),
                        "H2c_meanpres_hi": float(h2c_hi),
                        "note": (
                            "Simultaneously refutes H2a, H2b, H2c, H2d, and H3c (no fixed-a ascent to diagonal) "
                            "on S >= 1 strictly inside (K_D^(k), K_D^(k-1))!"
                        ),
                    }
                    break
        else:
            print(f"  k={k}: no wide-margin S>1>sup_diag found (will verify S>sup_diag>1 separately)")

    # ------------------------------------------------------------------
    # 3. Clean exact Fraction certificates for H3a (squeeze), H3b (dn/up),
    #    and negative dS/dR_1, dS/dR_other on S >= 1!
    # ------------------------------------------------------------------
    print("\n=== [3] Exact Fraction verification of H3a, H3b, neg dS/dR_1, neg dS/dR_other on S >= 1 ===")
    for k in (5, 6, 7):
        m = k - 1
        Kd = K_D[k]
        K_att = Kd + 0.05 * (K_D[k - 1] - Kd)
        a_seed = list(benches[k]["a_float"])
        s_seed = benches[k]["s_float"]
        found_sq = False
        found_dR1 = False
        found_dRo = False
        found_dn = False
        found_up = False
        for s_off in (-0.03, -0.02, -0.015, -0.01, -0.005, 0.0, 0.005, 0.01, 0.02, 0.03):
            s = s_seed + s_off
            if not (0.01 < s < 0.4):
                continue
            for drop_m in range(m - 1):
                for drop in (0.005, 0.02, 0.05, 0.10, 0.18):
                    Y = [1.0 - s] * m
                    for i in range(drop_m + 1, m):
                        Y[i] = (1.0 - s) * (1.0 - drop)
                    S = ck.float_score_aY(a_seed, Y, K_att, n_grid=64)
                    if S < 1.0002:
                        continue
                    j = drop_m + 1
                    # H3a: finite mean-preserving squeeze step
                    step = min(1e-3, 0.25 * (Y[j - 1] - Y[j]) / (1.0 / a_seed[j - 1] + 1.0 / a_seed[j]))
                    Y_sq = list(Y)
                    Y_sq[j - 1] -= step / a_seed[j - 1]
                    Y_sq[j] += step / a_seed[j]
                    if not found_sq and ck.float_score_aY(a_seed, Y_sq, K_att, n_grid=64) < S - 1e-6:
                        a_q = [rat(x, 10**5) for x in a_seed]
                        Y_q = [rat(x, 10**5) for x in Y]
                        K_q = rat(K_att, 10**5)
                        st_q = Q(1, 2000)
                        while st_q * (1 / a_q[j - 1] + 1 / a_q[j]) >= (Y_q[j - 1] - Y_q[j]):
                            st_q /= 2
                        Y_sq_q = list(Y_q)
                        Y_sq_q[j - 1] -= st_q / a_q[j - 1]
                        Y_sq_q[j] += st_q / a_q[j]
                        s1 = ck.ExactSeller.from_aY(a_q, Y_q)
                        s2 = ck.ExactSeller.from_aY(a_q, Y_sq_q)
                        assert s1.M == s2.M
                        l1, h1, _ = ck.ExactCanonicalEnv(s1, K_q).score_interval(tol=Q(1, 10**9), max_splits=300)
                        l2, h2, _ = ck.ExactCanonicalEnv(s2, K_q).score_interval(tol=Q(1, 10**9), max_splits=300)
                        if l1 >= 1 and l1 > h2:
                            found_sq = True
                            print(f"  H3a (mean-pres squeeze) EXACT BROKEN k={k} j={j}: S={float(l1):.8f} > S_sq={float(h2):.8f} gap>={float(l1-h2):.3e}")
                            ce_out[f"H3a_k{k}_Sge1"] = {
                                "k": k, "j": j, "K": str(K_q), "a": [str(x) for x in a_q],
                                "Y": [str(x) for x in Y_q], "Y_sq": [str(x) for x in Y_sq_q],
                                "S_orig_lo": float(l1), "S_sq_hi": float(h2), "gap_lo": float(l1 - h2),
                                "same_mean_exact": True,
                            }
                    # Finite R_{drop_m} increase
                    step_r = min(1e-3, 0.25 * drop)
                    Y_r = list(Y)
                    for i in range(drop_m + 1, m):
                        Y_r[i] = Y[i] * (1.0 - drop + step_r) / (1.0 - drop)
                    Sr = ck.float_score_aY(a_seed, Y_r, K_att, n_grid=64)
                    if Sr < S - 1e-6 and ((drop_m == 0 and not found_dR1) or (drop_m > 0 and not found_dRo)):
                        a_q = [rat(x, 10**5) for x in a_seed]
                        Y_q = [rat(x, 10**5) for x in Y]
                        K_q = rat(K_att, 10**5)
                        fac = Q(int(round((1.0 - drop + step_r) / (1.0 - drop) * 10**5)), 10**5)
                        Y_r_q = list(Y_q)
                        for i in range(drop_m + 1, m):
                            Y_r_q[i] = Y_q[i] * fac
                        s1 = ck.ExactSeller.from_aY(a_q, Y_q)
                        s2 = ck.ExactSeller.from_aY(a_q, Y_r_q)
                        l1, h1, _ = ck.ExactCanonicalEnv(s1, K_q).score_interval(tol=Q(1, 10**9), max_splits=300)
                        l2, h2, _ = ck.ExactCanonicalEnv(s2, K_q).score_interval(tol=Q(1, 10**9), max_splits=300)
                        if l1 >= 1 and l1 > h2:
                            tag = f"H3c_neg_dR1_k{k}_Sge1" if drop_m == 0 else f"H3c_neg_dR{drop_m+1}_k{k}_Sge1"
                            if drop_m == 0:
                                found_dR1 = True
                            else:
                                found_dRo = True
                            print(f"  {tag} EXACT BROKEN: S={float(l1):.8f} > S_incR={float(h2):.8f} gap>={float(l1-h2):.3e}")
                            ce_out[tag] = {
                                "k": k, "R_index_1based": drop_m + 1, "K": str(K_q),
                                "a": [str(x) for x in a_q], "Y": [str(x) for x in Y_q],
                                "Y_incR": [str(x) for x in Y_r_q],
                                "S_orig_lo": float(l1), "S_incR_hi": float(h2), "gap_lo": float(l1 - h2),
                            }
                    # H3b-down (lower Y_{j-1} alone) and H3b-up (raise Y_j alone)
                    sd = min(1e-3, 0.25 * (Y[j - 1] - Y[j]))
                    if not found_dn:
                        Yd = list(Y); Yd[j - 1] -= sd
                        if ck.float_score_aY(a_seed, Yd, K_att, n_grid=64) < S - 1e-6:
                            a_q = [rat(x, 10**5) for x in a_seed]; Y_q = [rat(x, 10**5) for x in Y]; K_q = rat(K_att, 10**5)
                            Yd_q = list(Y_q); Yd_q[j - 1] -= Q(int(round(sd * 10**5)), 10**5)
                            if Yd_q[j - 1] >= Yd_q[j]:
                                s1 = ck.ExactSeller.from_aY(a_q, Y_q); s2 = ck.ExactSeller.from_aY(a_q, Yd_q)
                                l1, h1, _ = ck.ExactCanonicalEnv(s1, K_q).score_interval(tol=Q(1, 10**9), max_splits=300)
                                l2, h2, _ = ck.ExactCanonicalEnv(s2, K_q).score_interval(tol=Q(1, 10**9), max_splits=300)
                                if l1 >= 1 and l1 > h2:
                                    found_dn = True
                                    print(f"  H3b_dn k={k} j={j} EXACT BROKEN: S={float(l1):.8f} > S_dn={float(h2):.8f}")
                                    ce_out[f"H3b_dn_k{k}_Sge1"] = {"k": k, "j": j, "K": str(K_q), "a": [str(x) for x in a_q], "Y": [str(x) for x in Y_q], "Y_dn": [str(x) for x in Yd_q], "S_orig_lo": float(l1), "S_dn_hi": float(h2), "gap_lo": float(l1 - h2)}
                    if not found_up:
                        Yu = list(Y); Yu[j] += sd
                        if ck.float_score_aY(a_seed, Yu, K_att, n_grid=64) < S - 1e-6:
                            a_q = [rat(x, 10**5) for x in a_seed]; Y_q = [rat(x, 10**5) for x in Y]; K_q = rat(K_att, 10**5)
                            Yu_q = list(Y_q); Yu_q[j] += Q(int(round(sd * 10**5)), 10**5)
                            if Yu_q[j - 1] >= Yu_q[j]:
                                s1 = ck.ExactSeller.from_aY(a_q, Y_q); s2 = ck.ExactSeller.from_aY(a_q, Yu_q)
                                l1, h1, _ = ck.ExactCanonicalEnv(s1, K_q).score_interval(tol=Q(1, 10**9), max_splits=300)
                                l2, h2, _ = ck.ExactCanonicalEnv(s2, K_q).score_interval(tol=Q(1, 10**9), max_splits=300)
                                if l1 >= 1 and l1 > h2:
                                    found_up = True
                                    print(f"  H3b_up k={k} j={j} EXACT BROKEN: S={float(l1):.8f} > S_up={float(h2):.8f}")
                                    ce_out[f"H3b_up_k{k}_Sge1"] = {"k": k, "j": j, "K": str(K_q), "a": [str(x) for x in a_q], "Y": [str(x) for x in Y_q], "Y_up": [str(x) for x in Yu_q], "S_orig_lo": float(l1), "S_up_hi": float(h2), "gap_lo": float(l1 - h2)}

    # Also test the EXACT six-cost/LOCAL.md mixed direction D_1 = R_1 d/dR_1 + (9/16)(1-s) d/ds on our H2d counterexamples!
    print("  [3b] Testing six-cost/LOCAL.md mixed direction D_1 (alpha_1=9/16) at k=4..6 H2d S>=1 points:")
    for key, rec in list(ce_out.items()):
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
        # D_1: R_1(t) = R_1 * exp(t), 1 - s(t) = (1 - s) * exp(-(9/16)*t)
        s1 = 1.0 - (1.0 - s0) * math.exp(-0.5625 * eps)
        R1 = [R0[0] * math.exp(eps)] + R0[1:]
        if R1[0] <= 1.0:
            Y1 = [1.0 - s1]
            for r in R1:
                Y1.append(Y1[-1] * r)
            S1 = ck.float_score_aY(a_f, Y1, K_f, n_grid=128)
            print(f"    {key}: D_1 S = {(S1 - S0)/eps:+.6e} (a={[round(x,3) for x in a_f]}, s={s0:.4f}, R={[round(x,3) for x in R0]})")

    # ------------------------------------------------------------------
    # 4. Aggressive H4 global attack (k=4, 5, 6, 7, 8)
    # ------------------------------------------------------------------
    print("\n=== [4] Intense H4 global attack (searching for ANY S(a, Y; K_D^(k)) > 1) ===")
    h4_report = {}
    for k in (4, 5, 6, 7, 8):
        m = k - 1
        Kd = K_D[k]
        a_seed = list(benches[k]["a_float"])
        s_seed = benches[k]["s_float"]
        best_S = -1.0
        best_info = None

        def neg_S_free(z):
            a = [1.0 / (1.0 + math.exp(-np.clip(z[i], -12, 12))) for i in range(m)]
            Y = [math.exp(np.clip(z[m + i], -5, 1.0)) for i in range(m)]
            v = ck.float_score_aY(a, Y, Kd, n_grid=40)
            return -v if v >= 0 else 10.0

        def neg_S_ord(z):
            a = [1.0 / (1.0 + math.exp(-np.clip(z[i], -12, 12))) for i in range(m)]
            s = 1.0 / (1.0 + math.exp(-np.clip(z[m], -12, 12)))
            Y = [1.0 - s]
            for ri in range(m - 1):
                r = 1.0 / (1.0 + math.exp(-np.clip(z[m + 1 + ri], -12, 12)))
                Y.append(Y[-1] * r)
            v = ck.float_score_aY(a, Y, Kd, n_grid=40)
            return -v if v >= 0 else 10.0

        # Differential evolution on k=4, 5 (full unrestricted space including bypasses!)
        if k in (4, 5):
            bounds_de = [(-6.0, 1.0)] * m + [(-3.0, 0.3)] * m
            res_de = differential_evolution(
                neg_S_free, bounds_de, seed=42 + k, maxiter=45, popsize=12, tol=1e-6, polish=False
            )
            S_de = -float(res_de.fun)
            if S_de > best_S:
                z = res_de.x
                a = [1.0 / (1.0 + math.exp(-np.clip(z[i], -12, 12))) for i in range(m)]
                Y = [math.exp(np.clip(z[m + i], -5, 1.0)) for i in range(m)]
                best_S = S_de
                best_info = (a, Y, "DE_unrestricted")

        # High-budget local starts around staircase & wild bypass / cluster / drop / skewed
        for tr in range(20 if k == 8 else 12):
            if tr == 0:
                # Exact staircase start in free space (verify it cannot escape upward!)
                a0 = np.array(a_seed)
                Y0 = np.array([1.0 - s_seed] * m)
                z0 = np.concatenate([np.log(a0 / (1 - a0)), np.log(Y0)])
                res = minimize(neg_S_free, z0, method="Nelder-Mead", options={"maxiter": 2500, "xatol": 1e-8})
                tag = "free_at_staircase"
            elif tr < 8:
                # Perturbed bypass around staircase
                a0 = np.clip(np.array(a_seed) * np.exp(rng.normal(0, 0.15 * tr / 2, size=m)), 0.002, 0.6)
                Y0 = np.array([1.0 - s_seed] * m) * np.exp(rng.normal(0, 0.06 * tr / 2, size=m))
                if ck.float_seller_from_aY(a0.tolist(), Y0.tolist()) is None:
                    continue
                z0 = np.concatenate([np.log(a0 / (1 - a0)), np.log(Y0)])
                res = minimize(neg_S_free, z0, method="Nelder-Mead", options={"maxiter": 1800, "xatol": 1e-7})
                tag = f"free_bypass_tr{tr}"
            else:
                # Ordered off-diagonal with BFGS polish
                a0 = np.clip(np.array(a_seed) * np.exp(rng.normal(0, 0.25, size=m)), 0.002, 0.5)
                s0 = float(np.clip(s_seed * np.exp(rng.normal(0, 0.3)), 0.01, 0.3))
                R0 = np.clip(1.0 - rng.exponential(0.05, size=m - 1), 0.4, 0.999)
                z0 = np.concatenate([np.log(a0 / (1 - a0)), [math.log(s0 / (1 - s0))], np.log(R0 / (1 - R0))])
                res = minimize(neg_S_ord, z0, method="Powell", options={"maxiter": 60, "ftol": 1e-9})
                z = res.x
                a = [1.0 / (1.0 + math.exp(-np.clip(z[i], -12, 12))) for i in range(m)]
                s = 1.0 / (1.0 + math.exp(-np.clip(z[m], -12, 12)))
                Y = [1.0 - s]
                for ri in range(m - 1):
                    r = 1.0 / (1.0 + math.exp(-np.clip(z[m + 1 + ri], -12, 12)))
                    Y.append(Y[-1] * r)
                S_c = -float(res.fun)
                if S_c > best_S:
                    best_S = S_c
                    best_info = (a, Y, f"ord_powell_tr{tr}")
                continue
            S_c = -float(res.fun)
            if S_c > best_S:
                z = res.x
                a = [1.0 / (1.0 + math.exp(-np.clip(z[i], -12, 12))) for i in range(m)]
                Y = [math.exp(np.clip(z[m + i], -5, 1.0)) for i in range(m)]
                best_S = S_c
                best_info = (a, Y, tag)

        a_b, Y_b, tag_b = best_info
        S_dense = ck.float_score_aY(a_b, Y_b, Kd, n_grid=200)
        h4_report[str(k)] = {
            "k": k, "K_D": Kd, "best_S_float": S_dense,
            "diff_from_1": S_dense - 1.0, "source": tag_b,
            "a": a_b, "Y": Y_b,
        }
        print(f"  k={k}: H4 best S(K_D) = {S_dense:.12f} (diff={S_dense - 1.0:+.3e}, from {tag_b})")
        if S_dense > 1.0 + 1e-8:
            print(f"    *** CHECKING POTENTIAL H4 COUNTEREXAMPLE AT k={k} IN EXACT FRACTION ***")
            a_q = [rat(x, 10**8) for x in a_b]
            Y_q = [rat(x, 10**8) for x in Y_b]
            K_q = rat(Kd, 10**8)
            s_ex = ck.ExactSeller.from_aY(a_q, Y_q)
            lo, hi, _ = ck.ExactCanonicalEnv(s_ex, K_q).score_interval(tol=Q(1, 10**10), max_splits=500)
            print(f"    Exact S = [{float(lo):.12f}, {float(hi):.12f}]")
            if lo > 1:
                ce_out[f"H4_REFUTED_k{k}"] = {"k": k, "K": str(K_q), "a": [str(x) for x in a_q], "Y": [str(x) for x in Y_q], "S_lo": float(lo), "S_hi": float(hi)}

    # ------------------------------------------------------------------
    # 5. Sharp H5a test (inactive first cost at K = K_D^(k-1) - eps)
    # ------------------------------------------------------------------
    print("\n=== [5] Sharp H5a test (n_K(theta_1(1)) = 0, K = K_D^(k-1) - 0.002 & - 0.02) ===")
    for k in (4, 5, 6, 7, 8):
        m = k - 1
        a_prev = list(benches[k - 1]["a_float"])
        s_prev = benches[k - 1]["s_float"]
        for d_below in (0.002, 0.02):
            K_t = K_D[k - 1] - d_below
            # Construct near-(k-1)-cost optimum by prepending tiny a_1 and pushing Y_1 up so K*s <= d!
            best_S_in = -1.0
            for a1 in (1e-4, 1e-3, 5e-3, 2e-2):
                a_c = [a1] + a_prev
                # Find s such that K_t * s == d(a_c, Y) with Y_1 = 1-s, Y_2..Y_m = 1-s_prev
                Y_c = [1.0 - s_prev] * m
                seller = ck.float_seller_from_aY(a_c, Y_c)
                if seller is None:
                    continue
                d_val = seller[10]
                s_act = d_val / K_t
                if s_act <= 0.0 or 1.0 - s_act <= 1.0 - s_prev or (1.0 - a1) * (1.0 - s_act) >= 1.0:
                    continue
                Y_c[0] = 1.0 - s_act
                seller2 = ck.float_seller_from_aY(a_c, Y_c)
                if seller2 is None:
                    continue
                # Recompute exact s_act iteratively (since raising Y_1 lowers d slightly!)
                for _ in range(5):
                    s_act = seller2[10] / K_t
                    Y_c[0] = 1.0 - s_act
                    seller2 = ck.float_seller_from_aY(a_c, Y_c)
                    if seller2 is None:
                        break
                if seller2 is None:
                    continue
                env = ck.FloatCanonicalEnv(seller2, K_t, n_grid=64)
                S, nv, _ = env.score()
                if nv[0] <= 1e-10 and S > best_S_in:
                    best_S_in = S
            print(f"  k={k} K=K_D^({k-1})-{d_below}: best inactive S = {best_S_in:.8f}")

    # Save round-2 verified outputs
    out_path = HERE / "counterexamples_round2.json"
    out_path.write_text(json.dumps({"counterexamples_exact": ce_out, "h4_report": h4_report}, indent=2) + "\n")
    print(f"\nRound-2 complete in {time.time() - t0:.2f}s. Saved {out_path} ({len(ce_out)} exact verified entries).")


if __name__ == "__main__":
    main()
