#!/usr/bin/env python3
"""Standalone pure-stdlib exact rational verifier for unified-k/breaker/counterexamples.json.

Uses ONLY Python standard library (fractions.Fraction, bisect, heapq, json, pathlib).
NO numpy, NO scipy, NO floating-point comparisons in assertions. Run without -O.
"""

from __future__ import annotations

import heapq
import json
import sys
from bisect import bisect_left
from fractions import Fraction as Q
from pathlib import Path
from typing import List, Optional, Tuple

if not __debug__:
    raise RuntimeError("Run with assertions enabled (never -O)")

sys.set_int_max_str_digits(50000)
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import canonical_k as ck  # noqa: E402


def exact_diag_ub_on_interval(
    a_q: List[Q], K_q: Q, yL: Q, yR: Q, n_pts: int = 16
) -> Optional[Q]:
    """Pure-Fraction rigorous upper bound on S(a, (Y_bar,...,Y_bar); K) for all Y_bar in [yL, yR]."""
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
    v_act_L = d_L / K_q
    if 0 < v_act_L < c_H[-1]:
        knots_set.add(v_act_L)
    base_sorted = sorted(knots_set)
    all_knots = list(base_sorted)
    for ak, bk in zip(base_sorted, base_sorted[1:]):
        sub = n_pts if (bk - ak) >= Q(1, 50) else max(2, n_pts // 3)
        for t in range(1, sub):
            all_knots.append(ak + (bk - ak) * t / sub)
    all_knots.sort()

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
    a_q: List[Q], K_q: Q, upper_target: Q, allow_above_1: bool = False, max_iters: int = 600
) -> Tuple[bool, Q, Q, int]:
    m = len(a_q)
    P = [Q(1)]
    for ai in a_q:
        P.append(P[-1] * (1 - ai))
    sum_a = sum(a_q)
    hi_end = Q(1) / P[1] if allow_above_1 else Q(1)

    y_eps = min(Q(1, 1000), upper_target / (2 * sum_a * K_q))
    if m >= 3:
        # Guard: on (0, y_eps], ensure n_K(c_{m-1}) <= K holds unconditionally via a_1*y_eps*K <= d(y_eps)
        d_eps = (Q(1) / P[-1] - 1) - sum_a * y_eps
        assert a_q[0] * y_eps * K_q <= d_eps, f"small-y_eps tail guard failed for m={m}: {a_q[0]*y_eps*K_q} > {d_eps}"
    max_done_ub = sum_a * K_q * y_eps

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
            assert best_lo <= final_ub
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


def main() -> None:
    data = json.loads((HERE / "counterexamples.json").read_text())
    n_ok = 0
    for key, rec in data.items():
        k = rec["k"]
        K_q = Q(rec["K"])
        a_q = [Q(x) for x in rec["a"]]
        Y_q = [Q(x) for x in rec["Y"]]
        assert len(a_q) == len(Y_q) == k - 1
        s1 = ck.ExactSeller.from_aY(a_q, Y_q)
        l1, h1, terms1 = ck.ExactCanonicalEnv(s1, K_q).score_interval(tol=Q(1, 10**8))

        if "S>=1" in rec.get("regime", ""):
            assert l1 >= 1, f"{key}: expected S_orig >= 1, got [{l1}, {h1}]"

        if "Y_proj" in rec:
            ap_q = [Q(x) for x in rec.get("a_proj", rec["a"])]
            Yp_q = [Q(x) for x in rec["Y_proj"]]
            s2 = ck.ExactSeller.from_aY(ap_q, Yp_q)
            hyp = rec["hypothesis"]
            if hyp == "H1a":
                assert s1.a == s2.a
                expected_Y = list(s1.Y)
                for i in range(len(expected_Y) - 2, -1, -1):
                    if expected_Y[i + 1] > expected_Y[i]:
                        expected_Y[i] = expected_Y[i + 1]
                assert list(s2.Y) == expected_Y
            elif hyp == "H1b":
                assert s1.a == s2.a
                assert all(s2.Y[i] >= s2.Y[i + 1] for i in range(len(s2.Y) - 1))
            elif hyp == "H5b":
                assert s1.c == s2.c
                tF = [Q(0)] * k
                bp = Q(0)
                for i in range(k - 1, -1, -1):
                    p = (1 - s1.c[i]) * s1.F[i]
                    if p > bp:
                        bp = p
                    tF[i] = bp / (1 - s1.c[i])
                assert list(s2.F) == tF
            elif hyp == "H2a":
                assert s1.a == s2.a and s1.is_ordered_Y() and all(y == s1.Y[0] for y in s2.Y)
            elif hyp == "H2b":
                assert s1.a == s2.a and s1.is_ordered_Y() and all(y == s1.Y[-1] for y in s2.Y)
            elif hyp == "H2c":
                assert s1.a == s2.a and s1.is_ordered_Y() and s1.M == s2.M
                assert all(y == s2.Y[0] for y in s2.Y)
            elif hyp == "H3a":
                assert s1.a == s2.a and s1.is_ordered_Y() and s2.is_ordered_Y() and s1.M == s2.M
                j = rec["j"]  # 0-based pair (j-1, j) with Y[j-1] > Y[j]
                assert s2.Y[j - 1] < s1.Y[j - 1] and s2.Y[j] > s1.Y[j]
            elif hyp == "H3b_dn":
                assert s1.a == s2.a and s1.is_ordered_Y() and s2.is_ordered_Y()
                j = rec["j"]  # 0-based pair (j-1, j) with Y[j-1] lowered alone
                assert s2.Y[j - 1] < s1.Y[j - 1]
                assert all(s2.Y[i] == s1.Y[i] for i in range(k - 1) if i != j - 1)
            elif "H3b_up" in hyp:
                assert s1.a == s2.a and s1.is_ordered_Y() and s2.is_ordered_Y()
                j = rec["j"]  # 1-based cost index j raised alone (0-based Y[j-1])
                assert s2.Y[j - 1] > s1.Y[j - 1]
                assert all(s2.Y[i] == s1.Y[i] for i in range(k - 1) if i != j - 1)

            l2, h2, _ = ck.ExactCanonicalEnv(s2, K_q).score_interval(tol=Q(1, 10**8))
            assert l1 > h2, f"{key}: failed S_orig > S_proj ({l1} vs {h2})"
            print(f"PASS {key:32s} | k={k} K={str(K_q):8s} | S_orig>={float(l1):.6f} > {float(h2):.6f}>=S_proj | zw={l1==h1 and l2==h2}")
        else:
            # H2d exhaustive exact Fraction branch-and-bound proof!
            assert s1.is_ordered_Y() and not s1.has_bypass_at_1()
            if rec.get("proved_ALL_diag_0_1overP1_lt_1"):
                assert l1 > 1 and terms1[0][1] > 0
                ok_all, ub_all, blo_all, sp_all = exact_sup_diag_ub(a_q, K_q, Q(1), allow_above_1=True, max_iters=600)
                assert ok_all and ub_all < 1 and blo_all <= ub_all
                print(f"PASS {key:32s} | k={k} K={str(K_q):8s} | S_orig>={float(l1):.6f} > 1 > {float(ub_all):.6f} >= ALL diag(0,1/P1) (sp={sp_all})")
            elif rec.get("proved_ALL_diag_0_1_lt_Sorig"):
                ok_01, ub_01, blo_01, sp_01 = exact_sup_diag_ub(a_q, K_q, l1, allow_above_1=False, max_iters=600)
                assert ok_01 and ub_01 < l1 and blo_01 <= ub_01
                print(f"PASS {key:32s} | k={k} K={str(K_q):8s} | S_orig>={float(l1):.6f} > {float(ub_01):.6f} >= ALL diag(0,1) (sp={sp_01})")
            else:
                raise AssertionError(f"Unrecognized record format: {key}")
        n_ok += 1
    print(f"\nALL {n_ok}/{len(data)} COUNTEREXAMPLES INDEPENDENTLY VERIFIED IN PURE EXACT FRACTIONS!")


if __name__ == "__main__":
    main()
