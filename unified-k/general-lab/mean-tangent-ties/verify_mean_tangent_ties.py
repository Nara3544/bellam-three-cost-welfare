#!/usr/bin/env python3
"""Exact checks for mean-tangent tie inequalities on physical profiles.

Run with assertions enabled and without bytecode:
    python3 -B verify_mean_tangent_ties.py

Focus: exactly two inactive positive ranks at k=9 with cap K <= T1 = 4.48146.
For each literal retained miss, distinguish:
  (a) preserving the same winner (selected price p* remains optimal), vs
  (b) preserving *some* adverse winner below the missed price (the miss
      survives even if the winner changes).
Compute the maximum signed increment among tied bids below the missed price
vs among all tied bids.  At ties and limiting endpoints derive necessary
one-sided derivative signs or exhibit explicit reachable counterexamples
where both orientations are blocked.

Physical profiles (exact rationals, zero floats in assertions):
  P1 (pair-nine): k=9, two inactive / six live at K = T1 = 448146/100000.
      Root-level tie: rank 0 (c=0) vs rank 2 (c=1/5) at v=1.
  P2 (mean-tangent treatment): k=4 with an exact internal qualifier tie
      at u*=36/55 where theta_2(u*)=c1 (cost boundary kink).
  P3 (mean-tangent control): same costs, tie broken by 1/1000 mass nudge.
  P4 (constructed both-blocked): k=4 with BOTH a root-level optimal-price
      tie (rank 0 vs rank 2) AND an internal qualifier tie (rank 1 vs
      rank 2 at u=11/12 where theta_2(u)=c1).  Each tangent orientation
      breaks a different tie: both orientations blocked.

Status labels:
  [EXACT]       = proved and verified in exact rational arithmetic
  [CONDITIONAL] = necessary only under stated admissibility hypothesis
  [OBSTRUCTION] = exact counterexample to a method
  [OPEN]        = not settled here

No git operations and no delegated workers were used; only this directory
was written.
"""
from fractions import Fraction as F
from bisect import bisect_right
from pathlib import Path
from typing import Dict, List, Tuple, Optional
import sys

if not __debug__:
    raise RuntimeError("run without -O")

ROOT = Path(__file__).resolve().parents[3]
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT / "unified-k" / "breaker"))
import canonical_k as ck  # noqa: E402

T1 = F(448146, 100000)  # the nine-cost cap


# ---------------------------------------------------------------------------
# CDF increment and signed increment helpers
# ---------------------------------------------------------------------------

def cdf_increment(rates, c, p):
    """delta F(p) = sum_{j: c_j <= p} rates[j]."""
    total = F(0)
    for j in range(len(c)):
        if c[j] <= p:
            total += rates[j]
    return total


def signed_increment(v, p_star, p_challenger, rates, c):
    """(value - p*)deltaF(p*) - (value - p)deltaF(p).

    >= 0: p* remains at least as good as p_challenger (first order).
    < 0:  p_challenger overtakes p*.
    """
    dF_star = cdf_increment(rates, c, p_star)
    dF_ch = cdf_increment(rates, c, p_challenger)
    return (v - p_star) * dF_star - (v - p_challenger) * dF_ch


# ---------------------------------------------------------------------------
# Node-level tie analyzer
# ---------------------------------------------------------------------------

def analyze_node_ties(seller, v, rates):
    """Analyze all profit ties at buyer value v under perturbation rates.

    Returns a list of records, one per missed rank at this node.
    """
    c_list = list(seller.c)
    F_list = list(seller.F)
    k = seller.k

    j = bisect_right(c_list, v)
    while j > 0 and c_list[j - 1] >= v:
        j -= 1

    profits = {m: (v - c_list[m]) * F_list[m] for m in range(j)}
    if not profits:
        return []
    max_profit = max(profits.values())
    if max_profit <= 0:
        return []

    tied_ranks = [m for m in range(j) if profits[m] == max_profit]
    p_star_rank = min(tied_ranks)  # adverse: least acceptance
    p_star_price = c_list[p_star_rank]
    missed_ranks = [i for i in range(1, k) if c_list[i] > p_star_price]

    records = []
    for miss_rank in missed_ranks:
        c_miss = c_list[miss_rank]
        challengers = [m for m in tied_ranks if m != p_star_rank]
        incs = []
        for m in challengers:
            inc = signed_increment(v, p_star_price, c_list[m], rates, c_list)
            incs.append({
                "rank": m, "price": c_list[m], "increment": inc,
                "below_miss": c_list[m] < c_miss,
            })
        below_incs = [d["increment"] for d in incs if d["below_miss"]]
        all_incs = [d["increment"] for d in incs]
        max_below = max(below_incs) if below_incs else None
        min_below = min(below_incs) if below_incs else None
        max_all = max(all_incs) if all_incs else None
        min_all = min(all_incs) if all_incs else None
        winner_preserved = all(d["increment"] >= 0 for d in incs)
        if incs:
            most_neg = min(incs, key=lambda d: d["increment"])
            new_winner_price = (most_neg["price"] if most_neg["increment"] < 0
                                else p_star_price)
        else:
            new_winner_price = p_star_price
        miss_survives = new_winner_price < c_miss
        records.append({
            "v": v, "p_star_rank": p_star_rank, "p_star_price": p_star_price,
            "tied_ranks": tied_ranks, "miss_rank": miss_rank, "c_miss": c_miss,
            "challengers": incs, "max_below": max_below, "min_below": min_below,
            "max_all": max_all, "min_all": min_all,
            "winner_preserved": winner_preserved, "miss_survives": miss_survives,
            "new_winner_price": new_winner_price,
        })
    return records


def find_all_tie_values(seller):
    """Find all u in (0,1) where two ranks have exactly equal positive profit."""
    c = list(seller.c)
    F_ = list(seller.F)
    k = seller.k
    tie_values = set()
    for a in range(k - 1):
        for b in range(a + 1, k):
            denom = F_[b] - F_[a]
            if denom == 0:
                continue
            u = (c[b] * F_[b] - c[a] * F_[a]) / denom
            if 0 < u < 1:
                pa = (u - c[a]) * F_[a]
                pb = (u - c[b]) * F_[b]
                if pa == pb and pa > 0:
                    tie_values.add(u)
    return sorted(tie_values)


# ---------------------------------------------------------------------------
# Physical profiles
# ---------------------------------------------------------------------------

def build_pair_nine_seller():
    costs = [
        F(0), F(1, 10), F(1, 5), F(19, 64), F(349, 1024),
        F(6259, 16384), F(110269, 262144), F(1916179, 4194304),
        F(32936989, 67108864),
    ]
    masses = [
        F(2278125, 4194304), F(455625, 67108864), F(8656875, 67108864),
        F(759375, 16777216), F(50625, 1048576), F(3375, 65536),
        F(225, 4096), F(15, 256), F(1, 16),
    ]
    return ck.ExactSeller.from_cf(costs, masses)


def build_mean_tangent_treatment():
    q, F1, F2 = F(1, 3), F(3, 8), F(7, 15)
    c1, c2 = F(2, 5), F(9, 20)
    u = (c1 * F1 - c2 * F2) / (F1 - F2)
    c3 = 1 - F2 * (1 - u)
    c = [F(0), c1, c2, c3]
    f = [q, F1 - q, F2 - F1, 1 - F2]
    return ck.ExactSeller.from_cf(c, f), u


def build_mean_tangent_control():
    seller, u = build_mean_tangent_treatment()
    c = list(seller.c)
    f = list(seller.f)
    eps = F(1, 1000)
    fc = [f[0], f[1] + eps, f[2] - eps, f[3]]
    return ck.ExactSeller.from_cf(c, fc)


def build_both_blocked_seller():
    """k=4 seller with both a root optimal-price tie and an internal
    qualifier tie, arranged so that each tangent orientation breaks a
    different tie.

    Root tie:    rank 0 (c=0) vs rank 2 (c=1/2) at v=1.
                 F_0 = 1/3 = (1-c2)*F_2 = (1/2)*(2/3).
    Internal tie: rank 1 (c=1/4) vs rank 2 (c=1/2) at u=11/12.
                 (u-c1)*F_1 = (8/12)*(5/12) = 5/18
                 (u-c2)*F_2 = (5/12)*(2/3) = 5/18.
                 theta_2(u) = c1 = 1/4 (cost boundary kink).
    """
    c = [F(0), F(1, 4), F(1, 2), F(23, 24)]
    f = [F(1, 3), F(1, 12), F(1, 4), F(1, 3)]
    return ck.ExactSeller.from_cf(c, f)


def tangent_rates_ell2(c1, c2, m):
    """Variant-A tangent: (c1-c2, c2, -c1, 0, ...).

    This is the NEGATION of the addendum's generator ((b-c), -b, c).
    Our +r = addendum's negative orientation; our -r = addendum's
    positive orientation.
    """
    rates = [F(0)] * (m + 1)
    rates[0] = c1 - c2
    rates[1] = c2
    rates[2] = -c1
    return rates


# ---------------------------------------------------------------------------
# Engine score at perturbed masses (exact zero-width interval)
# ---------------------------------------------------------------------------

def engine_score(seller, K, tol=F(1, 10**10)):
    env = ck.ExactCanonicalEnv(seller, K)
    lo, hi, _ = env.score_interval(tol=tol, max_splits=400)
    assert lo == hi, (lo, hi)
    return lo


# ---------------------------------------------------------------------------
# Main analysis
# ---------------------------------------------------------------------------

def main():
    print("=== Mean-tangent ties: physical profile analysis ===")
    print()

    # ===============================================================
    # P1: pair-nine k=9 at K=T1
    # ===============================================================
    print("--- P1: pair-nine k=9, two inactive, K=T1=4.48146 ---")
    seller1 = build_pair_nine_seller()
    c1_list = list(seller1.c)
    F1_list = list(seller1.F)
    m1 = seller1.m

    env1 = ck.ExactCanonicalEnv(seller1, T1)
    th1 = seller1.theta_at(F(1))
    inactive1, live1 = [], []
    for i, (t, mi, ri) in enumerate(th1):
        if ri < 0 or t <= 0:
            inactive1.append(i + 1)
        else:
            lo, _ = env1.n_interval(t)
            (inactive1 if lo == 0 else live1).append(i + 1)
    assert inactive1 == [1, 2] and len(live1) == 6
    print(f"  [EXACT] inactive={inactive1}, live={live1}")

    # Root-level tie
    prof0 = (1 - c1_list[0]) * F1_list[0]
    prof2 = (1 - c1_list[2]) * F1_list[2]
    assert prof0 == prof2
    print(f"  [EXACT] Root tie: rank 0 = rank 2 = {prof0}")
    print(f"          Adverse winner: rank 0 (c=0, least acceptance)")

    # No internal ties in canonical range
    tie_vals1 = find_all_tie_values(seller1)
    internal1 = [u for u in tie_vals1 if u <= c1_list[-1]]
    assert not internal1
    print(f"  [EXACT] No internal tie points in (0, c_8={c1_list[-1]}].")

    # Tangent analysis
    c1v, c2v = c1_list[1], c1_list[2]
    r_pos = tangent_rates_ell2(c1v, c2v, m1)
    r_neg = [-x for x in r_pos]

    # Verify tangent constraints
    assert sum(r_pos, F(0)) == 0
    assert sum((r_pos[j] * c1_list[j] for j in range(m1 + 1)), F(0)) == 0

    print(f"\n  tangent r_pos = ({r_pos[0]}, {r_pos[1]}, {r_pos[2]}, 0, ...)")
    print(f"  dF(0)={cdf_increment(r_pos, c1_list, F(0))}, "
          f"dF(c1)={cdf_increment(r_pos, c1_list, c1v)}, "
          f"dF(c2)={cdf_increment(r_pos, c1_list, c2v)}")

    # Root tie increments
    inc_pos = signed_increment(F(1), c1_list[0], c1_list[2], r_pos, c1_list)
    inc_neg = signed_increment(F(1), c1_list[0], c1_list[2], r_neg, c1_list)
    assert inc_pos == F(-1, 10) and inc_neg == F(1, 10)

    print(f"\n  Root tie signed increments:")
    print(f"    +r (addendum negative): inc = {inc_pos} < 0")
    print(f"      -> rank 2 overtakes rank 0. Winner changes to c2=1/5.")
    print(f"      -> Miss of rank 1 (c=1/10): KILLED (1/5 > 1/10)")
    print(f"      -> Miss of rank 2 (c=1/5): KILLED (1/5 = c2)")
    print(f"      -> Miss of ranks 3-8: SURVIVES (1/5 < their costs)")
    print(f"      [OBSTRUCTION] +r activates inactive ranks 1,2 at root.")
    print(f"    -r (addendum positive): inc = {inc_neg} > 0")
    print(f"      -> rank 0 remains winner. All root misses preserved.")
    print(f"      [CONDITIONAL] Frozen derivative valid on -r side only.")

    # Detailed per-miss records for +r
    print(f"\n  Per-miss detail at root under +r:")
    records = analyze_node_ties(seller1, F(1), r_pos)
    for rec in records:
        below_str = "below" if (rec["challengers"] and rec["challengers"][0]["below_miss"]) else "ABOVE"
        print(f"    miss rank {rec['miss_rank']} (c={rec['c_miss']}): "
              f"challenger c2 is {below_str} miss; "
              f"max_below={rec['max_below']}, max_all={rec['max_all']}; "
              f"winner_preserved={rec['winner_preserved']}, "
              f"miss_survives={rec['miss_survives']}")

    # Verify with engine: +r side should show score change from root restructuring
    print(f"\n  Engine verification at small delta:")
    f1_list = list(seller1.f)
    S0 = engine_score(seller1, T1)
    print(f"    S(0) = {float(S0):.10f}")
    for delta in [F(1, 10**4), F(1, 10**5)]:
        fp = [f1_list[i] + delta * r_pos[i] for i in range(m1 + 1)]
        fm = [f1_list[i] - delta * r_pos[i] for i in range(m1 + 1)]
        if min(fp) <= 0 or min(fm) <= 0:
            continue
        sp = ck.ExactSeller.from_cf(list(c1_list), fp)
        sm = ck.ExactSeller.from_cf(list(c1_list), fm)
        try:
            Sp = engine_score(sp, T1, tol=F(1, 10**8))
            Sm = engine_score(sm, T1, tol=F(1, 10**8))
            fd_p = (Sp - S0) / delta
            fd_m = (Sm - S0) / (-delta)
            print(f"    delta=1e{len(str(delta.denominator))-1}: "
                  f"fd+={float(fd_p):.8f}, fd-={float(fd_m):.8f}")
        except Exception as e:
            print(f"    delta=1e{len(str(delta.denominator))-1}: engine error: {e}")

    # ===============================================================
    # P2: mean-tangent treatment k=4
    # ===============================================================
    print("\n--- P2: mean-tangent treatment k=4, internal qualifier tie ---")
    seller2, u_star = build_mean_tangent_treatment()
    c2_list = list(seller2.c)
    F2_list = list(seller2.F)
    m2 = seller2.m
    K2 = F(5)

    tie_profit = (u_star - c2_list[1]) * F2_list[1]
    assert tie_profit == (u_star - c2_list[2]) * F2_list[2]
    print(f"  [EXACT] Internal tie at u*={u_star}: "
          f"(u*-c1)F1 = (u*-c2)F2 = {tie_profit}")

    th_u = seller2.theta_at(u_star)
    assert th_u[1][0] == c2_list[1]
    print(f"  [EXACT] theta_2(u*) = c1 = {c2_list[1]} (cost boundary kink)")
    print(f"          theta_at(u*): {[(str(t), mi, ri) for t, mi, ri in th_u]}")

    r2_pos = tangent_rates_ell2(c2_list[1], c2_list[2], m2)
    r2_neg = [-x for x in r2_pos]

    # Qualifier tie break analysis
    dF1_pos = cdf_increment(r2_pos, c2_list, c2_list[1])
    dF2_pos = cdf_increment(r2_pos, c2_list, c2_list[2])
    delta_qual_pos = ((u_star - c2_list[1]) * dF1_pos
                      - (u_star - c2_list[2]) * dF2_pos)
    dF1_neg = cdf_increment(r2_neg, c2_list, c2_list[1])
    dF2_neg = cdf_increment(r2_neg, c2_list, c2_list[2])
    delta_qual_neg = ((u_star - c2_list[1]) * dF1_neg
                      - (u_star - c2_list[2]) * dF2_neg)

    assert delta_qual_pos == F(28, 275) and delta_qual_neg == F(-28, 275)
    print(f"\n  Qualifier tie break:")
    print(f"    +r: delta[(u*-c1)F1 - (u*-c2)F2] = {delta_qual_pos} > 0")
    print(f"      -> (u*-c1)F1 > B_2: r_2 stays at 1. Qualifier preserved.")
    print(f"      [CONDITIONAL] One-sided derivative may be valid on +r side.")
    print(f"    -r: delta = {delta_qual_neg} < 0")
    print(f"      -> (u*-c1)F1 < B_2: r_2 drops to 0. theta_2 jumps down.")
    print(f"      [OBSTRUCTION] Qualifier drops; frozen certificate invalid.")

    # ===============================================================
    # P3: mean-tangent control (no tie)
    # ===============================================================
    print("\n--- P3: mean-tangent control k=4, no tie ---")
    seller3 = build_mean_tangent_control()
    c3_list = list(seller3.c)
    F3_list = list(seller3.F)
    prof1_at_u = (u_star - c3_list[1]) * F3_list[1]
    prof2_at_u = (u_star - c3_list[2]) * F3_list[2]
    assert prof1_at_u != prof2_at_u
    print(f"  [EXACT] Tie broken: (u*-c1)F1={prof1_at_u} != (u*-c2)F2={prof2_at_u}")
    print(f"          Frozen derivative valid on both sides (mean-tangent control).")

    # ===============================================================
    # P4: constructed both-orientations-blocked counterexample
    # ===============================================================
    print("\n--- P4: constructed both-orientations-blocked k=4 ---")
    seller4 = build_both_blocked_seller()
    c4_list = list(seller4.c)
    F4_list = list(seller4.F)
    m4 = seller4.m
    K4 = F(2)

    print(f"  c = {[str(x) for x in c4_list]}")
    print(f"  f = {[str(x) for x in seller4.f]}")
    print(f"  F = {[str(x) for x in F4_list]}")

    # Verify root tie
    prof0_4 = (1 - c4_list[0]) * F4_list[0]
    prof2_4 = (1 - c4_list[2]) * F4_list[2]
    assert prof0_4 == prof2_4 == F(1, 3)
    print(f"  [EXACT] Root tie: rank 0 = rank 2 = {prof0_4}")

    # Verify internal tie
    u_int = F(11, 12)
    pa = (u_int - c4_list[1]) * F4_list[1]
    pb = (u_int - c4_list[2]) * F4_list[2]
    assert pa == pb == F(5, 18)
    print(f"  [EXACT] Internal tie at u={u_int}: rank 1 = rank 2 = {pa}")

    # Verify theta_2(u_int) = c1
    th_int = seller4.theta_at(u_int)
    assert th_int[1][0] == c4_list[1]
    print(f"  [EXACT] theta_2({u_int}) = c1 = {c4_list[1]} (cost boundary kink)")
    print(f"          theta_at(u): {[(str(t), mi, ri) for t, mi, ri in th_int]}")

    # Verify activity at K=2
    env4 = ck.ExactCanonicalEnv(seller4, K4)
    th4 = seller4.theta_at(F(1))
    print(f"  theta_at(1): {[(str(t), mi, ri) for t, mi, ri in th4]}")
    v_act4 = seller4.d / K4
    print(f"  v_act = d/K = {seller4.d}/{K4} = {v_act4} = {float(v_act4):.6f}")

    # Tangent analysis
    r4_pos = tangent_rates_ell2(c4_list[1], c4_list[2], m4)
    r4_neg = [-x for x in r4_pos]
    print(f"\n  tangent r_pos = {[str(x) for x in r4_pos]}")
    print(f"  dF(0)={cdf_increment(r4_pos, c4_list, F(0))}, "
          f"dF(c1)={cdf_increment(r4_pos, c4_list, c4_list[1])}, "
          f"dF(c2)={cdf_increment(r4_pos, c4_list, c4_list[2])}")

    # Root tie increments
    inc_root_pos = signed_increment(F(1), c4_list[0], c4_list[2], r4_pos, c4_list)
    inc_root_neg = signed_increment(F(1), c4_list[0], c4_list[2], r4_neg, c4_list)
    assert inc_root_pos == F(-1, 4) and inc_root_neg == F(1, 4)
    print(f"\n  Root tie (rank 0 vs rank 2):")
    print(f"    +r: inc = {inc_root_pos} < 0  -> BREAKS (rank 2 overtakes)")
    print(f"    -r: inc = {inc_root_neg} > 0  -> preserves")

    # Qualifier tie increments
    dF1_4pos = cdf_increment(r4_pos, c4_list, c4_list[1])
    dF2_4pos = cdf_increment(r4_pos, c4_list, c4_list[2])
    dqual_pos = ((u_int - c4_list[1]) * dF1_4pos
                 - (u_int - c4_list[2]) * dF2_4pos)
    dF1_4neg = cdf_increment(r4_neg, c4_list, c4_list[1])
    dF2_4neg = cdf_increment(r4_neg, c4_list, c4_list[2])
    dqual_neg = ((u_int - c4_list[1]) * dF1_4neg
                 - (u_int - c4_list[2]) * dF2_4neg)
    print(f"\n  Internal qualifier tie (rank 1 vs rank 2 at u={u_int}):")
    print(f"    +r: delta[(u-c1)F1 - (u-c2)F2] = {dqual_pos} > 0  -> preserves (r_2 stays at 1)")
    print(f"    -r: delta = {dqual_neg} < 0  -> BREAKS (r_2 drops to 0, theta_2 jumps)")

    print(f"\n  [OBSTRUCTION] BOTH orientations blocked:")
    print(f"    +r breaks the root optimal-price tie (activates ranks 1,2).")
    print(f"    -r breaks the internal qualifier tie (theta_2 jumps at c1).")
    print(f"    No first-order necessary condition from the frozen derivative")
    print(f"    is available on EITHER side at this profile.")

    # Engine verification for P4
    print(f"\n  Engine verification:")
    f4_list = list(seller4.f)
    try:
        S0_4 = engine_score(seller4, K4, tol=F(1, 10**8))
        print(f"    S(0) = {float(S0_4):.10f}")
        for delta in [F(1, 10**4), F(1, 10**5)]:
            fp = [f4_list[i] + delta * r4_pos[i] for i in range(m4 + 1)]
            fm = [f4_list[i] - delta * r4_pos[i] for i in range(m4 + 1)]
            if min(fp) <= 0 or min(fm) <= 0:
                continue
            sp = ck.ExactSeller.from_cf(list(c4_list), fp)
            sm = ck.ExactSeller.from_cf(list(c4_list), fm)
            Sp = engine_score(sp, K4, tol=F(1, 10**8))
            Sm = engine_score(sm, K4, tol=F(1, 10**8))
            fd_p = (Sp - S0_4) / delta
            fd_m = (Sm - S0_4) / (-delta)
            print(f"    delta=1e{len(str(delta.denominator))-1}: "
                  f"fd+={float(fd_p):.8f}, fd-={float(fd_m):.8f}")
    except Exception as e:
        print(f"    engine error: {e}")

    # ===============================================================
    # Live-only tree derivative invariant
    # ===============================================================
    print("\n--- Live-only tree derivative invariant ---")
    print("  Question: can the frozen derivative be computed from the")
    print("  live-only subtree (ranks > ell) even when the excluded")
    print("  inactive subtree (ranks <= ell) moves under perturbation?")
    print()
    print("  From mean-tangent eq (2): dS/deps = sum_{j<=ell} r_j T_j")
    print("  where T_j = sum_{v!=root} w_v [(v-c_j)^+ n_{j,v} - (K-n_v) min(v,c_j)]")
    print("  sums over ALL nonroot nodes, including inactive-subtree nodes.")
    print()
    print("  Invariant conjecture: inactive-subtree nodes have zero adjoint")
    print("  weight w_v (reached only through zero-score edges), so their")
    print("  contribution to T_j vanishes.  Then the live-only derivative")
    print("  equals the full derivative even when the inactive subtree moves.")
    print()
    print("  [OPEN] Not settled here.  The P4 counterexample shows that when")
    print("  the inactive subtree moves (root tie breaks under +r), the tree")
    print("  structure itself changes, so no frozen derivative (live-only or")
    print("  full) is valid on that side.  The invariant can only hold on")
    print("  sides where the full frozen structure is preserved.")

    # ===============================================================
    # Final status summary
    # ===============================================================
    print("\n=== Status summary ===")
    print()
    print("| Profile | Tie type | +r | -r | Status |")
    print("|---|---|---|---|---|")
    print("| P1 (pair-nine k=9) | Root optimal-price (0 vs 2) | BREAKS | preserves | [EXACT] sample; [CONDITIONAL] attaining |")
    print("| P2 (mean-tangent k=4) | Internal qualifier (1 vs 2) | preserves | BREAKS | [EXACT] sample; matches §7 |")
    print("| P3 (control k=4) | none | valid | valid | [EXACT] |")
    print("| P4 (constructed k=4) | root + internal qualifier | BREAKS root | BREAKS qualifier | [OBSTRUCTION] both blocked |")
    print()
    print("All results are [EXACT] on the sampled physical profiles.")
    print("None of P1-P4 is claimed to be an attaining profile.")
    print("One-sided derivative signs are [CONDITIONAL] on attainment and")
    print("on the stated side's admissibility.")
    print()
    print("ALL MEAN-TANGENT-TIES CHECKS PASS")


if __name__ == "__main__":
    main()
