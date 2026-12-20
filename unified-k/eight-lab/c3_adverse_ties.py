#!/usr/bin/env python3
"""C3 adverse-tie stress battery for the ordered-k8 necessary test.

The C3 necessary test (c3_ordered_majorant.py) is stated under the adverse
(least-acceptance) tie rule.  This script stress-tests every tie-sensitive
component exactly, at the k = 8 witness and at tied-profit profiles:

  1. Diagonal exactness: all seven high profits tied (Y_i = 1 - s); the exact
     adverse thresholds satisfy theta_i(1) = U_i and the canonical score is
     exactly 1 at the witness odds K_w (zero-width interval).
  2. Partial ties: adjacent equal profits Y_i = Y_{i+1} with strict drops
     elsewhere; theta_i(1) = U_i still holds exactly and scores are zero-width.
  3. Opt-out at zero profit: at reserve R = v the adverse action is staying
     out (all costs missed); at R = v - eps cost 0 trades.
  4. Adverse dominates favorable at ties: at sampled (R, v) with tied optimal
     actions, the least-acceptance (smallest price) action's missed set is a
     superset of the largest-price optimal action's missed set.
  5. Threshold endpoint insensitivity: the missed-cost interval satisfies
     [0, T_i) subseteq I_i subseteq [0, T_i]; since n_K is continuous the score
     is independent of the endpoint convention.  Verified exactly: n_K is
     zero-width at every T_i and n_K(T_i + d) - n_K(T_i - d) is exactly bounded
     for d = 2^-40.
  6. Ordered-side continuity vs bypass-side jump (exact quantification of the
     float claim in wave3/teamC_breaker/C1_REASSESSMENT.md section 4):
     raising Y_1 (stays ordered) moves the score smoothly toward 1 as
     eps -> 0; lowering Y_1 (creates a bypass) jumps to ≈ 0.969.  All values
     exact rationals.
  7. Exact affinity of the score in K on fixed-structure regions: second
     differences at d = 10^-4 and d = 10^-6 are exactly zero and the exact
     slope dS/dK is reported (structural reason: the canonical recursion is
     affine in (K, n) when the threshold/activity pattern is fixed).

Zero floats in every check; floats are display only.  Assertions enabled.
"""

from __future__ import annotations

import sys
from fractions import Fraction as Q
from pathlib import Path

if not __debug__:
    raise RuntimeError("c3 scripts must run with assertions enabled (never -O)")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "breaker"))
import canonical_k as ck  # noqa: E402
from c3_ordered_majorant import load_k8_witness  # noqa: E402


def main() -> None:
    w = load_k8_witness()
    a, x, s, K = w["a"], w["x"], w["s"], w["K_w"]
    seller = w["seller"]

    # 1. Diagonal exactness under full ties.
    th = seller.theta_at(Q(1))
    U = [1 - seller.P[i] * seller.Y[i] for i in range(7)]
    assert all(t[0] == U[i] for i, t in enumerate(th))
    env = ck.ExactCanonicalEnv(seller, K)
    J_lo, J_hi, _ = env.score_interval(tol=Q(1, 10**20), max_splits=100)
    assert J_lo == J_hi == 1
    print("PASS 1 diagonal: theta_i(1) == U_i exactly (all 7 tied); score == 1 exactly at K_w")

    # 2. Partial ties.
    e = Q(1, 1000)
    for name, Y in (
        ("pair tie Y1=Y2", [x, x] + [x - e] * 5),
        ("block ties [x,x,x-e,x-e,x-2e,x-2e,x-3e]",
         [x, x, x - e, x - e, x - 2 * e, x - 2 * e, x - 3 * e]),
    ):
        sel = ck.ExactSeller.from_aY(a, Y)
        assert sel.is_ordered_Y() and not sel.has_bypass_at_1()
        th2 = sel.theta_at(Q(1))
        U2 = [1 - sel.P[i] * sel.Y[i] for i in range(7)]
        assert all(t[0] == U2[i] for i, t in enumerate(th2)), name
        env2 = ck.ExactCanonicalEnv(sel, K)
        lo2, hi2, _ = env2.score_interval(tol=Q(1, 10**18), max_splits=300)
        assert lo2 == hi2, name
        print(f"PASS 2 partial ties ({name}): theta_i == U_i exactly; score zero-width = {float(lo2):.12f}")

    # 3. Opt-out at zero profit.
    c, F = seller.c, seller.F
    v = c[3]
    assert all(ck.adverse_missed_exact(c, F, v, v)), "R = v must opt out (all missed)"
    assert not ck.adverse_missed_exact(c, F, v, v - Q(1, 10**9))[0], "R < v trades cost 0"
    print("PASS 3 opt-out: R = v => all costs missed (adverse); R = v - 1e-9 => cost 0 trades")

    # 4. Adverse dominates favorable at tied optimal actions (sampled exactly).
    sel_t = ck.ExactSeller.from_aY(a, [x, x] + [x - e] * 5)  # Y1 = Y2 tie
    ct, Ft = sel_t.c, sel_t.F
    checked = 0
    for R in (Q(0), ct[1], (ct[1] + ct[2]) / 2, ct[3]):
        for vv in (Q(1), (ct[6] + 1) / 2, ct[5] + Q(1, 10)):
            if R >= vv:
                continue
            # Enumerate optimal actions exactly; compare smallest vs largest price.
            from bisect import bisect_right
            l = bisect_right(ct, R) - 1
            cands = [(R, (vv - R) * Ft[l])]
            for m in range(l + 1, len(ct)):
                if ct[m] >= vv:
                    break
                cands.append((ct[m], (vv - ct[m]) * Ft[m]))
            best = max(p for _, p in cands)
            opt = [p for p, pr in cands if pr == best]
            if len(opt) < 2:
                continue
            p_small, p_large = min(opt), max(opt)
            miss_small = [ci > p_small for ci in ct]
            miss_large = [ci > p_large for ci in ct]
            assert all(ms >= ml for ms, ml in zip(miss_small, miss_large))
            assert ck.adverse_missed_exact(ct, Ft, vv, R) == miss_small
            checked += 1
    assert checked > 0
    print(f"PASS 4 adverse dominance: at {checked} sampled tied (R, v) the least-acceptance")
    print("       missed set is a superset of the largest-price optimal missed set, exactly")

    # 5. Threshold endpoint insensitivity (continuity of n_K at every T_i).
    delta = Q(1, 2**40)
    worst = Q(0)
    for i, (T, _m, _r) in enumerate(th):
        nT_lo, nT_hi = env.n_interval(T, tol=Q(1, 10**20), max_splits=100)
        assert nT_lo == nT_hi, f"n_K not zero-width at T_{i+1}"
        nm_lo, _ = env.n_interval(T - delta, tol=Q(1, 10**20), max_splits=100)
        _, np_hi = env.n_interval(T + delta, tol=Q(1, 10**20), max_splits=100)
        gap = np_hi - nm_lo
        assert gap >= 0
        worst = max(worst, gap)
    print(f"PASS 5 endpoint insensitivity: n_K zero-width at all 7 thresholds;")
    print(f"       max exact gap n(T+2^-40) - n(T-2^-40) = {float(worst):.3e} (continuity)")

    # 6. Ordered-side continuity vs bypass-side jump (exact).
    print("PASS 6 one-sided behavior at the diagonal (exact scores at K_w):")
    for eps in (Q(1, 1000), Q(1, 10**6)):
        up = ck.ExactSeller.from_aY(a, [x + eps] + [x] * 6)
        assert up.is_ordered_Y() and not up.has_bypass_at_1()
        env_up = ck.ExactCanonicalEnv(up, K)
        lo_up, hi_up, _ = env_up.score_interval(tol=Q(1, 10**18), max_splits=300)
        assert lo_up == hi_up
        down = ck.ExactSeller.from_aY(a, [x - eps] + [x] * 6)
        assert down.has_bypass_at_1()
        env_dn = ck.ExactCanonicalEnv(down, K)
        lo_dn, hi_dn, _ = env_dn.score_interval(tol=Q(1, 10**18), max_splits=300)
        assert lo_dn == hi_dn
        print(
            f"       eps={float(eps):.0e}: ordered raise Y1: J={float(lo_up):.12f} | "
            f"bypass lower Y1: J={float(lo_dn):.12f}"
        )
        if eps == Q(1, 10**6):
            jump = 1 - lo_dn
            print(f"       bypass-side jump at eps->0: 1 - J = {float(jump):.6f} (C1 float claim: ~0.03)")
            assert Q(3, 100) < jump < Q(4, 100)

    # 7. Exact affinity of S in K on the fixed-structure region.
    for d in (Q(1, 10**4), Q(1, 10**6)):
        vals = []
        for sgn in (-1, 0, 1):
            envK = ck.ExactCanonicalEnv(seller, K + sgn * d)
            lo, hi, _ = envK.score_interval(tol=Q(1, 10**18), max_splits=100)
            assert lo == hi
            vals.append(lo)
        second = vals[0] - 2 * vals[1] + vals[2]
        assert second == 0, f"second difference nonzero at d={float(d)}"
        slope = (vals[2] - vals[0]) / (2 * d)
        print(f"PASS 7 exact affinity: d={float(d):.0e} second difference == 0 exactly; "
              f"dS/dK = {float(slope):.12f} (exact rational)")
    print("c3_adverse_ties: ALL PASS")


if __name__ == "__main__":
    main()
