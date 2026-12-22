"""Regression check for the child-skip rule in canonical_k.py.

A child score is zero exactly when E(t) <= M/K. The rule t <= M/(K f_0) is
equivalent only for t <= c_1. On the seller below the old rule declared psi
monotone on a cell with an interior maximum, and the engine returned a value
below a lower bound that this file computes without the engine.
"""
import sys
from bisect import bisect_right
from fractions import Fraction as F

import canonical_k as ck

C = [F(0), F(2, 23), F(9, 23), F(16, 23), F(19, 23)]
MASS = [F(4, 17), F(7, 34), F(4, 17), F(1, 17), F(9, 34)]
K = F(57, 10)
GRID = 1500


def grid_lower_bound(target):
    """Exact lower bound: child scores are rounded down to earlier grid points."""
    seller = ck.ExactSeller.from_cf(C, MASS)      # only E, M and cutoffs are used
    points = [target * i / GRID for i in range(GRID + 1)]
    scores = [F(0)]
    for u in points[1:]:
        gain = sum((MASS[i + 1] * (u - C[i + 1])
                    * scores[bisect_right(points, t, hi=len(scores)) - 1]
                    for i, (t, _, r) in enumerate(seller.theta_at(u)) if r >= 0 and t > 0),
                   F(0))
        raw = K + (gain - seller.M) / seller.E(u)
        value = max(scores[-1], raw)
        scores.append(F(value.numerator * 10**12 // value.denominator, 10**12))
    return scores[-1]


def main():
    seller = ck.ExactSeller.from_cf(C, MASS)
    env = ck.ExactCanonicalEnv(seller, K)
    assert C[1] < env.v_act and seller.e(env.v_act) > env.v_act
    target = F(18, 25)
    low = grid_lower_bound(target)
    lo, hi = env.n_interval(target, tol=F(1, 1000), max_splits=8)
    print("grid lower bound", float(low), "engine", float(lo), float(hi))
    assert lo <= hi and hi >= low, "engine upper endpoint is below a valid lower bound"
    print("PASS engine enclosure is consistent on the skip-rule seller")


if __name__ == "__main__":
    sys.exit(main())
