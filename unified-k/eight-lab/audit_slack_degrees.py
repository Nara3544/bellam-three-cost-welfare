#!/usr/bin/env python3
"""Compute exact per-variable degrees of the Poly DAGs via finite differences."""
import sys
from fractions import Fraction as Q

sys.path.insert(0, ".")
from slack_polynomial import build_factored


def eval_at(poly, var, val, nvars=8, others=None):
    """Evaluate with values[var]=val, others fixed at generic rationals."""
    if others is None:
        others = [Q(3 + 2 * i, 7 + 3 * i) for i in range(nvars)]
    vals = list(others)
    vals[var] = Q(val)
    return poly.eval(tuple(vals))


def degree_in_var(poly, var, nvars=8, max_deg=80):
    """Exact degree in one variable via forward differences."""
    # evaluate at 0, 1, 2, ..., max_deg+1
    ys = [eval_at(poly, var, k, nvars) for k in range(max_deg + 2)]
    # forward differences
    diffs = ys
    for d in range(1, max_deg + 2):
        diffs = [diffs[i + 1] - diffs[i] for i in range(len(diffs) - 1)]
        if all(v == 0 for v in diffs):
            return d - 1
    return -1  # degree > max_deg


def main():
    m = 7
    nvars = 8
    H, S, improved, pi_d, pi_z2, tc = build_factored(m, 454, 100)
    for name, poly in (("H (A1 forced)", H),
                       ("pi_d", pi_d),
                       ("pi_z2", pi_z2),
                       ("S_pol", S),
                       ("H*pi_z2", H * pi_z2),
                       ("P_K improved", improved)):
        degs = tuple(degree_in_var(poly, v, nvars) for v in range(nvars))
        size = 1
        for d in degs:
            size *= d + 1
        print(f"{name:16s} degrees={degs}  tensor={size:,}")


if __name__ == "__main__":
    main()
