#!/usr/bin/env python3
"""Try different (h, CONST) combinations to find the best box size / convexity trade-off."""
import sys
from fractions import Fraction as Q
from math import prod

SCALE = 1 << 224

# Import the interval machinery from a2_hessian
sys.path.insert(0, '.')
from a2_hessian import I, AD, ratio, CENTER, A, N, bounds, margins


def test_with_const(h, ext, const):
    box = bounds(h)
    v = [AD.var(j, I.bounds(Q(l - ext, 2**h), Q(r + ext, 2**h)))
         for j, (l, r, hh) in enumerate(box)]
    H = ratio(v[:7], v[7]).H
    g = margins(H)
    Fro2 = sum(t * t for row in A for t in row)
    margin_val = min(g) * 10**6 // SCALE
    ok = const * min(g) > Fro2 * SCALE
    ratio_val = const * min(g) / (Fro2 * SCALE)
    return margin_val, Fro2, ok, ratio_val


if __name__ == '__main__':
    print("Testing (h, CONST) combinations:")
    print(f"{'h':>3} {'CONST':>6} {'margin*1e6':>12} {'Fro2':>8} {'ratio':>8} {'pass':>5}")
    print("-" * 50)
    for h in range(14, 23):
        for const in (8, 12, 16, 20, 24, 32, 48, 64, 96, 128):
            m, f, ok, rval = test_with_const(h, 1, const)
            status = "PASS" if ok else ""
            if ok or (h >= 17 and const <= 24):
                print(f"{h:>3} {const:>6} {m:>12} {f:>8} {float(rval):>8.4f} {status:>5}")
