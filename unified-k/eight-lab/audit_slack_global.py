#!/usr/bin/env python3
"""Verify A1's exact_tensor guard rejects P_K, and probe the s=0 face."""
from fractions import Fraction as Q
from math import comb, prod
import sys

sys.path.insert(0, ".")
from slack_polynomial import build_factored
from audit_slack_independent import make_profile, forced_val, der1_closed


def check_tensor_guard():
    """A1's exact_tensor raises OverflowError if prod(max comb) >= 2^61."""
    degs_p = (23, 20, 17, 14, 11, 8, 5, 22)  # P_K degrees (measured)
    degs_h = (9, 8, 7, 6, 5, 4, 3, 8)        # H degrees (measured)

    for name, degs in (("H (A1)", degs_h), ("P_K", degs_p)):
        factor_prod = prod(max(comb(n, i) for i in range(n + 1)) for n in degs)
        limit = 2**61
        status = "PASS" if factor_prod < limit else "OVERFLOW"
        print(f"  {name:10s} deg={degs}")
        print(f"    prod(max comb) = {factor_prod:.3e}  vs 2^61={limit:.3e}"
              f"  -> {status}")
        tensor_size = prod(d + 1 for d in degs)
        gb = tensor_size * 8 / 1e9
        print(f"    tensor entries = {tensor_size:,}  ({gb:.1f} GB as int64)")


def probe_s_zero_face():
    """On the face s=0 (x=1), Pi_D=0 so P_K=0.  What is 1-F+der1 there?"""
    print("\n=== Face s=0 (x=1): P_K=0 but 1-F+der1=? ===")
    K = Q(454, 100)
    # x=1 exactly is outside Profile domain (assert 0<x<1).  Approach it.
    for x in (Q(999, 1000), Q(9999, 10000), Q(99999, 100000)):
        a = [Q(v, 20) for v in (1, 2, 3, 4, 5, 6, 7)]
        p = make_profile(a, x)
        F = forced_val(p, K)
        d1 = der1_closed(p, K)
        r = 1 - F + d1
        # Pi_D includes D_1 = s
        pi_d = Q(1)
        for v in p["D"]:
            pi_d *= v
        pi_z2 = Q(1)
        for v in p["Z"]:
            pi_z2 *= v * v
        P_K = pi_d * pi_z2 * 100 * r
        print(f"  x={float(x):.6f} s={float(p['s']):.2e}: "
              f"1-F+der1={float(r):.6e}  P_K={float(P_K):.6e}")


def probe_corner_a_zero():
    """At a=0 (all hazards zero), d=0.  Code asserts d>0.  What happens?"""
    print("\n=== Corner a=0: d=0, code asserts d>0 ===")
    K = Q(454, 100)
    for scale in (100, 1000, 10000):
        a = [Q(v, scale) for v in (1, 2, 3, 4, 5, 6, 7)]
        x = Q(1, 2)
        p = make_profile(a, x)
        F = forced_val(p, K)
        d1 = der1_closed(p, K)
        r = 1 - F + d1
        print(f"  a~1/{scale}: d={float(p['d']):.6e}  "
              f"1-F+der1={float(r):.6e}")
    # exactly a=0
    a = [Q(0)] * 7
    x = Q(1, 2)
    p = make_profile(a, x)
    print(f"  a=0 exactly: d={float(p['d']):.6e}  q={float(p['q']):.6e}")
    F = forced_val(p, K)
    print(f"  a=0 exactly: F={float(F):.6e}  1-F={float(1-F):.6e}")


if __name__ == "__main__":
    print("=== A1 exact_tensor guard vs P_K ===")
    check_tensor_guard()
    probe_s_zero_face()
    probe_corner_a_zero()
