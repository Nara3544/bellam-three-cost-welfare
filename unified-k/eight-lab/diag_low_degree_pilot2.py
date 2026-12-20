#!/usr/bin/env python3
"""Pilot 2: Random search for negative values of the cleared polynomial.

Tests the cleared numerator Num = H_K * clearing + R * clearing at many
random points in [0,1]^8 for various K values. If Num >= 0 everywhere
found, the improved bound 1-F+der1 >= 0 is plausible globally.

Also computes the exact pointwise margin 1-F+der1 at each probe for
comparison with the cleared polynomial sign.
"""
import sys
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions")

from fractions import Fraction as Q
from math import prod
import random

from slack_check import Profile, Evaluation, rounded_center, full_center
from diag_low_degree_pilot1b import (build_quantities_poly, build_Lambda,
                                      build_H_K, build_cleared_numerator)

M = 7


def random_profile(rng):
    """Generate a random profile in (0,1)^8."""
    a = [Q(rng.random()) for _ in range(M)]
    x = Q(rng.random())
    return Profile(a, x)


def near_center_profile(rng, center, scale):
    """Generate a profile near CENTER with given sup-displacement scale."""
    a = []
    for i in range(M):
        d = rng.uniform(-scale, scale)
        v = center[i] + Q(d).limit_denominator(10**9)
        a.append(max(Q(1, 10**6), min(Q(1) - Q(1, 10**6), v)))
    d = rng.uniform(-scale, scale)
    x = center[M] + Q(d).limit_denominator(10**9)
    x = max(Q(1, 10**6), min(Q(1) - Q(1, 10**6), x))
    return Profile(a, x)


def main():
    print("=== Pilot 2: Random search for negative cleared polynomial ===")
    print()

    rng = random.Random(12345)
    center = rounded_center()
    center_vals = tuple(center.a) + (center.s,)
    full = full_center()
    full_vals = tuple(full.a) + (full.s,)

    # Test at various K values
    K_tests = [
        (907, 200, "4.535 (A1)"),
        (454, 100, "4.54"),
        (4542, 1000, "4.542"),
        (4543, 1000, "4.543"),
        (45435, 10000, "4.5435"),
        (454361, 100000, "4.54361"),
        (204903, 45097, "K* milestone"),
    ]

    for k_prime, t, label in K_tests:
        K = Q(k_prime, t)
        print(f"--- K = {k_prime}/{t} = {float(K):.10f} ({label}) ---")

        # Build cleared polynomial for this K
        Q_ = build_quantities_poly(M)
        Lambda = build_Lambda(Q_, k_prime, t, M)
        H_K = build_H_K(Q_, k_prime, t, M)
        cleared_num, clearing = build_cleared_numerator(Q_, Lambda, H_K, k_prime, t, M)

        min_num = None
        min_improved = None
        min_point = None
        neg_count = 0
        total = 0

        test_points = []

        # CENTER points
        test_points.append(("rounded CENTER", center))
        test_points.append(("full CENTER", full))

        # Random uniform points
        for _ in range(500):
            test_points.append(("random", random_profile(rng)))

        # Near-center points at various scales
        for scale in [0.001, 0.005, 0.01, 0.02, 0.05, 0.1]:
            for _ in range(100):
                test_points.append((f"near({scale})", near_center_profile(rng, center_vals, scale)))

        # Corner-ish points
        for _ in range(100):
            a = [Q(rng.choice([0.001, 0.01, 0.1, 0.5, 0.9, 0.99])) for _ in range(M)]
            x = Q(rng.choice([0.001, 0.01, 0.1, 0.5, 0.9, 0.99]))
            try:
                test_points.append(("corner", Profile(a, x)))
            except AssertionError:
                pass

        # Boundary-near points (small s, small a_i)
        for _ in range(100):
            a = [Q(rng.random() * 0.01) for _ in range(M)]
            x = Q(1 - rng.random() * 0.01)
            try:
                test_points.append(("near-s0", Profile(a, x)))
            except AssertionError:
                pass

        for label_pt, p in test_points:
            total += 1
            try:
                values = tuple(p.a) + (p.s,)
                num_val = cleared_num.eval(values)

                # Also compute exact improved residual
                ev = Evaluation(p, K, max_depth=1, exact_depth=0)
                improved = 1 - ev.forced + ev.der1

                if min_num is None or num_val < min_num:
                    min_num = num_val
                    min_improved = improved
                    min_point = (label_pt, p)

                if num_val < 0:
                    neg_count += 1
                    if neg_count <= 5:
                        print(f"  NEG Num: {float(num_val):.6e} at {label_pt}")
                        print(f"    improved={float(improved):.6e}")
                        print(f"    a={[float(v) for v in p.a]}")
                        print(f"    s={float(p.s)}")

                # Sanity: sign of Num should match sign of improved (since denom > 0)
                if improved > 0 and num_val <= 0:
                    print(f"  SIGN MISMATCH: improved>0 but Num<=0 at {label_pt}")
                if improved < 0 and num_val >= 0:
                    print(f"  SIGN MISMATCH: improved<0 but Num>=0 at {label_pt}")

            except (AssertionError, ArithmeticError, ZeroDivisionError) as e:
                pass  # Skip points where evaluation fails (boundary)

        print(f"  Total points: {total}, negative Num: {neg_count}")
        if min_num is not None:
            print(f"  Min Num: {float(min_num):.6e}")
            print(f"  Min improved: {float(min_improved):.6e}")
            print(f"  At: {min_point[0]}")
        print()

    print("=== Done ===")


if __name__ == "__main__":
    main()
