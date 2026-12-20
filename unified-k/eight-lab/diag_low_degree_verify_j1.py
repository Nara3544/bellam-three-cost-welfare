#!/usr/bin/env python3
"""Verify the j={1} cleared polynomial identity against slack_check.Evaluation."""
import sys
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions")

from fractions import Fraction as Q
from math import prod

from slack_check import Profile, Evaluation, rounded_center, full_center
from diag_low_degree_pilot4 import build_cleared_j1

M = 7


def eval_sparse(F, values):
    """Evaluate sparse polynomial F at given values."""
    total = Q(0)
    for monomial, coeff in F.d.items():
        term = Q(coeff)
        for v, exp in zip(values, monomial):
            term *= v ** exp
        total += term
    return total


def main():
    k_prime, t = 454, 100
    K = Q(k_prime, t)

    print("Building cleared polynomial for j={1}...")
    F = build_cleared_j1(M, k_prime, t)
    print(f"  Monomials: {len(F.d):,}")
    deg = tuple(max(u) for u in zip(*F.d)) if F.d else (0,) * 8
    print(f"  Degrees: {deg}")
    print()

    # Test points
    test_points = [
        ("rounded CENTER", rounded_center()),
        ("full CENTER", full_center()),
        ("probe 1", Profile([Q(v, 100) for v in (2, 3, 4, 5, 6, 7, 8)], Q(4, 5))),
        ("probe 2", Profile([Q(v, 100) for v in (8, 7, 6, 5, 4, 3, 2)], Q(9, 10))),
        ("probe 3", Profile([Q(v, 1000) for v in (20, 35, 50, 65, 80, 95, 110)], Q(17, 20))),
    ]

    for name, p in test_points:
        values = tuple(p.a) + (p.s,)

        # Our sparse polynomial value
        num_val = eval_sparse(F, values)

        # Reference: compute 1-F+der1_j1 and multiply by denominator
        ev = Evaluation(p, K, max_depth=1, exact_depth=0)

        # der1 using only j=1 terms
        der1_j1 = Q(0)
        for i in range(3, p.m + 1):
            j = 1
            H = Q(1)
            for ell in range(j, i - 1):
                H *= 1 - p.a[ell]
            B = p.a[j - 1] * p.x * (1 - H)
            der1_j1 += (p.q * p.W[i - 1] * B * B * ev.L[j - 1]
                        / (p.D[i - 1] * p.Z[j - 1] ** 2))

        improved_j1 = 1 - ev.forced + der1_j1

        # Denominator: t * Pi_D * D_2
        pi_d = prod(p.D)
        D_2 = p.D[1]  # 0-indexed
        denom = t * pi_d * D_2

        ref_val = denom * improved_j1

        match = (num_val == ref_val)
        print(f"  {name}:")
        print(f"    num={float(num_val):.10e}")
        print(f"    ref={float(ref_val):.10e}")
        print(f"    match={match}")
        print(f"    improved_j1={float(improved_j1):.10e}")
        assert match, f"Identity failed at {name}!"

    print()
    print("PASS: all identity checks")


if __name__ == "__main__":
    main()
