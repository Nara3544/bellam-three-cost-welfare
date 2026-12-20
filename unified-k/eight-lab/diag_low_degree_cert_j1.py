#!/usr/bin/env python3
"""Verify j={1} identity via fast DAG evaluation, then attempt Bernstein cert."""
import sys
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions")

from fractions import Fraction as Q
from math import prod
import time

from slack_check import Profile, Evaluation, rounded_center, full_center
from slack_polynomial import Poly, product
from diag_low_degree_pilot1b import build_quantities_poly, build_Lambda, build_H_K
from diag_low_degree_pilot3 import build_cleared_subset

M = 7


def main():
    k_prime, t = 454, 100
    K = Q(k_prime, t)

    print("=== Verify j={1} identity via DAG ===")
    Q_ = build_quantities_poly(M)
    Lambda = build_Lambda(Q_, k_prime, t, M)
    H_K = build_H_K(Q_, k_prime, t, M)
    cleared, clearing = build_cleared_subset(Q_, Lambda, H_K, k_prime, t, {1}, M)

    test_points = [
        ("rounded CENTER", rounded_center()),
        ("full CENTER", full_center()),
        ("probe 1", Profile([Q(v, 100) for v in (2, 3, 4, 5, 6, 7, 8)], Q(4, 5))),
        ("probe 2", Profile([Q(v, 100) for v in (8, 7, 6, 5, 4, 3, 2)], Q(9, 10))),
        ("probe 3", Profile([Q(v, 1000) for v in (20, 35, 50, 65, 80, 95, 110)], Q(17, 20))),
    ]

    for name, p in test_points:
        values = tuple(p.a) + (p.s,)
        num_val = cleared.eval(values)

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
        pi_d = prod(p.D)
        D_2 = p.D[1]
        denom = t * pi_d * D_2
        ref_val = denom * improved_j1

        match = (num_val == ref_val)
        print(f"  {name}: match={match}, improved_j1={float(improved_j1):.6e}")
        assert match, f"Failed at {name}"

    print("PASS: all DAG identity checks")
    print()

    # Now try Bernstein certificate
    print("=== Attempting Bernstein certificate ===")
    print("Building sparse polynomial...")
    from diag_low_degree_pilot4 import build_cleared_j1
    from a1_diagonal_lower import exact_tensor, proof
    import numpy as np

    t0 = time.monotonic()
    F = build_cleared_j1(M, k_prime, t)
    t1 = time.monotonic()
    print(f"  Build: {t1-t0:.1f}s, monomials: {len(F.d):,}")

    deg = tuple(max(u) for u in zip(*F.d)) if F.d else (0,) * 8
    print(f"  Degrees: {deg}")

    print("Converting to Bernstein tensor...")
    t2 = time.monotonic()
    B = exact_tensor(F)
    t3 = time.monotonic()
    print(f"  Conversion: {t3-t2:.1f}s, shape: {B.shape}")
    print(f"  Range: [{B.min()}, {B.max()}], negative: {np.count_nonzero(B < 0):,}")

    print("Running Bernstein subdivision (max_depth=60)...")
    t4 = time.monotonic()
    try:
        leaves, depth = proof(B, 0, 60)
        t5 = time.monotonic()
        print(f"  Subdivision: {t5-t4:.1f}s")
        print(f"PASS K_D^(8) >= {k_prime}/{t} = {k_prime/t:.10f}: "
              f"{leaves} leaves, max depth {depth}")
    except ArithmeticError as e:
        t5 = time.monotonic()
        print(f"  Subdivision: {t5-t4:.1f}s")
        print(f"FAIL: {e}")
        raise SystemExit(1) from e
    except Exception as e:
        t5 = time.monotonic()
        print(f"  Subdivision: {t5-t4:.1f}s")
        print(f"ERROR: {type(e).__name__}: {e}")
        raise

    print(f"Total time: {time.monotonic()-t0:.1f}s")


if __name__ == "__main__":
    main()
