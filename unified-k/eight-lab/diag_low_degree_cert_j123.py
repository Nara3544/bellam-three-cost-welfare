#!/usr/bin/env python3
"""Build and certify der1 subset j={1,2,3} at various K values.

j={1,2,3} has 12 terms, degrees (12,10,8,6,5,4,3,11), tensor 13.0M,
margin 8.52e-4 at CENTER (92% of full der1).
"""
import sys
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions")

from math import comb, prod
import numpy as np
import time

from a1_diagonal_lower import P, build_diagonal, exact_tensor, split, proof

M = 7


def build_cleared_subset_sparse(m, k_prime, t, j_subset):
    """Build cleared numerator for der1 subset using sparse P class."""
    P.n = m + 1
    a = [P.var(i) for i in range(m)]
    s = P.var(m)
    Y = 1 - s

    W, D, Z = [], [], []
    S = P(0)
    q = P(1)
    for j in range(m):
        D.append(1 - Y + S)
        W.append(a[j] * Y)
        S = S + W[-1]
        Z.append(1 - Y + S)
        q = q * (1 - a[j])

    Mconst = 1 - q * (1 + S)

    # Lambda recurrence
    Lambda = [t * Mconst]
    for j in range(1, m):
        Lambda.append(Lambda[-1] * (1 - a[j - 1]) + q * k_prime * a[j - 1] * Z[j - 1])

    H_K = build_diagonal(m, k_prime, t)

    # Clearing factor: prod_{j in j_subset} D_{j+1} (0-indexed D[j])
    clearing = P(1)
    for j in j_subset:
        clearing = clearing * D[j]

    num = H_K * clearing

    # Add R terms
    for i in range(3, m + 1):
        for j in range(1, i - 1):
            if j not in j_subset:
                continue
            # H_ij = prod_{l=j+1}^{i-1} (1-a_l)  (0-indexed: a[j]..a[i-2])
            H_ij = P(1)
            for ell in range(j, i - 1):
                H_ij = H_ij * (1 - a[ell])
            b_ij = a[j - 1] * Y * (1 - H_ij)

            # prod_{r != i, r != j+1} D_r (0-indexed: r != i-1, r != j)
            prod_D = P(1)
            for r in range(m):
                if r != i - 1 and r != j:
                    prod_D = prod_D * D[r]

            # clearing / D[j] (0-indexed)
            c_over_d = P(1)
            for jj in j_subset:
                if jj != j:
                    c_over_d = c_over_d * D[jj]

            # Term = W_i * b_ij^2 * Lambda_{j-1} * prod_D * c_over_d
            term = W[i - 1] * b_ij * b_ij * Lambda[j - 1] * prod_D * c_over_d
            num = num + term

    return num


def main():
    j_subset = {1, 2, 3}
    k_prime = int(sys.argv[1]) if len(sys.argv) > 1 else 454
    t = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    max_depth = int(sys.argv[3]) if len(sys.argv) > 3 else 60

    print(f"=== Bernstein cert for der1 j={sorted(j_subset)} at K={k_prime}/{t} ===")
    print(f"max_depth={max_depth}")
    print()

    t0 = time.monotonic()
    print("Building sparse polynomial...")
    F = build_cleared_subset_sparse(M, k_prime, t, j_subset)
    t1 = time.monotonic()
    print(f"  Build: {t1-t0:.1f}s, monomials: {len(F.d):,}")

    deg = tuple(max(u) for u in zip(*F.d)) if F.d else (0,) * 8
    print(f"  Degrees: {deg}")
    guard = prod(max(comb(n, i) for i in range(n + 1)) for n in deg)
    print(f"  Guard: {guard:.2e} vs 2^61={2**61:.2e}, pass={guard < 2**61}")

    print("Converting to Bernstein tensor...")
    t2 = time.monotonic()
    B = exact_tensor(F)
    t3 = time.monotonic()
    print(f"  Conversion: {t3-t2:.1f}s, shape: {B.shape}")
    print(f"  Range: [{B.min()}, {B.max()}], negative: {np.count_nonzero(B < 0):,}")

    print(f"Running Bernstein subdivision (max_depth={max_depth})...")
    t4 = time.monotonic()
    try:
        leaves, depth = proof(B, 0, max_depth)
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
