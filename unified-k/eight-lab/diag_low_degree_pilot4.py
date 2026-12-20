#!/usr/bin/env python3
"""Pilot 4: Attempt Bernstein certificate for der1 subset j={1} at K=4.54.

Builds the cleared polynomial Num = H_K * D_2 + sum_{i=3..7} T_i where:
  T_i = W_i * b_i1^2 * Lambda_0 * (prod_{r != i, r != 2} D_r)
using the sparse P class from a1_diagonal_lower.py, then runs exact
Bernstein subdivision.

The j={1} subset has degrees (10,8,7,6,5,4,3,9), tensor 6.65M entries —
comparable to A1's H_K (5.4M). If this certifies, it proves
a global diagonal lower bound above 4.535.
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


def build_cleared_j1(m, k_prime, t):
    """Build Num = H_K * D_2 + sum_{i=3..m} T_i as sparse polynomial.

    T_i = W_i * b_i1^2 * Lambda_0 * (prod_{r != i, r != 2} D_r)
    where b_i1 = a_1 * x * (1 - prod_{l=2}^{i-1} (1-a_l)).
    """
    P.n = m + 1
    a = [P.var(i) for i in range(m)]
    s = P.var(m)
    Y = 1 - s  # x

    # Build basic quantities
    W, D, Z = [], [], []
    S = P(0)
    q = P(1)
    for j in range(m):
        D.append(1 - Y + S)  # D_{j+1} = s + sum_{l<=j} W_l
        W.append(a[j] * Y)
        S = S + W[-1]
        Z.append(1 - Y + S)
        q = q * (1 - a[j])

    Mconst = 1 - q * (1 + S)
    Lambda_0 = t * Mconst

    # H_K from build_diagonal
    H_K = build_diagonal(m, k_prime, t)

    # D_2 = D[1] (0-indexed)
    D_2 = D[1]

    # Num = H_K * D_2
    num = H_K * D_2

    # Add T_i for i=3..m (1-indexed), j=1
    for i in range(3, m + 1):
        # b_i1 = a_1 * x * (1 - prod_{l=2}^{i-1} (1-a_l))
        # 0-indexed: a[0] * Y * (1 - prod_{l=1}^{i-2} (1-a[l]))
        H_i1 = P(1)
        for ell in range(1, i - 1):  # 0-indexed: a[1]..a[i-2] = a_2..a_{i-1}
            H_i1 = H_i1 * (1 - a[ell])
        b_i1 = a[0] * Y * (1 - H_i1)

        # prod_{r != i, r != 2} D_r (1-indexed r)
        # 0-indexed: prod_{r != i-1, r != 1} D[r]
        prod_D = P(1)
        for r in range(m):
            if r != i - 1 and r != 1:
                prod_D = prod_D * D[r]

        # T_i = W_i * b_i1^2 * Lambda_0 * prod_D
        # W_i is W[i-1] (0-indexed)
        T_i = W[i - 1] * b_i1 * b_i1 * Lambda_0 * prod_D
        num = num + T_i

    return num


def main():
    k_prime = int(sys.argv[1]) if len(sys.argv) > 1 else 454
    t = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    max_depth = int(sys.argv[3]) if len(sys.argv) > 3 else 80

    print(f"=== Pilot 4: Bernstein certificate for der1 j={{1}} at K={k_prime}/{t} ===")
    print()

    t0 = time.monotonic()
    print("Building cleared polynomial...")
    F = build_cleared_j1(M, k_prime, t)
    t1 = time.monotonic()
    print(f"  Build time: {t1 - t0:.1f}s")
    print(f"  Monomials: {len(F.d):,}")

    deg = tuple(max(u) for u in zip(*F.d)) if F.d else (0,) * 8
    print(f"  Degrees: {deg}")
    print(f"  Expected: (10, 8, 7, 6, 5, 4, 3, 9)")

    # Check guard
    guard = prod(max(comb(n, i) for i in range(n + 1)) for n in deg)
    print(f"  Bernstein guard: {guard:.2e} vs 2^61={2**61:.2e}")
    if guard >= 2**61:
        print("  ERROR: guard exceeded!")
        return

    print()
    print("Converting to Bernstein tensor...")
    t2 = time.monotonic()
    B = exact_tensor(F)
    t3 = time.monotonic()
    print(f"  Conversion time: {t3 - t2:.1f}s")
    print(f"  Tensor shape: {B.shape}")
    print(f"  Coefficient range: [{B.min()}, {B.max()}]")
    print(f"  Negative entries: {np.count_nonzero(B < 0):,}")

    print()
    print(f"Certifying nonnegativity (max_depth={max_depth})...")
    t4 = time.monotonic()
    try:
        leaves, depth = proof(B, 0, max_depth)
        t5 = time.monotonic()
        print(f"  Subdivision time: {t5 - t4:.1f}s")
        print(f"PASS K_D^(8) >= {k_prime}/{t} = {k_prime/t:.10f}: "
              f"{leaves} leaves, max depth {depth}")
        print(f"Total time: {t5 - t0:.1f}s")
    except ArithmeticError as e:
        t5 = time.monotonic()
        print(f"  Subdivision time: {t5 - t4:.1f}s")
        print(f"FAIL: {e}")
        print(f"Total time: {t5 - t0:.1f}s")


if __name__ == "__main__":
    main()
