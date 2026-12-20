#!/usr/bin/env python3
"""Quick check: build time and monomial count for j={1} cleared polynomial."""
import sys
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions")

import time
from math import comb, prod

from a1_diagonal_lower import P, build_diagonal

M = 7


def main():
    k_prime, t = 454, 100

    print("Step 1: Building H_K...")
    t0 = time.monotonic()
    H_K = build_diagonal(M, k_prime, t)
    t1 = time.monotonic()
    print(f"  Time: {t1-t0:.1f}s, monomials: {len(H_K.d):,}")

    print("Step 2: Building basic quantities...")
    P.n = M + 1
    a = [P.var(i) for i in range(M)]
    s = P.var(M)
    Y = 1 - s

    W, D, Z = [], [], []
    S = P(0)
    q = P(1)
    for j in range(M):
        D.append(1 - Y + S)
        W.append(a[j] * Y)
        S = S + W[-1]
        Z.append(1 - Y + S)
        q = q * (1 - a[j])

    Mconst = 1 - q * (1 + S)
    Lambda_0 = t * Mconst
    t2 = time.monotonic()
    print(f"  Time: {t2-t1:.1f}s")
    print(f"  D_2 monomials: {len(D[1].d)}")
    print(f"  Lambda_0 monomials: {len(Lambda_0.d):,}")

    print("Step 3: H_K * D_2...")
    t3 = time.monotonic()
    num = H_K * D[1]
    t4 = time.monotonic()
    print(f"  Time: {t4-t3:.1f}s, monomials: {len(num.d):,}")

    print("Step 4: Building T_i terms...")
    for i in range(3, M + 1):
        t5 = time.monotonic()
        H_i1 = P(1)
        for ell in range(1, i - 1):
            H_i1 = H_i1 * (1 - a[ell])
        b_i1 = a[0] * Y * (1 - H_i1)

        prod_D = P(1)
        for r in range(M):
            if r != i - 1 and r != 1:
                prod_D = prod_D * D[r]

        T_i = W[i - 1] * b_i1 * b_i1 * Lambda_0 * prod_D
        t6 = time.monotonic()
        print(f"  T_{i}: time={t6-t5:.1f}s, monomials={len(T_i.d):,}")

        t7 = time.monotonic()
        num = num + T_i
        t8 = time.monotonic()
        print(f"    after add: time={t8-t7:.1f}s, total monomials={len(num.d):,}")

    deg = tuple(max(u) for u in zip(*num.d)) if num.d else (0,) * 8
    print(f"\nFinal degrees: {deg}")
    print(f"Expected: (10, 8, 7, 6, 5, 4, 3, 9)")
    guard = prod(max(comb(n, i) for i in range(n + 1)) for n in deg)
    print(f"Guard: {guard:.2e} vs 2^61={2**61:.2e}, pass={guard < 2**61}")
    print(f"Total time: {time.monotonic()-t0:.1f}s")


if __name__ == "__main__":
    main()
