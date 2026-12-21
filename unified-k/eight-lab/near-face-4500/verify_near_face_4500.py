#!/usr/bin/env python3
"""Verify the A-dependent near-face diagonal transport at the 8-cost milestone.

Uses existing DIAG_NEAR_FACE §9 differential inequality; see README.md.
Verdicts via Fraction only. No assertions, files or imports beyond stdlib.
"""
from fractions import Fraction as Q


def main():
    K = Q(204903, 45097)
    delta = Q(231, 50) - K
    width = Q(1, 4500)
    minimum = None
    cells = 0
    for j in range(177, 403):
        lo, hi = Q(j, 512), Q(j+1, 512)
        P = (1-lo/7)**-7
        if P >= K+1:
            raise ArithmeticError("unexpected activation domain")
        R = max(Q(19, 1000), (P-1-hi)/(K+1-P))
        T = (1+hi/7)**7
        V = T*(1+hi**2/(2*R))
        Gcap = hi + Q(3, 14)*hi**2
        C = K*(V+Gcap/R)
        margin = delta*(lo-width)-width*C
        if not margin > 0:
            raise ArithmeticError((j, margin))
        minimum = margin if minimum is None else min(minimum, margin)
        cells += 1
    if cells != 226 or minimum is None or minimum <= Q(61, 100000):
        raise ArithmeticError((cells, minimum))
    print("PASS 226 slabs, all hazards > 1/4500, minimum normalized margin > 61/100000")


if __name__ == "__main__":
    main()
