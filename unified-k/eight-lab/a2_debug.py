#!/usr/bin/env python3
"""Debug: compute F(CENTER) exactly with Fraction and compare with interval AD."""
from fractions import Fraction as Q
from math import prod

CENTER_STR = (
    '0.04760680601235336993403193155470573947982452657456996610043081837667488250634793',
    '0.05984306365801384237711443183349987983283051267988871218759732509836585072614001',
    '0.06920035735860929881978327989488299392907512171385211677845995612072246610249508',
    '0.07606150911247396395480320815169809582288738226821106394205495337714511868989858',
    '0.08134556283793387625061568204450063072385105735297013381649570161110318170870585',
    '0.08576519534704255890621621142056194963099159491040394302367333124782819669776541',
    '0.08980632879611125687473566688754181109119417890644117068710656483765420629671835',
    '0.91667995119086908174210234181542153474387375314111986680964035926623557457933662',
)
CENTER = tuple(Q(s) for s in CENTER_STR)


def ratio_exact(al, x):
    """Exact Fraction computation of F = B/(B+L)."""
    q = prod(1 - a for a in al)
    M = 1 - q * (1 + x * sum(al))
    SM = Q(0)
    SG = Q(0)

    def tree(j, z, w):
        nonlocal SM, SG
        for i in range(j):
            s = prod(1 - al[u] for u in range(i + 1, j)) * (1 - z)
            g = al[i] * x * (1 - s)
            zz = al[i] * s
            E = 1 + x * (sum(al[:i]) - 1 + zz)
            wg = w * g
            W = wg / E
            SM += W
            SG += q * wg
            tree(i, zz, W)

    tree(7, Q(1), Q(1))
    B = 1 + M * SM
    return B / (B + SG)


if __name__ == "__main__":
    al = list(CENTER[:7])
    x = CENTER[7]
    F = ratio_exact(al, x)
    print(f"F(CENTER) exact = {float(F):.20f}")
    print(f"F(CENTER) * 10^50 = {float(F * 10**50):.6f}")
    # Print as integer division
    num = F.numerator * 10**50
    den = F.denominator
    lo = num // den
    hi = -(-num // den)
    print(f"floor(F*10^50) = {lo}")
    print(f"ceil(F*10^50)  = {hi}")
    print(f"F = {lo}/10^50 to {hi}/10^50")
    # Also compute decimal approximation to 60 digits
    print(f"F ≈ {float(F):.60f}")
