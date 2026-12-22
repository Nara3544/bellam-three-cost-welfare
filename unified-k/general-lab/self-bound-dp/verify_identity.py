#!/usr/bin/env python3
"""Exact rational checks of the rewritten beta identity (no floats)."""
import json
import math
from fractions import Fraction as F

T = F(448146, 100000)


def sqrt_fraction(x):
    n = math.isqrt(x.numerator)
    d = math.isqrt(x.denominator)
    assert n * n == x.numerator and d * d == x.denominator
    return F(n, d)


def formulas(s, w, m, t, P, Y, S):
    Y1 = 1 - s
    assert 0 < w < s < 1 and 0 < P <= 1 and 0 < Y <= Y1
    U = 1 - P * Y
    H = U - w
    assert U >= s and H > 0
    A = 1 - w / s
    root = sqrt_fraction(t)
    kappa = 2 * (1 - 1 / root)
    z = T * A * U / m
    phi = max(F(0), z - t) * kappa / t
    old = (T * (1 - Y + S - w) - m + T * w * phi) / H
    e = T * T * w * kappa * A / (m * t)
    d = m + T * w * kappa - e * w
    h = 1 / (1 - w - P * Y)
    new = T + e + (T * (S - Y * (1 - P)) - d) * h
    return old, new, z - t, kappa


def main():
    cases = 0
    admissible_t1 = 0
    zero_kappa_extension = 0
    min_z_minus_t = None
    # Every t is a rational square, so even kappa is exact in Fraction.
    for t in (F(1), F(4), F(9, 4), F(16, 9), F(25, 16)):
        for s in (F(1, 10), F(1, 20), F(1, 2)):
            w = s / 20
            Y1 = 1 - s
            # t_max=T(s-w)/m=2t, hence z>=t for every U>=s.
            m = T * (s - w) / (2 * t)
            for P in (F(1), F(4, 5), F(3, 5)):
                for Y in (Y1, Y1 * F(4, 5), Y1 / 20):
                    for S in (F(0), F(1, 10), F(1, 5)):
                        old, new, zmt, kappa = formulas(s, w, m, t, P, Y, S)
                        assert old == new, (s, w, m, t, P, Y, S, old, new)
                        assert zmt >= 0
                        cases += 1
                        min_z_minus_t = zmt if min_z_minus_t is None else min(min_z_minus_t, zmt)
                        if t == 1:
                            admissible_t1 += 1
    # At t=1, kappa=0 makes the identity valid even outside z>=t.
    # This explicitly checks the positive-part branch, not just z>=t.
    t = F(1)
    s = F(1, 10)
    w = s / 20
    m = 2 * T * (s - w)
    old, new, zmt, kappa = formulas(s, w, m, t, F(1), 1 - s, F(0))
    assert zmt < 0 and kappa == 0 and old == new
    zero_kappa_extension += 1
    result = {
        "method": "exact Fraction arithmetic; rational-square t makes kappa rational",
        "T": "448146/100000",
        "identity_cases": cases,
        "admissible_t_eq_1_cases": admissible_t1,
        "zero_kappa_positive_part_extension_cases": zero_kappa_extension,
        "all_identities_exact": True,
        "minimum_z_minus_t_on_admissible_cases": str(min_z_minus_t),
        "zero_kappa_extension_has_z_minus_t": str(zmt),
    }
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
