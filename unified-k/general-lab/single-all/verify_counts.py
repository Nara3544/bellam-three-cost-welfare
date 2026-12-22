#!/usr/bin/env python3
"""Exact checks for the count-uniform substitutions (README section 2)."""
from fractions import Fraction as F
from math import comb
import random

from run_cover import BANDS, constants

if not __debug__:
    raise RuntimeError("assertions required")


def c_values(top):
    c, out = F(0), {2: F(0)}
    for n in range(3, top + 1):
        h = F(n - 2, 2 * (n - 1))
        assert c <= h / 2
        new = h * h / (4 * (h - c))
        # new is the maximum over p of c p^2 + h(1-p)p, whose value at p=1 is c.
        p = h / (2 * (h - c))
        assert c * p * p + h * (1 - p) * p == new >= c and 0 <= p <= 1
        assert new <= h / 2 < F(1, 4)
        c = out[n] = new
    return out


def bonus(lam, a, v):
    return lam * a * v - lam * lam * (1 - v) * F(5, 9)


def main():
    c = c_values(120)
    for n in range(3, 120):
        assert F(comb(n, 3), n**3) < F(comb(n + 1, 3), (n + 1) ** 3) < F(1, 6)
    # Band constants dominate every count in the band.
    previous = 9
    for first, last, _cap, _den in BANDS:
        assert first == previous
        cu, du = (F(x, 10**9) for x in constants(None if last is None else last - 2))
        for k in range(first, (last or 121) + 1):
            assert c[k - 2] <= cu and F(comb(k - 2, 3), (k - 2) ** 3) <= du
        previous = None if last is None else last + 1
    assert previous is None
    # Directions in V=1/N on random rational points (the proofs are in README).
    rng = random.Random(20261222)
    for _ in range(4000):
        n = rng.randint(7, 200)
        v = F(1, n)
        w = rng.choice([F(0), F(1, rng.randint(n, 400))])
        t = F(rng.randint(219, 562), 1000)
        el = lambda z: t - t * t * z / 2 + t**3 * z * z / 6
        assert el(v) <= el(w) <= t
        assert (1 - 2 * v) / (1 - v) <= (1 - 2 * w) / (1 - w) and (1 - v) / 2 <= (1 - w) / 2
        a = t * F(rng.randint(1, 1000), 1000)
        cap = F(rng.randint(0, 1000), 1000)
        lam = min(cap, 9 * a * w / (10 * (1 - w)))
        # lam is admissible for the larger 1/N as well and gives at least as much.
        assert lam <= 9 * a * v / (10 * (1 - v))
        assert bonus(lam, a, v) >= bonus(lam, a, w) >= 0
    print("PASS bands tile k>=9; c_N, D_N, L_N, pair factors and tie bonus are monotone")


if __name__ == "__main__":
    main()
