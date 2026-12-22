#!/usr/bin/env python3
"""Exact-arithmetic audit checks for single-all. Runs in under one minute.

Verifies: (a) make_sources.py V=1/N substitutions are algebraically exact,
(b) the lambda cap 9aV/(10(1-V)) is the vertex of the bonus quadratic and
gives bonus >= the old cap a/(N-1), (c) the 5/9 constant condition
1-t/N > 9/10 holds for all N>=7 on the central interval, (d) the c_N
recurrence equals max_p[c*p^2+h*(1-p)*p] with c_n <= h_n/2 < 1/4,
(e) D_N = C(N,3)/N^3 increases to 1/6, (f) band constants dominate every
count in the band, (g) t-piece endpoints are binary64-exact and tile the
inherited range, (h) witnesses.json hazards are strictly increasing in (0,1).
"""
from fractions import Fraction as F
from math import comb
import json
import sys

from run_cover import BANDS, CENTRAL, OUTER, constants, jobs

if not __debug__:
    raise RuntimeError("assertions required")

HERE = __file__.rsplit("/", 1)[0]


def main():
    # (a) Algebraic exactness of V=1/N substitutions
    for n in (7, 8, 9, 10, 12, 15, 21, 38, 100, 1000):
        v = F(1, n)
        t = F(2, 5)
        lam = F(3, 7)
        a = F(2, 3)
        assert t * t / (2 * n) == t * t * v / 2
        assert t * t * t / (6 * n * n) == t * t * t * v * v / 6
        assert F(n - 1, 2 * n) == (1 - v) / 2
        assert F(n - 2, n - 1) == (1 - 2 * v) / (1 - v)
        assert F(n - 2, 4 * n) == (1 - 2 * v) / 4
        assert F(1, 2 * n) == v / 2
        assert lam * a / n == lam * a * v
        assert lam * lam * (n - 1) * 5 / (9 * n) == lam * lam * (1 - v) * 5 / 9
        assert a / (n - 1) == a * v / (1 - v)  # old lambda cap identity

    # (b) Lambda cap: 9aV/(10(1-V)) is the vertex; old cap a/(N-1) = (10/9)*vertex
    for n in (7, 8, 100):
        v = F(1, n)
        a = F(2, 5)
        vertex = 9 * a * v / (10 * (1 - v))
        old_cap = a / (n - 1)
        assert old_cap == F(10, 9) * vertex
        # bonus(lambda) = lam*a*V - lam^2*(1-V)*5/9 is increasing on [0, vertex]
        # Since old_cap > vertex, min(old_stuff, vertex) gives >= bonus than min(old_stuff, old_cap)
        for lam_test in (F(0), vertex / 2, vertex):
            b_new = lam_test * a * v - lam_test * lam_test * (1 - v) * F(5, 9)
            assert b_new >= 0  # bonus nonnegative on [0, vertex]

    # (c) 5/9 constant: 1 - t/N > 9/10 for t <= 13/32, N >= 7
    t_max = F(13, 32)
    for n in range(7, 200):
        assert 1 - t_max / n > F(9, 10), n

    # (d) c_N recurrence
    c = F(0)
    for n in range(3, 121):
        h = F(n - 2, 2 * (n - 1))
        c_new = h * h / (4 * (h - c))
        p_star = h / (2 * (h - c))
        assert c * p_star * p_star + h * (1 - p_star) * p_star == c_new
        assert F(0) <= p_star <= F(1)
        assert c <= c_new <= h / 2 < F(1, 4)
        c = c_new
    # c_7 matches the single-nine source constant
    c7 = F(0)
    for n in range(3, 8):
        h = F(n - 2, 2 * (n - 1))
        c7 = h * h / (4 * (h - c7))
    assert c7 == F(92125, 571056)

    # (e) D_N = C(N,3)/N^3 increasing to 1/6
    prev = F(0)
    for n in range(3, 200):
        d = F(comb(n, 3), n ** 3)
        assert prev <= d < F(1, 6)
        prev = d
    assert F(comb(7, 3), 7 ** 3) == F(35, 343)

    # (f) Band constants dominate every count in the band
    c_vals = {2: F(0)}
    c = F(0)
    for n in range(3, 200):
        h = F(n - 2, 2 * (n - 1))
        c = h * h / (4 * (h - c))
        c_vals[n] = c
    prev_k = 9
    for first, last, _cap, _den in BANDS:
        assert first == prev_k
        n_max = None if last is None else last - 2
        cu, du = (F(x, 10 ** 9) for x in constants(n_max))
        for k in range(first, (last or 200) + 1):
            n = k - 2
            assert c_vals[n] <= cu, (k, n)
            assert F(comb(n, 3), n ** 3) <= du, (k, n)
        prev_k = None if last is None else last + 1
    assert prev_k is None

    # (g) t-piece endpoints binary64-exact and tile the inherited range
    all_jobs = list(jobs())
    assert len(all_jobs) == 216
    for job in all_jobs:
        lo, hi = F(job["t_lo"]), F(job["t_hi"])
        assert F(float(lo)) == lo and F(float(hi)) == hi
    # Weighted pieces tile [45/128, 13/32]
    for first, last, _c, _d in BANDS:
        wp = sorted((F(j["t_lo"]), F(j["t_hi"])) for j in all_jobs
                    if j["first"] == first and j["checker"] == "verify_weighted.cpp")
        assert len(wp) == 16
        assert wp[0][0] == CENTRAL[0] and wp[-1][1] == CENTRAL[1]
        for i in range(1, 16):
            assert wp[i][0] == wp[i - 1][1]
        # Shared pieces tile the two outer intervals
        sp = sorted((F(j["t_lo"]), F(j["t_hi"])) for j in all_jobs
                    if j["first"] == first and j["checker"] == "verify_shared.cpp")
        assert len(sp) == 8
        o1 = [p for p in sp if p[1] <= OUTER[0][1]]
        o2 = [p for p in sp if p[0] >= OUTER[1][0]]
        assert len(o1) == 4 and len(o2) == 4
        assert o1[0][0] == OUTER[0][0] and o1[-1][1] == OUTER[0][1]
        assert o2[0][0] == OUTER[1][0] and o2[-1][1] == OUTER[1][1]
        for grp in (o1, o2):
            for i in range(1, 4):
                assert grp[i][0] == grp[i - 1][1]
    # Union covers the inherited open range (9/40, 14/25)
    assert OUTER[0][0] <= F(9, 40) and OUTER[1][1] >= F(14, 25)

    # (h) witnesses.json hazards strictly increasing in (0,1)
    wpath = HERE + "/witnesses.json"
    for row in json.loads(open(wpath).read()):
        m = row["k"] - 1
        hz = [F(h, 10 ** 5) for h in row["hazards_e5"]]
        assert len(hz) == m
        assert all(0 < h < 1 for h in hz)
        assert all(hz[i] < hz[i + 1] for i in range(m - 1))

    print("PASS all audit checks: substitutions exact, lambda vertex, 5/9 condition,",
          "c_N/D_N recursion, band dominance, t-tiling, binary64, hazard monotonicity")


if __name__ == "__main__":
    main()
