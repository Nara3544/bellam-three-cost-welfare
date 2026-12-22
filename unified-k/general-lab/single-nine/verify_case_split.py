#!/usr/bin/env python3
"""Exhaustive exact checks of the k=9 single-inactive raw case split.

These are finite regressions for the analytic block argument, not a substitute
for LIVE_BLOCK, TERMINAL_GLOBAL, attainment, or the interval certificates.
"""
from fractions import Fraction as Q
from itertools import product

M = 8  # positive ranks at k=9; l=1 leaves N=M-1=7 suffix hazards


def suffix_record_blocks(y):
    """First-maximizer blocks, using one-based rank indices."""
    blocks = []
    j = 1
    while j <= M:
        best = max(y[j - 1:])
        end = next(i for i in range(j, M + 1) if y[i - 1] == best)
        blocks.append((j, end))
        j = end + 1
    return blocks


def patterns(first, later_values):
    for suffix in product(later_values, repeat=M - 1):
        yield (first,) + suffix


def check_shared_maxima():
    tested = 0
    p1 = Q(2, 5)
    q = Q(1, 3)
    f1 = q / p1
    y1 = Q(4, 5)
    c1 = 1 - p1 * y1
    for values in patterns(3, (1, 2, 3)):
        if 3 not in values[1:]:
            continue
        tested += 1
        blocks = suffix_record_blocks(values)
        assert blocks[0] == (1, 1)
        assert len(blocks) >= 2 and blocks[1][0] == 2
        ell = blocks[1][1]
        assert values[ell - 1] == values[0]
        # TERMINAL_GLOBAL cutoff for block (j=2,l=ell):
        # 1-q*Y_ell/F_1 = 1-P_1*Y_ell = c_1 when Y_ell=Y_1.
        cutoff = 1 - q * Q(values[ell - 1], 3) * y1 / f1
        assert cutoff == 1 - p1 * Q(values[ell - 1], 3) * y1 == c1
        # With ordered costs, E(c_1)=q*c_1: the rank-one term is zero
        # at equality and every later positive-cost term is nonpositive.
        E_c1 = q * c1
        R = c1 / y1
        assert E_c1 / (q * y1) == R
    assert tested == 3**7 - 2**7 == 2059
    print(f"PASS shared-maximum second-block cutoff: {tested} exact patterns")


def check_strict_first_record():
    tested = 0
    p1 = Q(2, 5)
    y1 = Q(4, 5)
    c1 = 1 - p1 * y1
    for values in patterns(3, (1, 2)):
        tested += 1
        blocks = suffix_record_blocks(values)
        assert blocks[0] == (1, 1)
        ell = blocks[1][1]
        assert values[ell - 1] < values[0]
        # The same cutoff formula is strictly above c_1 in this branch.
        cutoff = 1 - p1 * Q(values[ell - 1], 3) * y1
        assert cutoff > c1
    assert tested == 2**7 == 128
    print(f"PASS strict-first-record block sanity: {tested} exact patterns")


def check_raw_bypass():
    tested = 0
    for values in patterns(2, (1, 2, 3)):
        if 3 not in values[1:]:
            continue
        tested += 1
        blocks = suffix_record_blocks(values)
        assert blocks[0][0] == 1 and blocks[0][1] >= 2
    assert tested == 3**7 - 2**7 == 2059
    print(f"PASS raw bypass forces l>=2: {tested} exact patterns")


def main():
    assert M - 1 == 7
    check_shared_maxima()
    check_strict_first_record()
    check_raw_bypass()
    print("ALL CASE-SPLIT CHECKS PASS; analytic hypotheses remain external")


if __name__ == "__main__":
    main()
