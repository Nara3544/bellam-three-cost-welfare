#!/usr/bin/env python3
"""
one_inactive_verify.py — exact-rational checks for ONE_INACTIVE.md.

Resolves WEIGHTED_REVIEW O1 (tie-premise coverage) for the l=1 shared-maximum
case at k=8.  The claim checked here:

  When l=1 (exactly one inactive positive rank) and Y_1 = max_{i>1} Y_i
  (shared maximum), TERMINAL_GLOBAL's suffix-record block partition gives:

  (a) The first block is {1} (r_0 = 1 by least-index convention).
  (b) The second block starts at j=2 and its maximizing rank l* satisfies
      Y_{l*} = Y_1 (since Y_1 is the global max and some rank >=2 ties it).
  (c) The second block's high cutoff 1 - q*Y_{l*}/F_1 equals c_1 exactly.
  (d) E(c_1) = q*c_1 (only zero-cost mass contributes at v=c_1), so
      E(c_1)/(q*Y_1) = c_1/Y_1 = R exactly.

This means FINITE_GAIN's tie premise ("the first suffix child is selected at c
with denominator exactly R") holds for EVERY l=1 shared-maximum configuration,
including cases like Y_2 < Y_1 = Y_3 where the first max-attaining suffix rank
is later than rank 2.  The block structure, not the raw ordering, guarantees
the cutoff.

Run: python3 -B one_inactive_verify.py
"""

from fractions import Fraction as Fr
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from inactive_toolkit import Seller, random_seller


def suffix_record_blocks(seller):
    """TERMINAL_GLOBAL suffix-record block partition.

    Starting at j=1, end a block at the first l>=j maximizing Y over ranks
    >=j.  Restart at l+1.  Returns list of (start, end) index pairs.
    """
    m = seller.m
    Y = seller.Y
    blocks = []
    j = 1
    while j <= m:
        # find first l >= j maximizing Y over ranks >= j
        best_y = max(Y[i] for i in range(j, m + 1))
        l = next(i for i in range(j, m + 1) if Y[i] == best_y)
        blocks.append((j, l))
        j = l + 1
    return blocks


def block_cutoff(seller, block):
    """High cutoff for a suffix-record block: 1 - q*Y_l/F_{j-1}."""
    j, l = block
    q = seller.q
    F = seller.F
    Y = seller.Y
    if j == 1:
        # F_0 = q, so 1 - q*Y_l/q = 1 - Y_l
        return Fr(1) - Y[l]
    return Fr(1) - q * Y[l] / F[j - 1]


def E_at(seller, v):
    """E(v) = sum_i f_i * max(0, v - c_i)."""
    total = Fr(0)
    for i in range(seller.m + 1):
        if v > seller.c[i]:
            total += seller.f[i] * (v - seller.c[i])
    return total


def check_shared_max_block_cutoff(rng, n_trials=500):
    """Check that when l=1 and Y_1 = max_{i>1} Y_i, the second block's
    cutoff equals c_1 and E(c_1)/(q*Y_1) = R."""
    bad = 0
    tested = 0
    for _ in range(n_trials):
        m = rng.randint(3, 7)  # k = m+1 ranges from 4 to 8
        # Build a seller with Y_1 = max (shared maximum)
        # We need Y_1 >= all other Y_i, with at least one tie among i>1
        a = [None] + [Fr(rng.randint(1, 60), 100) for _ in range(m)]
        x = Fr(rng.randint(20, 95), 100)  # Y_1
        Y = [None, x]
        # Ensure at least one later rank ties Y_1
        tie_at = rng.randint(2, m)
        for i in range(2, m + 1):
            if i == tie_at:
                Y.append(x)  # tie with rank 1
            else:
                Y.append(x * Fr(rng.randint(30, 100), 100))  # strictly below
        try:
            s = Seller.from_hazards_Y(a, Y)
        except AssertionError:
            continue
        # costs strictly increasing, all in [0,1)
        if not all(s.c[i] < s.c[i + 1] for i in range(s.m)):
            continue
        if not (0 <= s.c[0] and s.c[-1] < 1):
            continue
        if any(f_ <= 0 for f_ in s.f):
            continue
        # Verify Y_1 = max
        if not all(s.Y[i] <= s.Y[1] for i in range(2, s.m + 1)):
            continue
        # Verify at least one tie among i>1
        if not any(s.Y[i] == s.Y[1] for i in range(2, s.m + 1)):
            continue

        tested += 1
        blocks = suffix_record_blocks(s)

        # (a) First block must be {1}
        if blocks[0] != (1, 1):
            bad += 1
            print(f"FAIL (a): first block = {blocks[0]}, expected (1,1)")
            continue

        # (b) Second block exists (since m >= 3)
        if len(blocks) < 2:
            bad += 1
            print(f"FAIL (b): only {len(blocks)} blocks")
            continue
        j2, l2 = blocks[1]
        if j2 != 2:
            bad += 1
            print(f"FAIL (b): second block starts at {j2}, expected 2")
            continue
        # The second block's maximizing rank must have Y = Y_1
        if s.Y[l2] != s.Y[1]:
            bad += 1
            print(f"FAIL (b): Y[{l2}] = {float(s.Y[l2])} != Y[1] = {float(s.Y[1])}")
            continue

        # (c) Second block cutoff = c_1
        cutoff2 = block_cutoff(s, blocks[1])
        if cutoff2 != s.c[1]:
            bad += 1
            print(f"FAIL (c): block2 cutoff = {float(cutoff2)}, c_1 = {float(s.c[1])}")
            continue

        # (d) E(c_1) = q * c_1 and E(c_1)/(q*Y_1) = c_1/Y_1 = R
        E_c1 = E_at(s, s.c[1])
        expected_E = s.q * s.c[1]
        if E_c1 != expected_E:
            bad += 1
            print(f"FAIL (d): E(c_1) = {float(E_c1)}, q*c_1 = {float(expected_E)}")
            continue
        x = s.Y[1]
        R = s.c[1] / x
        denom = E_c1 / (s.q * x)
        if denom != R:
            bad += 1
            print(f"FAIL (d): E(c_1)/(q*x) = {float(denom)}, R = {float(R)}")
            continue

        # (e) theta_2(1) = c_1 (cutoff for missing rank 2)
        theta2 = s.theta(2, Fr(1))
        if theta2 != s.c[1]:
            bad += 1
            print(f"FAIL (e): theta_2(1) = {float(theta2)}, c_1 = {float(s.c[1])}")
            continue

    print(f"shared-max block-cutoff: tested={tested} bad={bad}")
    return bad == 0 and tested > 0


def check_strict_first_record_excluded(rng, n_trials=200):
    """Sanity check: when Y_1 > max_{i>1} Y_i (strict first record), the
    first block is {1} and the second block's cutoff is NOT c_1 (it's
    strictly larger).  This confirms the case split is exhaustive."""
    bad = 0
    tested = 0
    for _ in range(n_trials):
        m = rng.randint(3, 7)
        a = [None] + [Fr(rng.randint(1, 60), 100) for _ in range(m)]
        x = Fr(rng.randint(50, 95), 100)  # Y_1 strictly largest
        Y = [None, x]
        for i in range(2, m + 1):
            Y.append(x * Fr(rng.randint(10, 90), 100))  # strictly below
        try:
            s = Seller.from_hazards_Y(a, Y)
        except AssertionError:
            continue
        if not all(s.c[i] < s.c[i + 1] for i in range(s.m)):
            continue
        if not (0 <= s.c[0] and s.c[-1] < 1):
            continue
        if any(f_ <= 0 for f_ in s.f):
            continue
        if not all(s.Y[i] < s.Y[1] for i in range(2, s.m + 1)):
            continue

        tested += 1
        blocks = suffix_record_blocks(s)
        if blocks[0] != (1, 1):
            bad += 1
            print(f"FAIL: first block = {blocks[0]}")
            continue
        if len(blocks) >= 2:
            cutoff2 = block_cutoff(s, blocks[1])
            # Under strict first record, Y_{l2} < Y_1, so cutoff2 > c_1
            if cutoff2 <= s.c[1]:
                bad += 1
                print(f"FAIL: strict record but cutoff2={float(cutoff2)} <= c_1={float(s.c[1])}")

    print(f"strict-first-record sanity: tested={tested} bad={bad}")
    return bad == 0 and tested > 0


def check_raw_bypass_forces_l_ge_2(rng, n_trials=200):
    """Check that Y_1 < max_{i>1} Y_i (raw bypass) forces the first block
    to have length >= 2, i.e. l >= 2.  This confirms l=1 is impossible
    under raw bypass."""
    bad = 0
    tested = 0
    for _ in range(n_trials):
        m = rng.randint(3, 7)
        a = [None] + [Fr(rng.randint(1, 60), 100) for _ in range(m)]
        # Y_1 strictly below some later rank
        Y = [None, Fr(rng.randint(20, 50), 100)]
        bypass_at = rng.randint(2, m)
        for i in range(2, m + 1):
            if i == bypass_at:
                Y.append(Fr(rng.randint(60, 95), 100))  # strictly above Y_1
            else:
                Y.append(Fr(rng.randint(20, 95), 100))
        try:
            s = Seller.from_hazards_Y(a, Y)
        except AssertionError:
            continue
        if not all(s.c[i] < s.c[i + 1] for i in range(s.m)):
            continue
        if not (0 <= s.c[0] and s.c[-1] < 1):
            continue
        if any(f_ <= 0 for f_ in s.f):
            continue
        # Verify raw bypass: Y_1 < max_{i>1}
        if not any(s.Y[i] > s.Y[1] for i in range(2, s.m + 1)):
            continue

        tested += 1
        blocks = suffix_record_blocks(s)
        # First block must end at l >= 2 (the first max-attaining rank)
        j1, l1 = blocks[0]
        if l1 < 2:
            bad += 1
            print(f"FAIL: raw bypass but first block ends at l={l1}")
            continue

    print(f"raw-bypass-forces-l>=2: tested={tested} bad={bad}")
    return bad == 0 and tested > 0


def main():
    rng = random.Random(20261220)
    ok = True
    ok &= check_shared_max_block_cutoff(rng, 500)
    ok &= check_strict_first_record_excluded(rng, 200)
    ok &= check_raw_bypass_forces_l_ge_2(rng, 200)
    print("ALL PASS" if ok else "FAILURES PRESENT")
    return 0 if ok else 1


if __name__ == "__main__":
    exit(main())
