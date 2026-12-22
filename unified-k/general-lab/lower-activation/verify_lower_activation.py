#!/usr/bin/env python3
"""Exact chord, cap, and finite-hazard checks for lower-activation/README.md.

Run with assertions enabled:
    python3.11 -B verify_lower_activation.py

The chord certificates are replayed through the inherited verify_chord.py.
No integral cover is run and no file is written by this script.
"""
from fractions import Fraction as F
from pathlib import Path
import contextlib
import io
import re
import sys

HERE = Path(__file__).resolve().parent
UNIFIED = HERE.parents[1]
TEAMB = UNIFIED / "wave3" / "teamB_localization"
FAMILY_MD = UNIFIED.parents[0] / "continuous" / "global" / "FAMILY.md"
sys.path.insert(0, str(TEAMB))

from verify_chord import witness                      # noqa: E402
from verify_cubic_chord import profile as CUBIC       # noqa: E402

if not __debug__:
    raise RuntimeError("assertions required")


def dec(s):
    """Convert an exact nonnegative decimal string to a Fraction."""
    s = s.strip()
    assert re.fullmatch(r"0\.\d+", s), s
    num, den = s.split(".")
    return F(int(num + den), 10 ** len(den))


def hazard_upper(n, t):
    """The rational Taylor upper bound used by FINITE_MASS/DENSITY_PRICE."""
    return t - t * t / (2 * n) + t ** 3 / (6 * n * n)


def main():
    text = FAMILY_MD.read_text()
    lo_m = re.search(r"0\.80150373513418632624438539988338877096144671240647", text)
    hi_m = re.search(r"0\.80150373513418632624438539988338877096144671240648", text)
    assert lo_m and hi_m, "FAMILY decimal bounds not found"
    fam_lo = dec(lo_m.group(0))
    fam_hi = dec(hi_m.group(0))
    g0 = F(8015037351341863, 10 ** 16)
    g_hi = F(801504, 1000000)
    assert g0 < fam_lo
    assert fam_hi < g_hi
    A_lo = g0 / (1 - g0)
    A_hi = g_hi / (1 - g_hi)
    assert A_lo > F(4037, 1000)
    assert A_lo < A_hi
    print("FAMILY bracket and odds bases: PASS")
    print("A_lo =", A_lo)
    print("A_hi =", A_hi)

    # label, m, delta, cap (None means the 4.1 cap is expected to fail),
    # expected positive excess in trillionths from the inherited witness.
    candidates = [
        ("inherited-110", 109, F(33, 1000), F(4071, 1000), 60067189),
        ("near-100", 99, F(37, 1000), F(4075, 1000), 279821282),
        ("near-100-tighter", 99, F(181, 5000), F(4075, 1000), 13667474),
        ("near-60", 59, F(62, 1000), F(41, 10), 312761779),
        ("near-50", 49, F(74, 1000), None, 71916861),
    ]
    for label, m, delta, cap, expected in candidates:
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            witness(m, A_lo + delta, x=F(93565, 100000), profile=CUBIC)
        out = buf.getvalue().strip()
        match = re.search(r"PASS chord (\d+) excess in trillionths (\d+)", out)
        assert match, (label, out)
        assert int(match.group(1)) == m + 1
        excess = int(match.group(2))
        assert excess == expected and excess > 0, (label, excess, expected)
        K_lo = A_lo + delta
        K_hi = A_hi + delta
        print(label, "witness: PASS; chord", m + 1, "excess", excess)
        print("  certified for every k >=", m + 1,
              ": A_lo < A <= K_k < A_lo+delta =", K_lo)
        print("  A_hi+delta =", K_hi)
        if cap is None:
            assert K_lo > F(41, 10) and K_hi > F(41, 10)
            print("  4.1 cap: FAIL (K_lo-4.1 =", K_lo - F(41, 10), ")")
        else:
            assert K_hi < cap, (label, K_hi, cap)
            print("  cap", cap, ": PASS; exact margin cap-(A_hi+delta) =", cap - K_hi)

    cap41 = F(41, 10)
    delta_cap_hi = cap41 - A_hi
    print("4.1-(A_hi) =", delta_cap_hi)
    assert F(62, 1000) < delta_cap_hi
    assert F(74, 1000) > delta_cap_hi

    # FINITE_MASS/DENSITY_PRICE's finite-N hazard estimate.  The proof of
    # AM-GM and the signed Taylor remainder is in README.md; these checks
    # exercise its exact rational algebra and padding convention.
    for n in (49, 59, 99, 109, 112):
        for t in (F(1), F(3, 2), F(2)):
            bound = hazard_upper(n, t)
            assert 0 < bound < t
            derivative = 1 - t / n + t * t / (2 * n * n)
            assert derivative == (1 + (1 - t / n) ** 2) / 2
            assert derivative > 0
            assert hazard_upper(n, t) < hazard_upper(n + 1, t)
        hazards = [F(1, 10), F(1, 5), F(1, 20), F(1, 30)]
        survival = F(1)
        for a in hazards:
            survival *= 1 - a
        total = sum(hazards)
        q = 1 - total / n
        # Padding with zero hazards gives N factors, N-n of them equal to 1.
        # This is the exact rational form of AM-GM on those N factors.
        assert q >= 0 and survival <= q ** n
    print("finite-N hazard algebra and zero-padding samples: PASS")

    # EFFECTIVE_STARTUP section 6's post-activation scale, kept separate
    # from the finite-N sum bound above.  No activation conclusion is made.
    for label, delta in (
        ("110-candidate", F(33, 1000)),
        ("100-candidate", F(37, 1000)),
        ("50-candidate", F(74, 1000)),
        ("effective-startup", F(1, 10 ** 6)),
        ("short-startup", F(12, 100000)),
        ("banded-startup", F(6, 10000)),
    ):
        squared = 29 * delta
        print(label, "29*delta =", squared,
              "; sqrt(29*delta)<1:", squared < 1,
              "; sqrt(29*delta)<=1/200:", squared <= F(1, 200) ** 2)
    epsilon = F(1, 200)
    delta_for_epsilon = epsilon ** 2 / 29
    assert delta_for_epsilon == F(1, 1160000)
    assert F(1, 10 ** 6) > delta_for_epsilon
    assert F(33, 1000) < 1 / 29
    assert F(37, 1000) > 1 / 29
    assert F(74, 1000) > 1 / 29
    print("delta needed for the pointwise 1/200 scale =", delta_for_epsilon)
    print("ALL EXACT CHECKS PASSED (no activation integral certificate claimed)")


if __name__ == "__main__":
    main()
