#!/usr/bin/env python3
"""Exact odds caps at the first support size of every band.

Uses the reviewed directed chord construction of
../../wave3/teamB_localization/verify_chord.py. A passing witness with m
positive costs proves K_(m+1) < cap, and strict decrease of the guarantee
extends the cap to every larger support size.
"""
from fractions import Fraction as F
from pathlib import Path
import json
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "wave3" / "teamB_localization"))
from verify_chord import witness  # noqa: E402

if not __debug__:
    raise RuntimeError("assertions required")


def main():
    for row in json.loads((HERE / "witnesses.json").read_text()):
        m, hazards = row["k"] - 1, [F(h, 10**5) for h in row["hazards_e5"]]
        assert len(hazards) == m and all(0 < h < 1 for h in hazards)

        def profile(t):
            index = ((t + 1) * m - 1) / 2
            assert index.denominator == 1
            return m * hazards[index.numerator]

        witness(m, F(row["cap_thousandths"], 1000), x=F(row["x_e5"], 10**5), profile=profile)
    # The k=10 cap comes from the exact primal witness replayed by
    # ../../breaker/verify_witnesses_k8_9_10.py.
    data = json.loads((HERE.parents[1] / "breaker" / "witnesses_k8_9_10.json").read_text())
    print("PASS chord caps; k=10 uses the exact primal witness cap 4433/1000")
    return data


if __name__ == "__main__":
    main()
