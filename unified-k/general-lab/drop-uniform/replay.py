#!/usr/bin/env python3
"""Standalone replay for general-lab/drop-uniform/README.md (count-free first
drop exclusion at cap 448146/100000 with inv7 removed entirely).

Strict constraints (same convention as unified-k/verify_unified.py and
general-lab/drop/replay.py):
- ONLY Python 3 standard library.
- ZERO imports from prover, breaker, wave3, or any repo module.
- ZERO floats in all arithmetic checks (no float literals, no float() calls).
- Assertions always enabled (refuses to run under -O).

Parts:
  1. Source integrity: SHA-256, inv7/powp fully removed, cap initializer
     448146/100000 present, original eight-lab source untouched (still has
     inv7 at its definition and exactly three call sites).
  2. Exact rational odds-cap chain: for every k >= 9,
     kappa_k < U9new/(1-U9new) < Kw9 < 448146/100000 < K+ < 568/125 < 91/20,
     the exact gap Kw9 -> new cap, the k=8 exclusion (kappa_8 enclosure lies
     ABOVE the new cap), the k=10 witness below the 4.44 SPLIT_JOINT regime
     cap, and cover-box containment under the new cap.
  3. Count-free inverse-survival bounds: exact rational mirrors showing the
     degree-10 exponential lower bounds used in the source are sound lower
     bounds on 1/q at m=8 positive hazards (where inv7 was unsound), and that
     inv7 strictly exceeded them (the removal weakens tests; CE-3b).
  4. Transcript: parse TRANSCRIPT.md, verify every present slice index and
     outer-node count, and print the explicit missing-slice list.

Usage:
  python3 -B replay.py --archive-only     # checks 1-4, no compilation
  python3 -B replay.py --run              # additionally rebuilds and reruns
                                          # every present slice, one process
                                          # at a time (single core)
"""

from __future__ import annotations

import argparse
import json
import math
import re
import subprocess
import sys
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError("replay.py MUST run with assertions enabled (never -O)")

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(200000)

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[2]
SOURCE = HERE / "verify_order_split_drop_uniform.cpp"
TRANSCRIPT = HERE / "TRANSCRIPT.md"
ORIGINAL = (
    REPO_ROOT / "unified-k" / "eight-lab" / "order-split-witness-cap"
    / "verify_order_split_witness_cap.cpp"
)
WITNESS_JSON = REPO_ROOT / "unified-k" / "breaker" / "witnesses_k8_9_10.json"

SOURCE_SHA256 = "a3b3b14556ee66da3d5c3b4a656a6efd78907c9ff17adfc16aaee580dcd5e97f"

# Outer-node counts observed in the recorded run (TRANSCRIPT.md). All 30
# slices closed; see TRANSCRIPT.md "Provenance and wall-time caveat".
EXPECTED_COUNTS = {
    0: 6704043, 1: 820911, 2: 309179, 3: 159817, 4: 79783, 5: 104983,
    6: 127897, 7: 170335, 8: 267115, 9: 400573, 10: 274363, 11: 37825,
    12: 6497, 13: 2825, 14: 1369, 15: 1123, 16: 1013, 17: 769, 18: 459,
    19: 431, 20: 305, 21: 285, 22: 249, 23: 249, 24: 121, 25: 103, 26: 103,
    27: 95, 28: 91, 29: 91,
}
MISSING_SLICES = []


def fmt_q(x: Q, digits: int = 15) -> str:
    """Pure-integer decimal formatting of Fraction x (truncating toward 0)."""
    sign = "-" if x < 0 else ""
    ax = -x if x < 0 else x
    scale = 10**digits
    scaled = (ax.numerator * scale) // ax.denominator
    ip, fp = divmod(scaled, scale)
    return f"{sign}{ip}.{fp:0{digits}d}"


# =============================================================================
# Part 1: source integrity
# =============================================================================
def part1_source() -> None:
    print("=== Part 1: source integrity ===")
    data = SOURCE.read_bytes()
    actual = sha256(data).hexdigest()
    assert actual == SOURCE_SHA256, f"source SHA-256 mismatch: {actual}"
    text = data.decode("utf-8")
    assert "inv7" not in text and "inv8" not in text, "water-level bound still present"
    assert "powp" not in text, "inv7-only helper powp still present"
    assert "I(448146)/100000" in text, "new cap initializer missing"
    assert "454362" not in text, "old cap initializer still present"
    assert text.count("exp1(") == 4, "expected exactly the 4 count-free exp1 uses"
    print(f"  PASS source SHA-256 {actual[:16]}...; inv7/powp absent; cap 448146/100000 present")

    original = ORIGINAL.read_bytes().decode("utf-8")
    assert original.count("inv7(") == 4, "original must keep inv7 definition + 3 call sites"
    assert "I(454362)/100000" in original, "original cap initializer changed!"
    print("  PASS original eight-lab source untouched (inv7 definition + 3 call sites, cap K+)")


# =============================================================================
# Part 2: exact odds-cap chain
# =============================================================================
def part2_cap_chain() -> None:
    print("=== Part 2: exact odds-cap chain (zero floats) ===")
    K_new = Q(448146, 100000)
    K_plus = Q(454362, 100000)
    Kw9 = Q(44814591370690667, 10**16)
    # Improved nine-cost feasible upper witness (nine-lab/local-sharp), as pinned
    # in general-lab/drop/replay.py part 1.
    U9new = Q(
        8175668239069014854613409629559547932914478684938624341724290736013255,
        10**70,
    )
    wit = json.loads(WITNESS_JSON.read_text())["exact_verified_witnesses"]
    U9old = Q(wit["9"]["tau_upper_hi_str"])
    U10 = Q(wit["10"]["tau_upper_hi_str"])
    # 55-decimal eight-cost enclosure (eight-lab/order-split-witness-cap README §5)
    g8lo = Q(8196122808638203740766950262248028729147701039549613172, 10**55)

    # (a) the transfer chain for every k >= 9
    assert U9new < U9old
    assert U9new / (1 - U9new) < Kw9 < K_new < K_plus < Q(568, 125) < Q(91, 20)
    assert U9old / (1 - U9old) < K_new
    assert U10 / (1 - U10) < K_new
    print("  PASS (a) U9new/(1-U9new) < Kw9 < 448146/100000 < K+ < 568/125 < 91/20")
    print(f"       U9new/(1-U9new)={fmt_q(U9new / (1 - U9new))}")
    print(f"       Kw9={fmt_q(Kw9)}  K_new={fmt_q(K_new)}  K+={fmt_q(K_plus)}")
    print("       U9old/(1-U9old) and U10/(1-U10) also below K_new")

    # (b) exact gap between the nine-cost witness cap and the new initializer
    assert K_new - Kw9 == Q(8629309333, 10**16)
    print(f"  PASS (b) K_new - Kw9 = 8629309333/10^16 = {fmt_q(K_new - Kw9, 20)} > 0 exactly")

    # (c) k=8 is OUT of scope: the actual eight-cost odds exceed the new cap
    assert g8lo / (1 - g8lo) > K_new
    print(f"  PASS (c) kappa_8 enclosure low end {fmt_q(g8lo / (1 - g8lo))} > K_new:")
    print("       the new cap does NOT cover k=8; scope is k >= 9 only")

    # (d) the ten-cost witness sits below the 4.44 SPLIT_JOINT regime cap,
    # supporting the chamber constants at k = 10..12 (true odds, not cover cap)
    assert U10 / (1 - U10) < Q(444, 100)
    print(f"  PASS (d) U10/(1-U10)={fmt_q(U10 / (1 - U10))} < 4.44 (SPLIT_JOINT regime k=10..12)")

    # (e) cover-box containment under the new cap (exact rational checks)
    assert Q(1, 8) < 1 / (K_new + 1)              # A >= 1/(K+1) > 1/8
    assert K_new < 7                              # same bound, cap form
    assert 2 * K_new / Q(1, 8) < 128              # H <= 2K/A < 128 using A > 1/8
    e_lower = sum(Q(1, math.factorial(i)) for i in range(10))
    assert e_lower * e_lower > 1 + K_new          # ln(1+K) < 2 since 1+K < e^2
    print("  PASS (e) box containment: 1/(K+1) > 1/8, 2K/(1/8) < 128, ln(1+K) < 2 < box top 2")
    print("  CONCLUSION: for every k >= 9 (pinned k=9 witness + inherited strict")
    print("  decrease of gamma_k), kappa_k < 448146/100000; every cap use in the")
    print("  source is an upper-bound use, so the tightened initializer is sound.")


# =============================================================================
# Part 3: count-free inverse-survival bounds (exact mirrors)
# =============================================================================
def exp_taylor_lower(x: Q, deg: int) -> Q:
    """Degree-deg Taylor partial sum of exp(x); lower bound for x >= 0.

    Mirrors the source's exp1 (Horner form s=1; for i=deg..1: s=1+x*s/i).
    """
    assert x >= 0
    s = Q(1)
    for i in range(deg, 0, -1):
        s = 1 + x * s / i
    direct = sum(x**i / math.factorial(i) for i in range(deg + 1))
    assert s == direct
    return s


def inv_count_mirror(m: int, A0: Q, u: Q, b: Q = Q(0)) -> Q:
    """Exact rational mirror of the REMOVED inv7 (generalized to m coordinates).

    Used only to document what was removed: unsound at m=8 (CE-1) and strictly
    above the count-free exponential bound (CE-3b, load-bearing).
    """
    if b > u:
        u, b = b, u
    t0 = A0 / m
    if u > t0:
        t1 = max(Q(0), A0 - u) / (m - 1)
        if b > t1:
            t2 = max(Q(0), A0 - u - b) / (m - 2)
            return Q(1) / ((1 - u) * (1 - b) * (1 - t2) ** (m - 2))
        return Q(1) / ((1 - u) * (1 - t1) ** (m - 1))
    return Q(1) / (1 - t0) ** m


def part3_count_free() -> None:
    print("=== Part 3: count-free exp bounds vs removed inv7 (exact) ===")
    # (a) one floor, m=8 hazards: source t = exp1(A.l-u.l)/(1-u.l) at A0=4/5, u=0.
    A0 = Q(4, 5)
    t_exp = exp_taylor_lower(A0, 10)
    true8 = Q(10, 9) ** 8          # explicit 8-vector a_i = 1/10, sum 4/5
    inv7 = inv_count_mirror(7, A0, Q(0))
    assert inv7 == Q(35, 31) ** 7
    assert t_exp <= true8, "count-free bound must be a sound lower bound on 1/q at m=8"
    assert true8 < inv7, "inv7 was unsound at m=8 (CE-1)"
    assert inv7 > t_exp, "inv7 strictly exceeded the exp bound (CE-3b, load-bearing)"
    print(f"  PASS (a) exp Taylor10(4/5)={fmt_q(t_exp)} <= true 1/q=(10/9)^8={fmt_q(true8)}")
    print(f"       removed inv7=(35/31)^7={fmt_q(inv7)} > true 1/q (unsound at m=8)")
    print(f"       and inv7 > exp bound: removal strictly weakens these tests")

    # (b) two floors, mirroring source inv = exp1(A-u-b)/((1-u)(1-b)) at
    # (A,u,b) = (1, 1/2, 1/4) against the explicit 8-vector [1/2,1/4,1/24 x6].
    A0f, uf, bf = Q(1), Q(1, 2), Q(1, 4)
    vec = [uf, bf] + [Q(1, 24)] * 6
    assert sum(vec) == A0f
    true1q = Q(1)
    for ai in vec:
        true1q /= 1 - ai
    inv_exp = exp_taylor_lower(A0f - uf - bf, 10) / ((1 - uf) * (1 - bf))
    inv7f = inv_count_mirror(7, A0f, uf, bf)
    assert inv_exp <= true1q, "two-floor exp bound must be sound at m=8"
    assert true1q < inv7f, "floored inv7 also unsound at m=8 (CE-1b)"
    assert inv7f > inv_exp
    print(f"  PASS (b) two-floor exp bound {fmt_q(inv_exp)} <= true 1/q {fmt_q(true1q)}")
    print(f"       removed floored inv7 {fmt_q(inv7f)} > true 1/q (unsound) and > exp bound")

    # (c) the one-floor bound is monotone in the floor, justifying u.l / b.l use:
    # f(a) = exp(A-a)/(1-a) has derivative exp(A-a)*a/(1-a)^2 >= 0 for a in [0,1).
    # Checked exactly at two points instead of symbolically.
    f_lo = exp_taylor_lower(A0 - Q(1, 10), 10) / (1 - Q(1, 10))
    f_hi = exp_taylor_lower(A0 - Q(1, 5), 10) / (1 - Q(1, 5))
    assert f_lo <= f_hi
    print("  PASS (c) floor monotonicity spot-check: f(1/10) <= f(1/5) exactly")
    print("  CONCLUSION: with inv7 removed, every 1/q lower bound in the source is")
    print("  count-free (valid at any positive-hazard count m >= 1; two-floor forms")
    print("  need two distinct floored coordinates, guaranteed by j >= 2 since")
    print("  P >= .03(1+r) > 0).")


# =============================================================================
# Part 4: transcript
# =============================================================================
def parse_transcript() -> dict:
    text = TRANSCRIPT.read_bytes().decode("utf-8")
    pairs = [
        (int(j), int(n))
        for j, n in re.findall(r"^PASS (0|[1-9][0-9]*) ([1-9][0-9]*)$", text, flags=re.MULTILINE)
    ]
    counts = {}
    for j, n in pairs:
        assert j not in counts, f"duplicate slice {j} in transcript"
        assert 0 <= j < 30, f"slice index {j} out of range"
        counts[j] = n
    missing = sorted(set(range(30)) - set(counts))
    return counts, missing


def part4_transcript() -> tuple:
    print("=== Part 4: transcript ===")
    counts, missing = parse_transcript()
    for j, n in sorted(counts.items()):
        expected = EXPECTED_COUNTS.get(j)
        assert expected is not None, f"slice {j} present but not in EXPECTED_COUNTS"
        assert n == expected, f"slice {j}: expected {expected} nodes, transcript has {n}"
    assert missing == MISSING_SLICES, f"missing slices {missing} != recorded {MISSING_SLICES}"
    print(f"  PASS {len(counts)} slices present with matching counts; total {sum(counts.values())}")
    if missing:
        print(f"  MISSING slices (absent from this transcript only): {missing}")
    else:
        print("  all 30 slices present: closed cover")
    return counts, missing


# =============================================================================
def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive-only", action="store_true", help="no compilation or execution")
    parser.add_argument("--compiler", default="g++")
    parser.add_argument("--run", action="store_true", help="rebuild and rerun present slices, one at a time")
    args = parser.parse_args()

    part1_source()
    part2_cap_chain()
    part3_count_free()
    counts, missing = part4_transcript()

    if args.run:
        print("=== Part 5: rebuild and rerun (single core, one slice at a time) ===")
        with TemporaryDirectory() as tmp:
            binary = Path(tmp) / "drop_uniform"
            subprocess.run(
                [args.compiler, "-std=c++17", "-O3", "-fno-fast-math",
                 "-ffp-contract=off", str(SOURCE), "-o", str(binary)],
                check=True,
            )
            for j in sorted(counts):
                run = subprocess.run([str(binary), str(j)], text=True, capture_output=True)
                parsed = re.fullmatch(rf"PASS {j} ([1-9][0-9]*)\n", run.stdout)
                assert run.returncode == 0 and parsed is not None, (
                    f"slice {j}: exit {run.returncode}\n{run.stdout}\n{run.stderr}"
                )
                assert int(parsed.group(1)) == counts[j], (
                    f"slice {j}: expected {counts[j]}, got {parsed.group(1)}"
                )
                print(f"  {run.stdout.rstrip()}", flush=True)
        print(f"  RERUN OK: {len(counts)} slices reproduced exactly")
    elif not args.archive_only:
        print("(no --run and no --archive-only: checks only; pass --run to rerun slices)")

    print("=== ALL CHECKS PASS ===")
    if missing:
        print(f"Scope: {len(counts)}/30 slices in the historical transcript. Additional slices {missing}")
        print("are covered separately. Run complete.py for both full records.")


if __name__ == "__main__":
    main()
