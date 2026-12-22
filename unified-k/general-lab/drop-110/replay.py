#!/usr/bin/env python3
"""Standalone replay for general-lab/drop-110/README.md (count-free first-drop
cover at EXACT cap 4071/1000, scope k >= 110).

Conventions (same as unified-k/verify_unified.py and general-lab/drop/replay.py):
- ONLY Python 3 standard library, plus read-only imports of the wave3 chord
  witness modules (verify_chord, verify_cubic_chord) needed to replay the
  activation-bridge cap chain -- the same precedent as
  general-lab/activation-bridge/verify_activation_bridge.py.  Those files are
  pinned by SHA-256 below and are never modified.
- ZERO floats in all arithmetic checks EXCEPT the Part 2 binary64 mirror of
  the C++ cap initializer (explicitly labeled; Python floats are IEEE binary64
  round-to-nearest, and the C++ binary self-checks the same at startup).
- Assertions always enabled (refuses to run under -O).

Parts:
  1. Source integrity: SHA-256; drop-110 source equals the drop-uniform source
     with exactly two edits (header comment, cap initializer); drop-uniform and
     the original eight-lab sources untouched; inv7/inv8/powp absent.
  2. Cap value mirror: the binary64 value of (I(4071)/1000).h computed in
     Python and (with --run) cross-checked against a probe compiled from the
     source's own helper lines; exact rational bounds on that value.
  3. Exact odds-cap chain for every k >= 110: the 30 activation windows
     (table parsed from the pinned activation-bridge verifier), direction,
     cap fit, contiguity, chord-witness replay (linear work, exact), max window
     cap == 4071/1000 exactly, regime fits (< 4.36, < 91/20), positivity of all
     margins, and cover-box containment under the binary64 cap.
  4. Cap-use monotonicity inventory: every syntactic use of the cap variable
     in the source must match the audited upper-bound-use table (README §3);
     any edit to a cap use breaks this part.
  5. Count-freedom mirror: the retained degree-10 exponential lower bounds on
     1/q are sound at m = 109 positive hazards (the k = 110 first-drop count,
     m = k-1 inherited from eight-lab AUDIT.md), exact rationals.
  6. Transcript: parse TRANSCRIPT.md and logs/cover-summary.txt, cross-check,
     verify every slice count against the pinned record, missing-slice list.

Usage:
  python3 -B replay.py --archive-only   # parts 1-6, no compilation
  python3 -B replay.py --run            # additionally rebuilds, runs the cap
                                        # probe, and reruns every slice one
                                        # process at a time (single core)
"""

from __future__ import annotations

import argparse
import contextlib
import io
import math
import re
import struct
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
GENERAL = HERE.parent
UNIFIED = GENERAL.parent
REPO = UNIFIED.parent
SOURCE = HERE / "verify_order_split_drop_110.cpp"
TRANSCRIPT = HERE / "TRANSCRIPT.md"
SUMMARY = HERE / "logs" / "cover-summary.txt"
DROP_UNIFORM_SRC = GENERAL / "drop-uniform" / "verify_order_split_drop_uniform.cpp"
ORIGINAL = UNIFIED / "eight-lab" / "order-split-witness-cap" / "verify_order_split_witness_cap.cpp"
AB_PY = GENERAL / "activation-bridge" / "verify_activation_bridge.py"
TEAMB = UNIFIED / "wave3" / "teamB_localization"
FAMILY_MD = REPO / "continuous" / "global" / "FAMILY.md"

SOURCE_SHA256 = "c50862312c8a77d5bb141b3dc1083e92481b4d061b0817a523231a72b3df3bb2"
DROP_UNIFORM_SHA256 = "a3b3b14556ee66da3d5c3b4a656a6efd78907c9ff17adfc16aaee580dcd5e97f"
AB_PY_SHA256 = "00ddbfde8e4ee6dfe7cf477959134f549953c607677c60105e9a825e06a7f54d"
CHORD_SHA256 = "6954a3bb9e2b4258309cee198e60a246a07b91ad9169f4ec472253bb702caab4"
CUBIC_SHA256 = "870024dc0af264f285428e17634333604c4046f4e35f004f4a9de303ca157a3b"

OLD_HEADER = (
    "// Count-free drop variant, K <= 448146/100000. The seven-coordinate\n"
    "// water-level bound is removed entirely; only count-free exponential lower\n"
    "// bounds on 1/q remain, so the cover is sound at any positive-hazard count\n"
    "// given the odds cap. Each slice is an independent closed cover."
)
NEW_HEADER = (
    "// Count-free drop variant, K <= 4071/1000 (activation-bridge cap for k >= 110).\n"
    "// The seven-coordinate water-level bound is removed entirely; only count-free\n"
    "// exponential lower bounds on 1/q remain, so the cover is sound at any\n"
    "// positive-hazard count given the odds cap. Each slice is an independent\n"
    "// closed cover."
)
OLD_CAP = "I k=(I(448146)/100000).h"
NEW_CAP = "I k=(I(4071)/1000).h"

# Outer-node counts of the recorded full cover (TRANSCRIPT.md). All 30 slices
# present: closed cover, no missing slices.
EXPECTED_COUNTS = {
    0: 5141423, 1: 805779, 2: 293543, 3: 132225, 4: 37053, 5: 43081,
    6: 43797, 7: 33169, 8: 30053, 9: 18605, 10: 8359, 11: 4709, 12: 2897,
    13: 1321, 14: 1121, 15: 1021, 16: 955, 17: 459, 18: 427, 19: 311,
    20: 277, 21: 249, 22: 249, 23: 121, 24: 103, 25: 103, 26: 95, 27: 91,
    28: 91, 29: 91,
}
MISSING_SLICES: list = []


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
def part1_source() -> str:
    print("=== Part 1: source integrity ===")
    data = SOURCE.read_bytes()
    actual = sha256(data).hexdigest()
    assert actual == SOURCE_SHA256, f"source SHA-256 mismatch: {actual}"
    text = data.decode("utf-8")
    assert "inv7" not in text and "inv8" not in text, "water-level bound still present"
    assert "powp" not in text, "inv7-only helper powp still present"
    assert NEW_CAP in text, "new cap initializer missing"
    assert "448146" not in text, "old cap initializer still present"
    assert text.count("exp1(") == 4, "expected exactly the 4 count-free exp1 uses"

    du = DROP_UNIFORM_SRC.read_bytes()
    assert sha256(du).hexdigest() == DROP_UNIFORM_SHA256, "drop-uniform source changed!"
    du_text = du.decode("utf-8")
    assert du_text.count(OLD_CAP) == 1 and du_text.count(OLD_HEADER) == 1
    expected = du_text.replace(OLD_HEADER, NEW_HEADER).replace(OLD_CAP, NEW_CAP)
    assert expected == text, "drop-110 source is NOT drop-uniform + the two pinned edits"
    print(f"  PASS source SHA-256 {actual[:16]}...; equals drop-uniform source plus exactly")
    print("       two edits (header comment, cap initializer 448146/100000 -> 4071/1000);")
    print("       inv7/inv8/powp absent; drop-uniform source untouched")

    original = ORIGINAL.read_bytes().decode("utf-8")
    assert original.count("inv7(") == 4, "original must keep inv7 definition + 3 call sites"
    assert "I(454362)/100000" in original, "original cap initializer changed!"
    print("  PASS original eight-lab source untouched (inv7 definition + 3 call sites, cap K+)")
    return text


# =============================================================================
# Part 2: cap value mirror (IEEE binary64; the only floats in this file)
# =============================================================================
def cap_mirror() -> tuple:
    """Mirror the C++ initializer I k=(I(4071)/1000).h bit-for-bit.

    C++ semantics: operator/(I a, I b) = a * I(lo(1/b.h), hi(1/b.l)); with
    a = I(4071), b = I(1000) both nonnegative, operator* takes
    {lo(a.l*b.l), hi(a.h*b.h)}; .h keeps the high endpoint.  Hence
      k = hi(fl(4071 * hi(fl(1/1000))))
    where fl is binary64 round-to-nearest and hi/lo are nextafter steps.
    Python floats are the same IEEE binary64 arithmetic.
    """
    print("=== Part 2: cap value mirror (binary64; exact rational bounds) ===")
    r0 = 1 / 1000                      # fl(1/1000)
    r_hi = math.nextafter(r0, math.inf)  # hi(1/b.l)
    p = 4071.0 * r_hi                  # fl(a.h * b.h)
    k_float = math.nextafter(p, math.inf)  # hi(...)
    K_bin = Q(k_float)                 # exact rational value of the binary64 cap
    bits_py = struct.pack(">d", k_float).hex()
    K_exact = Q(4071, 1000)
    assert K_bin >= K_exact, "binary64 cap must upper-bound the exact rational 4071/1000"
    assert K_bin - K_exact < Q(1, 10**12), "binary64 cap unexpectedly far above 4071/1000"
    assert K_bin > 0
    assert K_bin < Q(436, 100), "cap must sit below the SPLIT_JOINT 4.36 regime"
    assert K_bin < Q(91, 20), "cap must sit below the 91/20 checker cap"
    assert K_bin < 7
    print(f"  cap binary64 = {k_float!r}  bits=0x{bits_py}")
    print(f"  exact value   = {fmt_q(K_bin, 20)}")
    print(f"  PASS K_bin >= 4071/1000 exactly (margin {fmt_q(K_bin - K_exact, 22)} > 0),")
    print(f"       K_bin < 4.36 (margin {fmt_q(Q(436,100) - K_bin, 6)}), < 91/20, < 7, > 0")
    return K_bin, bits_py, k_float


def cap_probe(source_text: str, tmp: Path, compiler: str, bits_py: str) -> None:
    """Compile a probe from the source's OWN helper lines and compare cap bits."""
    lines = source_text.splitlines(keepends=True)
    i0 = next(i for i, l in enumerate(lines) if l.startswith("inline uint64_t bits"))
    i1 = next(i for i, l in enumerate(lines) if l.startswith("I operator/(I a,I b)"))
    helpers = "".join(lines[i0 : i1 + 1])
    inc0 = next(i for i, l in enumerate(lines) if l.startswith("#include <cmath>"))
    inc1 = next(i for i, l in enumerate(lines) if l.startswith("using namespace std;"))
    includes = "".join(lines[inc0 : inc1 + 1])
    cap_line = next(l for l in lines if NEW_CAP in l)
    cap_expr = cap_line[cap_line.index("I(4071)/1000"): cap_line.index(").h")]
    assert cap_expr == "I(4071)/1000"
    probe = includes + "\n" + helpers + (
        "\nint main(){\n"
        f"  double k=({cap_expr}).h;\n"
        '  printf("%016llx\\n",(unsigned long long)bits(k));\n'
        '  printf("%.17g\\n",k);\n'
        "  return 0;\n}\n"
    )
    src = tmp / "cap_probe.cpp"
    src.write_text(probe)
    binary = tmp / "cap_probe"
    subprocess.run(
        [compiler, "-std=c++17", "-O3", "-fno-fast-math", "-ffp-contract=off",
         str(src), "-o", str(binary)],
        check=True, capture_output=True,
    )
    out = subprocess.run([str(binary)], text=True, capture_output=True, check=True).stdout.split()
    assert out[0] == bits_py, f"probe cap bits {out[0]} != python mirror {bits_py}"
    assert struct.pack(">d", float(out[1])).hex() == bits_py, "probe %.17g does not round-trip"
    print(f"  PASS cap probe compiled from the source's own helpers reproduces bits 0x{bits_py}")


# =============================================================================
# Part 3: exact odds-cap chain for every k >= 110 (zero floats)
# =============================================================================
WINDOW_RE = re.compile(
    r"\('([^']+)',\s*'([^']+)',\s*(\d+),\s*(\d+|None),\s*(\d+),"
    r"\s*F\((\d+),\s*(\d+)\),\s*F\((\d+),\s*(\d+)\),\s*'([^']+)'\)"
)


def part3_cap_chain(K_bin: Q) -> None:
    print("=== Part 3: exact odds-cap chain for k >= 110 (zero floats) ===")
    for path, pin in ((AB_PY, AB_PY_SHA256), (TEAMB / "verify_chord.py", CHORD_SHA256),
                      (TEAMB / "verify_cubic_chord.py", CUBIC_SHA256)):
        assert sha256(path.read_bytes()).hexdigest() == pin, f"pinned file changed: {path}"
    print("  PASS pinned cap-chain sources untouched (activation-bridge verifier,")
    print("       wave3 verify_chord.py, verify_cubic_chord.py)")

    sys.path.insert(0, str(TEAMB))
    from verify_chord import witness  # noqa: E402
    from verify_cubic_chord import profile as CUBIC  # noqa: E402

    # FAMILY bracket (continuous/global/FAMILY.md), exact decimals.
    text = FAMILY_MD.read_text()
    lo_m = re.search(r"0\.80150373513418632624438539988338877096144671240647", text)
    hi_m = re.search(r"0\.80150373513418632624438539988338877096144671240648", text)
    assert lo_m and hi_m, "FAMILY decimal bounds not found"

    def dec(s: str) -> Q:
        num, den = s.split(".")
        return Q(int(num + den), 10 ** len(den))

    fam_lo, fam_hi = dec(lo_m.group(0)), dec(hi_m.group(0))
    g0 = Q(8015037351341863, 10**16)      # scripts' lower base
    g_hi = Q(801504, 1000000)             # scripts' upper base
    assert g0 < fam_lo and fam_hi < g_hi, "FAMILY bracket inconsistency"
    A_lo = g0 / (1 - g0)
    A_hi = g_hi / (1 - g_hi)
    assert A_lo > Q(4037, 1000), "lower odds bound A_lo must exceed 4.037"
    print(f"  PASS FAMILY bracket; A_lo = g0/(1-g0) = {fmt_q(A_lo, 12)} > 4.037")

    # Window table parsed from the pinned activation-bridge verifier.
    rows = WINDOW_RE.findall(AB_PY.read_text())
    assert len(rows) == 30, f"expected 30 window rows, parsed {len(rows)}"
    print(f"  parsed {len(rows)} activation windows from the pinned verifier")
    print("  (activation-bridge prose says '31'; the table has 30 rows and the")
    print("   contiguity check below confirms they tile [110, inf) with no hole)")

    maxcap = Q(0)
    min_margin = None
    prev_hi = 109
    for label, script, k_lo_s, k_hi_s, m_s, dn, dd, cn, cd, variant in rows:
        k_lo, m = int(k_lo_s), int(m_s)
        k_hi = None if k_hi_s == "None" else int(k_hi_s)
        delta = Q(int(dn), int(dd))
        cap = Q(int(cn), int(cd))
        assert (TEAMB / script).exists(), script
        assert m + 1 == k_lo, (label, "witness m+1 != k_lo")
        assert k_lo == prev_hi + 1, (label, "coverage hole")
        prev_hi = k_hi if k_hi is not None else prev_hi
        assert A_lo + delta <= cap, (label, "A_lo+delta exceeds cap")
        assert A_hi + delta < cap, (label, "script cap assert fails")
        margin = cap - (A_lo + delta)
        assert margin > 0
        min_margin = margin if min_margin is None else min(min_margin, margin)
        maxcap = max(maxcap, cap)
        K = A_lo + delta
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            if variant == "cubic":
                witness(m, K, x=Q(93565, 100000), profile=CUBIC)
            else:
                witness(m, K)
        mm = re.search(r"PASS chord (\d+) excess in trillionths (\d+)", buf.getvalue())
        assert mm, (label, "unexpected witness output: " + buf.getvalue())
        assert int(mm.group(1)) == m + 1 and int(mm.group(2)) > 0, (label, "witness fail")
    print("  PASS all 30 windows: direction m+1=k_lo, contiguity from 110, cap fits,")
    print("       chord-witness replay with positive excess (linear work, exact)")
    assert maxcap == Q(4071, 1000), f"max window cap {maxcap} != 4071/1000"
    print(f"  PASS max window cap == 4071/1000 exactly; tightest cap margin")
    print(f"       cap-(A_lo+delta) = {fmt_q(min_margin, 22)} > 0")
    assert maxcap <= Q(436, 100) and maxcap <= Q(91, 20)
    print("  PASS every window cap <= 4.36 (SPLIT_JOINT regime (4.36,inf), k >= 13)")
    print("       and <= 91/20 (TOP_FLOOR / FULL_ORDER checker cap)")
    print("  CONCLUSION (conditional on cited theorems: chord-witness semantics")
    print("  CHORD_WITNESS/DIAGONAL_TELESCOPING, strict decrease of gamma_k ADJACENT):")
    print("  for every k >= 110, kappa_k < A_lo+delta_w <= cap_w <= 4071/1000 <= K_bin,")
    print("  so the binary64 cap upper-bounds the true odds at every k >= 110.")

    # Cover-box containment under the binary64 cap (exact rationals).
    A_lower = 1 / (K_bin + 1)
    assert Q(1, 8) < A_lower, "A >= 1/(K+1) must exceed the box bottom 1/8"
    assert 2 * K_bin * (K_bin + 1) < 128, "H <= 2K/A must stay below the box top 128"
    assert 16 * K_bin < 128
    e_lower = sum(Q(1, math.factorial(i)) for i in range(10))
    assert e_lower * e_lower > 1 + K_bin, "ln(1+K) < 2 since 1+K < e^2"
    assert K_bin < Q(91, 20), "r < 4 inherited from K <= 91/20"
    print("  PASS box containment: 1/(K+1) = " + fmt_q(A_lower, 12) + " > 1/8;")
    print("       H <= 2K(K+1) < " + fmt_q(2 * K_bin * (K_bin + 1), 6) + " < 128;")
    print("       ln(1+K) < 2 (1+K < e^2 via 10-term series); r < 4 from K < 91/20.")
    full_below = [j for j in range(30) if Q(1, 8) + Q(j + 1, 16) <= A_lower]
    print(f"  info: slices entirely below 1/(K+1) (a priori infeasible, still covered): {full_below}")


# =============================================================================
# Part 4: cap-use monotonicity inventory (syntactic; arguments in README §3)
# =============================================================================
# Expected stripped lines containing the cap variable k, with direction tags.
# tag U = upper-bound use (sound under any tightening that keeps k >= K > 0);
# tag D = definition; tag C = comment; tag F = frexp exponent (different variable).
EXPECTED_CAP_LINES = {
    "I k=(I(4071)/1000).h,R=r+u,t=(exp1(max(0.,(I(A.l)-u.l).l))/(1-I(u.l))).l;": "D",
    "if(d.l>=(k*r).h||u.l>(H*r).h||A.h<(H*r).l)return true;": "U",
    "if(kl.l>k.h)return true;": "U",  # occurs twice (line ~94 and in the 4-loop)
    "I G=((c+d*H)/k).l;": "U",
    "if(H.l>0)al=max(u.l,(c-1-r-(k*g-c)/H.l).l);": "U",
    "I th=((k*g+(1+r+A)*H)/((1+r)*(1+H))).h;": "U",
    "I dh=min((k*r).h,((k*g-1-r-al)/(1+H)).h);": "U",
    "dh=min(dh.h,((k*(1+eu)-R*t*(1+H)/(1-u))/(R/sq(r)+eu/R)).h);": "U",
    "if((R*(d/sq(r)+t*(1+H)/(1-u))+d*eu/R-k*(1+eu)).l>0)return true;": "U",
    "al=max(al.l,(c/(k+1)).l);": "U",
    "I dn=max((d/k).l,(sq(r)*(1/R-th*(1+H)/kl/(1-u)/(1+e))).l);": "U",
    "I du=min(r.h,((1+eu-R*t*(1+H)/(1-u)/k)/(R/sq(r)+eu/R)).h);": "U",
    "I Z=(1+H)*max((c/k).l,((1+r+al)/k+dn).l);": "U",
    "I B=(H+c/A)/k;": "U",
    "if(((1+r+amin+d+d*H)-k*g).l>0)return true;": "U",
    "if((cc+dd*H-k*gg).l>0)return true;": "U",
    "I zz=(1+H)*max((cc/k).l,((1+r+amin)/k+dn).l);": "U",
    "I required=dn*(1+H)/(1-b)+(ch*(1+H)/(1-b)-H)/k;": "U",
    "I req=dn*(1+H)/(1-b)+(ch*(1+H)/(1-b)-y*H)/k;": "U",
    "if((V*(H+cc/A)/k+(y-P)*n+h).l>1)return true;": "U",
    "I req1=dn*(1+H)/(1-I(B.l))+(ch*(1+H)/(1-I(B.l))-y*H)/k;": "U",
    "I dn1=max(dn.l,((ca-1-r-A)/k).l);": "U",
    "if((ca/k+dn1*H-gd).l>0)return true;": "U",
}
EXPECTED_OTHER_K_LINES = {
    "double f=frexp(Y,&k)*2.0;--k; // exact scaling of finite positive Y": "F",
    "if(!(1<=f&&f<2&&0<=k&&k<=28))abort();": "F",
    "return 2*z*s+k*L2+I(0,0x1p-42);": "F",
    "int k;": "F",
    "// g <= 1 - D*(H+C/A)/k - (1-P)*(1-du/D);": "C",
    "// At minimum cumulative P, slope with respect to g is >= H/k + (1-P-gap)*du/(D+gap)^2.": "C",
    "// Count-free drop variant, K <= 4071/1000 (activation-bridge cap for k >= 110).": "C",
}


def part4_inventory(source_text: str) -> None:
    print("=== Part 4: cap-use monotonicity inventory ===")
    expected_counts = {line: 1 for line in EXPECTED_OTHER_K_LINES}
    for line in EXPECTED_CAP_LINES:
        expected_counts[line] = expected_counts.get(line, 0) + 1
    expected_counts["if(kl.l>k.h)return true;"] = 2  # two occurrences in the source

    actual = {}
    for raw in source_text.splitlines():
        s = raw.strip()
        if re.search(r"\bk\b", s):
            actual[s] = actual.get(s, 0) + 1
    assert actual == expected_counts, (
        "cap-variable line inventory changed!\n"
        f"missing: {set(expected_counts) - set(actual)}\n"
        f"unexpected: {set(actual) - set(expected_counts)}"
    )
    n_cap = sum(expected_counts[line] for line in EXPECTED_CAP_LINES)
    print(f"  PASS inventory unchanged: {n_cap} cap-variable lines "
          f"(1 initializer + {n_cap - 1} uses, 'kl.l>k.h' twice), all tagged U (upper-bound use);")
    print("       4 frexp-exponent lines (different variable) and 3 comment lines as expected.")
    print("  Direction arguments and positivity side conditions: README section 3.")
    print("  Every use is an upper-bound use, so tightening 448146/100000 -> 4071/1000")
    print("  preserves soundness wherever 4071/1000 still upper-bounds the true odds")
    print("  (Part 3: every k >= 110). No use requires k <= K.")


# =============================================================================
# Part 5: count-freedom mirror at m = 109 (exact rationals)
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


def part5_count_free() -> None:
    print("=== Part 5: count-free exp bounds sound at m = 109 (exact) ===")
    # k = 110 first-drop setting: m = k-1 = 109 positive ranks remain
    # (inherited: eight-lab order-split-witness-cap AUDIT.md, "exactly seven
    # positive ranks remain" at k = 8).  Equal-coordinate vector summing to A0.
    m = 109
    A0 = Q(4, 5)
    a = A0 / m
    true1q = (1 / (1 - a)) ** m
    # one floor (source t = exp1(A-u)/(1-u) with floor at the top coordinate):
    b1 = exp_taylor_lower(A0 - a, 10) / (1 - a)
    assert b1 <= true1q, "one-floor exp bound must be a sound lower bound on 1/q"
    # two floors (source inv/invB = exp1(A-u-b)/((1-u)(1-b)), distinct coordinates):
    b2 = exp_taylor_lower(A0 - 2 * a, 10) / ((1 - a) ** 2)
    assert b2 <= true1q, "two-floor exp bound must be a sound lower bound on 1/q"
    print(f"  PASS m={m}: one-floor  {fmt_q(b1, 12)} <= true 1/q {fmt_q(true1q, 12)}")
    print(f"       two-floor {fmt_q(b2, 12)} <= true 1/q (distinct floored coordinates exist:")
    print("       m = 109 >= 2, and chamber P >= .03(1+r) > 0 forces j >= 2)")
    print("  CONCLUSION: with inv7 removed, every 1/q lower bound in the source is")
    print("  count-free and sound at the k >= 110 hazard counts (m = k-1 >= 109).")


# =============================================================================
# Part 6: transcript
# =============================================================================
def parse_pass_lines(text: str) -> dict:
    pairs = [
        (int(j), int(n))
        for j, n in re.findall(r"^PASS (0|[1-9][0-9]*) ([1-9][0-9]*)$", text, flags=re.MULTILINE)
    ]
    counts = {}
    for j, n in pairs:
        assert j not in counts, f"duplicate slice {j}"
        assert 0 <= j < 30, f"slice index {j} out of range"
        counts[j] = n
    return counts


def part6_transcript() -> dict:
    print("=== Part 6: transcript ===")
    t_counts = parse_pass_lines(TRANSCRIPT.read_text())
    s_counts = parse_pass_lines(SUMMARY.read_text())
    assert t_counts == s_counts, "TRANSCRIPT.md and logs/cover-summary.txt disagree"
    for j, n in sorted(t_counts.items()):
        assert EXPECTED_COUNTS.get(j) == n, f"slice {j}: expected {EXPECTED_COUNTS.get(j)}, got {n}"
    assert set(t_counts) == set(EXPECTED_COUNTS), "slice set differs from pinned record"
    missing = sorted(set(range(30)) - set(t_counts))
    assert missing == MISSING_SLICES, f"missing {missing} != recorded {MISSING_SLICES}"
    print(f"  PASS all {len(t_counts)} slices present in TRANSCRIPT.md and cover-summary.txt,")
    print(f"       counts match the pinned record; total {sum(t_counts.values())} outer nodes")
    if missing:
        print(f"  MISSING slices (cover NOT closed): {missing}")
    else:
        print("  no missing slices: CLOSED cover (all 30 slices PASS)")
    return t_counts


# =============================================================================
def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive-only", action="store_true", help="no compilation or execution")
    parser.add_argument("--compiler", default="g++")
    parser.add_argument("--run", action="store_true", help="rebuild, probe, rerun slices one at a time")
    args = parser.parse_args()

    source_text = part1_source()
    K_bin, bits_py, k_float = cap_mirror()
    part3_cap_chain(K_bin)
    part4_inventory(source_text)
    part5_count_free()
    counts = part6_transcript()

    if args.run:
        print("=== Part 7: rebuild, cap probe, rerun (single core, one slice at a time) ===")
        with TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            cap_probe(source_text, tmp, args.compiler, bits_py)
            binary = tmp / "drop110"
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
        print(f"  RERUN OK: {len(counts)} slices reproduced exactly from a fresh build")
    elif not args.archive_only:
        print("(no --run and no --archive-only: checks only; pass --run to rerun slices)")

    print("=== ALL CHECKS PASS ===")
    missing = sorted(set(range(30)) - set(counts))
    if missing:
        print(f"Scope: {len(counts)}/30 slices certified; missing slices {missing} mean the")
        print("closed cover is NOT complete. See README 'Run record' and 'Blockers'.")
    else:
        print("Scope: all 30 slices certified at cap 4071/1000; the count-free first-drop")
        print("cover is CLOSED for every k >= 110 (conditional on the cited theorems).")


if __name__ == "__main__":
    main()
