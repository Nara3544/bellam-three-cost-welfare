#!/usr/bin/env python3
"""Exact constant, provenance, source-diff, and coverage checks for single-nine."""
from fractions import Fraction as Q
from pathlib import Path
from math import comb, factorial
import difflib
import hashlib
import random

HERE = Path(__file__).resolve().parent
UNIFIED = HERE.parents[1]
PARENT = UNIFIED / "wave3" / "teamB_localization"
CAP = Q(448146, 100000)
N = 7


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def replace_once(text, old, new):
    require(text.count(old) == 1, "expected exactly one source fragment: " + old[:100])
    return text.replace(old, new, 1)


def rounding_header(method, directed):
    old = (
        f"// clang++ -std=c++17 -O3 -ffp-contract=off verify_{method}.cpp && ./a.out\n"
        "#include <cmath>\n"
        "#include <algorithm>\n"
        "#include <cstdio>\n"
        "#include <cstdlib>\n"
        "using namespace std;\n"
        "double lo(double x){return x-(fabs(x)*0x1p-51+0x1p-1000);}\n"
        "double hi(double x){return x+(fabs(x)*0x1p-51+0x1p-1000);}"
    )
    new = (
        f"// clang++ -std=c++17 -O3 -ffp-contract=off verify_{method}.cpp -o verify_{method} && ./verify_{method}\n"
        "// Add -DDIRECTED_REPLAY for one-ulp outward rounding.\n"
        "#include <cmath>\n"
        "#include <algorithm>\n"
        "#include <cstdio>\n"
        "#include <cstdlib>\n"
        "using namespace std;\n"
        "#ifdef DIRECTED_REPLAY\n"
        "double lo(double x){return nextafter(x,-INFINITY);}\n"
        "double hi(double x){return nextafter(x,INFINITY);}\n"
        "#else\n"
        "double lo(double x){return x-(fabs(x)*0x1p-51+0x1p-1000);}\n"
        "double hi(double x){return x+(fabs(x)*0x1p-51+0x1p-1000);}\n"
        "#endif"
    )
    return old, new


def diagnostic(method, dimension):
    old = (
        f' if(w<1e-6){{for(int j=0;j<{dimension};j++)printf("%.10f ",x[j].l);'
        'puts(" unresolved");exit(1);}'
    )
    new = (
        " if(w<1e-6){\n"
        '  printf("UNRESOLVED nodes=%lld split=%d scaled_width=%.17g\\n",n,i,w);\n'
        f'  for(int j=0;j<{dimension};j++)printf("x%d=[%.17g,%.17g] hex=[%a,%a]\\n",j,x[j].l,x[j].h,x[j].l,x[j].h);\n'
        "  exit(1);\n"
        " }"
    )
    return old, new


def expected_source(method):
    text = (PARENT / f"verify_{method}.cpp").read_text()
    old, new = rounding_header(method, True)
    text = replace_once(text, old, new)
    old_cap = "I(568)/125" if method == "weighted" else "I(91)/20"
    text = replace_once(text, f" I K={old_cap},Q=1-u", " I K=I(448146)/100000,Q=1-u")
    if method in ("shared", "weighted"):
        text = replace_once(text, " I N=6, L=", " I N=7, L=")
    if method == "weighted":
        text = replace_once(
            text,
            " I coeff=I(544)/3685, triple=I(20)/216;",
            " I coeff=I(92125)/571056, triple=I(35)/343;",
        )
    old, new = diagnostic(method, 4 if method == "strict" else 5)
    text = replace_once(text, old, new)
    return text


def check_source_diffs():
    for method in ("strict", "shared", "weighted"):
        path = HERE / f"verify_{method}.cpp"
        actual = path.read_text()
        expected = expected_source(method)
        if actual != expected:
            print("".join(difflib.unified_diff(
                expected.splitlines(True), actual.splitlines(True),
                fromfile="expected", tofile=str(path))))
            raise AssertionError(f"unapproved source change in {path.name}")
        parent_hash = hashlib.sha256((PARENT / path.name).read_bytes()).hexdigest()
        actual_hash = hashlib.sha256(path.read_bytes()).hexdigest()
        pins = {'verify_shared.cpp': ('ecbe656556a33d8bc7f30913c8328c3c26e0d75baa80f003efa9daf1e95781f2', '02f0f40e135a8627dbc2ac470f3794c9cb625d1b2da331181fc258497a17c2c5'), 'verify_strict.cpp': ('a5a24f2a9bab08bd9f38b89812602268441ad1d0b2f0927b7a7896ce0e1ae578', '299f165892f744ae5fccb563a7c8f6065e3e87330ebda759a62d491523f04465'), 'verify_weighted.cpp': ('005135d3c9c93d36059f58867bfbb49ae3e579a84e04bfc7e867df92982f7c50', '9a12e73dc30fc1f1f2dc5f997ef94dbf5876166aa1c40188a2231bb938702ba9')}
        require((parent_hash, actual_hash) == pins[path.name], "audited source hashes")
        print(f"SOURCE {method} parent={parent_hash} adapted={actual_hash}")
        for stale in ("I(91)/20", "I(568)/125", "N=6", "I(544)/3685", "I(20)/216"):
            require(stale not in actual, f"stale constant {stale} in {path.name}")
    strict = (HERE / "verify_strict.cpp").read_text()
    require(" I N=" not in strict, "STRICT_RECORD unexpectedly acquired a count constant")
    print("PASS source diffs: only approved cap, N, finite-gain, rounding, and diagnostic changes")


def check_cap():
    # Witness values pinned by general-lab/drop-nine/README.md.  The feasible
    # upper ratio and strict decrease give actual odds below CAP; this script
    # checks the arithmetic, not the underlying witness tree.
    u_old = Q(817566823906909671, 10**18)
    u_new = Q(8175668239069014854613409629559547932914478684938624341724290736013255, 10**70)
    k_w9 = Q(44814591370690667, 10**16)
    require(u_new < u_old, "witness ordering")
    require(u_new / (1 - u_new) < k_w9 < CAP, "nine-cost witness/cap chain")
    require(u_old / (1 - u_old) < CAP, "older witness also below cap")
    require(CAP - k_w9 == Q(8629309333, 10**16), "cap margin")
    require(Q(91, 20) - CAP == Q(3427, 50000), "strict cap delta")
    require(Q(568, 125) - CAP == Q(3127, 50000), "weighted cap delta")
    require(CAP / (1 + CAP) == Q(224073, 274073), "cap welfare transform")
    require(1 / (1 + CAP) == Q(50000, 274073) > Q(1, 8), "inverse cap transform")
    require(Q(13, 50) * CAP * Q(14, 25) == Q(20390643, 31250000) < 1, "strict uy margin")
    require(CAP * Q(9, 16) == Q(2016657, 800000) < 3, "yy box")
    require(CAP * CAP / (2 * Q(9, 40)) < 128, "H box")
    require(Q(9,40)**2/(2*CAP) == Q(375,66392) > Q(1,200), "lower c margin")
    print("PASS exact cap chain and cap-dependent box margins")


def check_finite_constants():
    require(N == 9 - 2 == 7, "one inactive rank at k=9 leaves seven suffix hazards")
    c = Q(0)
    expected = {
        3: Q(1, 16), 4: Q(4, 39), 5: Q(351, 2720),
        6: Q(544, 3685), 7: Q(92125, 571056),
    }
    for n in range(3, N + 1):
        h = Q(n - 2, 2 * (n - 1))
        require(h - c > 0, "positive c-recurrence denominator")
        c = h * h / (4 * (h - c))
        require(c == expected[n], f"c_{n} recurrence")
        require(c <= h / 2, "c_n induction bound")
    d = Q(comb(N, 3), N**3)
    require(c == Q(92125, 571056), "c_7 source constant")
    require(d == Q(35, 343) == Q(5, 49), "D_7 source constant")
    require(Q(N - 2, N - 1) == Q(5, 6), "alpha_7")
    require(Q(N - 1, 2 * N) == Q(3, 7), "first-level pair coefficient")
    require(Q(N - 2, 4 * N) == Q(5, 28), "second G coefficient")
    require(2 * N == 14, "rectangle correction denominator")

    # Exact rational falsification of the two finite-gain inputs U<=c_N S^2
    # and V<=D_N S^3, plus the Cauchy pair bound used by SHARED_RECORD.
    rng = random.Random(920247)
    trials = 0
    for _ in range(1500):
        m = rng.randint(1, N)
        a = [Q(rng.randint(0, 10000), 10000) for _ in range(m)]
        s = sum(a)
        if not s:
            continue
        p = Q(0)
        u = Q(0)
        v = Q(0)
        for i, ai in enumerate(a):
            preceding = a[:i]
            j = sum(preceding[x] * preceding[y] for x in range(i) for y in range(x + 1, i))
            if p:
                u += ai * j / p
                require(j <= Q(N - 2, 2 * (N - 1)) * p * p, "Cauchy pair bound")
            v += ai * j
            p += ai
        require(u <= c * s * s, "U<=c_7 S^2 falsification")
        require(v <= d * s**3, "V<=D_7 S^3 falsification")
        z = [Q(rng.randint(0, 10000), 10000) * ai for ai in a]
        az = sum(z)
        pair = sum(z[i] * sum(z[:i]) for i in range(m))
        require(pair <= Q(N - 1, 2 * N) * az * az, "weighted pair bound")
        trials += 1
    require(trials == 1500, "finite-gain random trial count")
    print(f"PASS c_7={c}, D_7={d}; exact finite-gain falsification trials={trials}")


def check_series_and_tie():
    # L is the alternating exponential series truncated after its positive
    # cubic term.  Every later ratio is at most t/(4N) on the outer t box.
    require(Q(9, 16) / (4 * N) == Q(9, 448) < 1, "L alternating-tail ratio")
    for t in (Q(7, 32), Q(45, 128), Q(13, 32), Q(9, 16)):
        L = t - t * t / (2 * N) + t**3 / (6 * N * N)
        require(t - L == t * t / (2 * N) - t**3 / (6 * N * N), "t-L identity")
        require(L > 0, "positive L on box endpoints")
    remainder = Q(9, 16)**11 / factorial(11) / (1 - Q(9, 16) / 12)
    require(remainder == Q(387420489, 8263049785062195200), "Taylor remainder value")
    require(remainder < Q(1, 10**9), "degree-ten exp padding")

    # On the central interval exp(-t/N) >= 1-t/N >= 211/224 > 9/10.
    floor = 1 - Q(13, 32) / N
    require(floor == Q(211, 224) > Q(9, 10), "central exponential floor")
    A = Q(9 * N, 20 * (N - 1))
    require(A == Q(21, 40), "completed-square quadratic coefficient")
    require(1 / (4 * A) == Q(5 * (N - 1), 9 * N) == Q(10, 21), "completed-square constant")
    print("PASS L tail, exp(t) padding, and N=7 central completed square")


def check_coverage():
    outer_lo, outer_hi = Q(7, 32), Q(9, 16)
    split_lo, split_hi = Q(45, 128), Q(13, 32)
    actual_lo, actual_hi = Q(9, 40), Q(14, 25)
    require(outer_lo < actual_lo < split_lo < split_hi < actual_hi < outer_hi, "t ordering")
    intervals = [(outer_lo, split_lo), (split_lo, split_hi), (split_hi, outer_hi)]
    require(intervals[0][1] == intervals[1][0] and intervals[1][1] == intervals[2][0], "t seams")
    require(outer_lo <= actual_lo and actual_hi <= outer_hi, "actual t subset")
    require(Q(1, 256) < Q(1, 200) < Q(3, 25) < Q(1, 8), "c box")
    require(Q(13, 50) < Q(17, 64), "u box")
    require(CAP * Q(9, 16) < 3, "yy upper box")
    print("PASS closed t-interval seams and conservative c/u/H/yy boxes")
    print("COVERAGE strict=[7/32,9/16]; shared=[7/32,45/128]+[13/32,9/16]; weighted=[45/128,13/32]")


def main():
    check_source_diffs()
    check_cap()
    check_finite_constants()
    check_series_and_tie()
    check_coverage()
    print("ALL CONSTANT CHECKS PASS")


if __name__ == "__main__":
    main()
