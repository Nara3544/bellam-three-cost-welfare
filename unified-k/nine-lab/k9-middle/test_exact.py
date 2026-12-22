"""Exact rational tests of the cover's ingredients (standard library only).

The reference value is the literal threshold tree of local-sharp/NINE_LOCAL.md
section 1, evaluated with Fraction; it shares no formula with the C++ engine.
    D_K(z) = (B - K L) / (q x),   x = 1/(1+r).
These are regression tests of an implementation, not part of the coverage proof.

usage: python3 -B test_exact.py CHECKER_BINARY [--leaves]
"""
import random
import subprocess
import sys
from fractions import Fraction as F

S = 1 << 42
K = F(44814591370690667, 10**16)


def literal_D(a, r, cap=K):
    x = 1 / (1 + r)
    q = F(1)
    for v in a:
        q *= 1 - v
    M = 1 - q * (1 + x * sum(a))
    H = F(0)
    L = F(0)
    stack = [(8, F(1), F(1))]
    while stack:
        j, t, w = stack.pop()
        for i in range(j):
            sig = 1 - t
            for l in range(i + 1, j):
                sig *= 1 - a[l]
            ti = a[i] * sig
            g = a[i] * x * (1 - sig)
            E = 1 + x * (sum(a[:i], F(0)) - 1 + ti)
            child = w * g / E
            H += child
            L += q * w * g
            if child:
                stack.append((i, ti, child))
    return (1 + M * H - cap * L) / (q * x)


def run(binary, args, text):
    p = subprocess.run([binary, *args], input=text, capture_output=True, text=True)
    if p.returncode:
        raise SystemExit(f"hook failed {args}: {p.returncode} {p.stderr}")
    return p.stdout


def random_box(rng):
    """A box inside the region the cover visits, as grid integers."""
    valley = [.0407, .0505, .0583, .0642, .0688, .0724, .0756, .1, .0882]
    if rng.random() < .5:
        mid = [v * rng.uniform(.9, 1.1) for v in valley]
    else:
        mid = sorted(rng.uniform(.01, .24) for _ in range(8)) + [rng.uniform(.04, .2)]
    width = rng.choice([.04, .02, .01, .002, .0001])
    box = []
    for v in mid:
        lo = max(0, int((v - width * rng.random()) * S))
        box.append((lo, lo + max(1, int(width * S * rng.uniform(.3, 1)))))
    box[8] = (max(box[8][0], S // 50), max(box[8][1], S // 50 + 1))
    return box


def test_model(binary, rng, boxes=60, points=12):
    checked = skipped = 0
    tightest = None
    while checked < boxes * points:
        box = random_box(rng)
        p = subprocess.run([binary, "model"],
                           input=" ".join(f"{a} {b}" for a, b in box),
                           capture_output=True, text=True)
        if p.returncode:  # reciprocal remainder refused: the engine splits
            skipped += 1
            assert skipped < 1000
            continue
        lines = [list(map(int, s.split())) for s in p.stdout.split("\n") if s]
        mids = [(m, d) for m, d in lines[:9]]
        for (lo, hi), (m, d) in zip(box, mids):
            assert m - d <= lo and hi <= m + d
        va, vb, g = lines[9]
        d = lines[10:19]
        h = lines[19:64]
        for n in range(points):
            if n < points // 2:
                x = [F(rng.choice([-1, 1])) for _ in range(9)]
            else:
                x = [F(rng.randint(-1000, 1000), 1000) for _ in range(9)]
            z = [(m + dr * t) / F(S) for (m, dr), t in zip(mids, x)]
            low = F(va - g, S)
            high = F(vb + g, S)
            for t, (a, b) in zip(x, d):
                low += min(a * t, b * t) / S
                high += max(a * t, b * t) / S
            k = 0
            for i in range(9):
                for j in range(i, 9):
                    a, b = h[k]
                    k += 1
                    t = x[i] * x[j]
                    low += min(a * t, b * t) / S
                    high += max(a * t, b * t) / S
            value = literal_D(z[:8], z[8])
            assert low <= value <= high, (box, x, float(low), float(value), float(high))
            gap = min(value - low, high - value)
            tightest = gap if tightest is None else min(tightest, gap)
            checked += 1
    print(f"PASS model: {checked} exact points inside Taylor enclosures "
          f"({skipped} boxes refused by the reciprocal guard); min slack {float(tightest):.3g}")


def solve(H, b):
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(H)]
    for i in range(n):
        for j in range(i + 1, n):
            f = M[j][i] / M[i][i]
            M[j] = [u - f * v for u, v in zip(M[j], M[i])]
    x = [0.0] * n
    for i in reversed(range(n)):
        x[i] = (M[i][n] - sum(M[i][k] * x[k] for k in range(i + 1, n))) / M[i][i]
    return x


def test_poly(binary, rng, cases=150, points=300):
    """positive_poly (value exclusion) and the ellipsoid contraction."""
    proved = inside = empty = 0
    for case in range(cases):
        B = [[rng.gauss(0, 1) for _ in range(9)] for _ in range(9)]
        Q = [[sum(B[k][i] * B[k][j] for k in range(9)) / 9 + (.2 if i == j else 0)
              for j in range(9)] for i in range(9)]
        g = [rng.gauss(0, .5) for _ in range(9)]
        xs = solve(Q, [-v for v in g])
        v = -.5 * sum(a * b for a, b in zip(g, xs)) * 1.0
        v = -sum(g[i] * xs[i] for i in range(9)) \
            - .5 * sum(Q[i][j] * xs[i] * xs[j] for i in range(9) for j in range(9))
        v += rng.choice([-.5, -.05, -.005, .01, .3])
        wid = rng.choice([0, 1e-6, 1e-3])

        def iv(t):
            a = int(t * S)
            return (a - int(wid * S * rng.random()), a + int(wid * S * rng.random()))

        V = iv(v)
        G = int(rng.choice([0, 1e-4, 1e-2]) * S)
        D = [iv(t) for t in g]
        H = [iv(Q[i][j] / 2 if i == j else Q[i][j]) for i in range(9) for j in range(i, 9)]
        text = f"{V[0]} {V[1]} {G} " + " ".join(f"{a} {b}" for a, b in D + H)
        out = list(map(int, run(binary, ["poly"], text).split()))
        pos, nonempty, box = out[0], out[1], out[2:]
        proved += pos
        empty += not nonempty
        for n in range(points):
            scale = rng.choice([0, .01, .1, .4, 1])
            x = [max(-1.0, min(1.0, xs[i] + scale * rng.gauss(0, 1))) for i in range(9)]
            X = [int(t * 1024) for t in x]  # exact dyadic sample point
            # smallest value any admissible function can take here
            low = (V[0] - G) * 1024**2
            low += sum(min(a * t, b * t) for (a, b), t in zip(D, X)) * 1024
            k = 0
            for i in range(9):
                for j in range(i, 9):
                    a, b = H[k]
                    k += 1
                    t = X[i] * X[j]
                    low += min(a * t, b * t)
            if low <= 0:
                assert not pos, ("positive_poly false positive", case)
                assert nonempty, ("ellipsoid lost the whole set", case)
                for i in range(9):
                    assert box[2 * i] * 1024 <= X[i] * S <= box[2 * i + 1] * 1024, ("outside box", case, i)
                inside += 1
    assert inside > 1000 and proved > 5 and empty > 5
    print(f"PASS quadratic lemmas: {cases} models, {proved} proved positive, "
          f"{empty} emptied by the ellipsoid, {inside} sublevel points all inside the contracted box")


def test_leaves(binary, rng, lo, hi, sample, points=6):
    p = subprocess.run([binary, str(lo), str(hi), "--sample", str(sample)],
                       capture_output=True, text=True)
    assert p.returncode == 0, p.stdout[-300:]
    leaves = [list(map(int, s.split()[1:])) for s in p.stdout.split("\n") if s.startswith("LEAF")]
    least = None
    for leaf in leaves:
        box = list(zip(leaf[::2], leaf[1::2]))
        for n in range(points):
            z = [F(rng.choice(pair) if n < 3 else rng.randint(*pair), S) for pair in box]
            value = literal_D(z[:8], z[8])
            assert value > 0, ("excluded leaf has D<=0", leaf)
            least = value if least is None else min(least, value)
    print(f"PASS leaves a8 in [{lo},{hi}]/10^4: {len(leaves)} excluded leaves, "
          f"{len(leaves) * points} exact points all D>0 (min {float(least):.3g})")


def main():
    binary = sys.argv[1]
    rng = random.Random(9)
    test_model(binary, rng)
    test_poly(binary, rng)
    if "--leaves" in sys.argv:
        test_leaves(binary, rng, 900, 950, 100)
        test_leaves(binary, rng, 450, 700, 20)


if __name__ == "__main__":
    main()
