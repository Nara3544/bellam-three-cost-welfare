"""Compare the bound (3) with canonical scores of random finite sellers.

Scores come from the exact engine; the bound itself is evaluated in floating
point with tolerance 1e-9. This is a regression check, not a proof.
"""
import math
import random
import sys
from fractions import Fraction as F
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "breaker"))
import canonical_k as ck  # noqa: E402

TOL = 1e-9


def score(env, t):
    lo, hi = env.n_interval(t, tol=F(1, 10**9), max_splits=60)
    if hi - lo > F(1, 10**9):
        raise ArithmeticError("wide enclosure")
    return float(hi)


def draw(rng):
    k = rng.choice((4, 4, 5, 5, 6))
    low = min(rng.randint(1, 3), k - 2)
    a = [F(rng.randint(1, 25), 100) for _ in range(k - 1 - low)]
    b = rng.uniform(.03, .3)
    costs = sorted(rng.uniform(.2, 1) * b for _ in range(low - 1)) + [b]
    eta = rng.uniform(.01, .45)
    weights = [rng.random() + .02 for _ in range(low)]
    P = [F(1)]
    for x in a:
        P.append(P[-1] * (1 - x))
    q = P[-1]
    p = [F(int(1e4 * eta * x / sum(weights)), 10**4) for x in weights]
    c = [F(0)] + [F(int(x * 1e4), 10**4) for x in costs]
    mode, y = rng.random(), 1 - b
    for i in range(len(a)):
        yy = y
        if .3 <= mode < .65:
            yy = y * rng.uniform(.8, 1)
        elif mode >= .65:
            y *= rng.uniform(.93, 1)
            yy = y
        c.append(1 - P[i + 1] * F(int(yy * 1e4), 10**4))
    if any(y <= x for x, y in zip(c, c[1:])) or c[-1] >= 1 or min(p) <= 0:
        return None
    f = [(1 - sum(p)) * q] + [x * q for x in p]
    f += [q * a[i] / P[i + 1] for i in range(len(a))]
    return ck.ExactSeller.from_cf(c, f), F(rng.randint(30000, 60000), 10000)


def compare(seller, K):
    """Return slacks (scores, sum, low) and the false-shortcut slack."""
    m, T = seller.k - 1, float(K)
    if seller.M >= seller.f[0] * K:
        return None
    env = ck.ExactCanonicalEnv(seller, K)
    n = [score(env, t) if t > 0 else 0. for t, _, _ in seller.theta_at(F(1))]
    j = sum(x <= 1e-12 for x in n)
    if j in (0, m):
        return None
    c, f, cum = ([float(x) for x in v] for v in (seller.c, seller.f, seller.F))
    N, q = m - j, cum[j]
    profit = [(1 - c[j + i]) * cum[j + i] / q for i in range(1, N + 1)]
    Y = [max(profit[i:]) for i in range(N)]
    a = [f[j + i] / cum[j + i] for i in range(1, N + 1)]
    P = [1.]
    for x in a:
        P.append(P[-1] * (1 - x))
    w = sum(f[i] * c[i] for i in range(j + 1)) / q
    mean = w + sum(f[j + i] * (1 - P[i] * Y[i - 1]) for i in range(1, N + 1)) / q
    A = 1 - w / (1 - Y[0])
    ts = [T * A * c[i] / mean for i in range(1, j + 1)]

    def kappa(t):
        return j * (1 - t ** (-1 / j)) if t > 1 else 0.

    low_slack = min(T * kappa(t) - score(env, seller.c[i + 1])
                    for i, t in enumerate(ts))
    beta = [-math.inf] * N
    total = -math.inf
    for t in ts:
        row = []
        for i in range(N):
            U = 1 - P[i] * Y[i]
            D = 1 - Y[i] + sum(a[r] * Y[r] for r in range(i)) - w
            z = T * A * U / mean
            assert z >= t - TOL
            row.append((T * D - mean + T * w * (z - t) / t * kappa(t)) / (U - w))
        beta = [max(x, y) for x, y in zip(beta, row)]
        total = max(total, q * sum(a[i] * Y[i] * row[i] for i in range(N)))
    S = sum(f[i + 1] * (1 - c[i + 1]) * n[i] for i in range(m))
    return min(b - x for b, x in zip(beta, n[j:])), total - S, low_slack


def main():
    # Negative control: a child cutoff above the root cutoff of the same rank.
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    rng = random.Random(seed)
    checked, worst, larger_child = 0, [math.inf] * 3, 0
    pairs = {}
    while checked < 40:
        item = draw(rng)
        if item is None:
            continue
        seller, K = item
        root = seller.theta_at(F(1))
        larger_child += any(
            child[0] > root[r][0] for u, _, _ in root if u > 0
            for r, child in enumerate(seller.theta_at(u)))
        try:
            result = compare(seller, K)
        except ArithmeticError:
            continue
        if result is None:
            continue
        checked += 1
        pairs[seller.k] = pairs.get(seller.k, 0) + 1
        worst = [min(x, y) for x, y in zip(worst, result)]
        assert min(result) >= -TOL, (seller.c, seller.f, K, result)
    assert larger_child > 0
    print("PASS seed", seed, "sellers", checked, "by support size", dict(sorted(pairs.items())))
    print("least slack: scores %.3e, sum %.3e, low coefficients %.3e" % tuple(worst))
    print("sellers with a child cutoff above its rank's root cutoff:", larger_child)


if __name__ == "__main__":
    main()
