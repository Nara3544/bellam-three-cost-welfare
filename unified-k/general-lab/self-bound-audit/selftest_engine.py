"""Self-test of independent_engine.py against known exact benchmarks.

Benchmarks from canonical_k.py _self_test (k=3..7 staircase sellers, where the
exact canonical score equals 1).  Also cross-checks theta_thresholds against
brute-force missed_costs, and n_K monotonicity on a small set of sellers.
"""
import sys
from fractions import Fraction as Q
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))

from independent_engine import Seller, CanonicalEnv, missed_costs, theta_thresholds


def build_staircase(a_list, x):
    """Build a Seller from hazards and common profit x = Y_i."""
    m = len(a_list)
    P = [Q(1)]
    for ai in a_list:
        P.append(P[-1] * (1 - ai))
    q = P[-1]
    c = [Q(0)] + [1 - P[i] * x for i in range(1, m + 1)]
    F = [q / Pi for Pi in P]
    f = [F[0]] + [F[i] - F[i - 1] for i in range(1, m + 1)]
    return Seller(c, f), a_list, c, f


def staircase_K(s, a_list, c, f):
    """Compute K = B/L from the equal-profit staircase tree."""
    nodes = {}
    stack = [(Q(1), Q(1))]
    while stack:
        v, wt = stack.pop()
        nodes[v] = nodes.get(v, Q(0)) + wt
        for i in range(1, s.k):
            ci = c[i]
            if ci >= v:
                break
            ai = a_list[i - 1]
            t = ci - ai * (v - ci) / (1 - ai)
            eu = s.E(t)
            assert eu > 0
            stack.append((t, wt * f[i] * (v - ci) / eu))
    nw = sum(wt for v, wt in nodes.items() if v != 1)
    L = sum(wt * s.E(v) for v, wt in nodes.items() if v != 1)
    B = 1 + s.M * nw
    return B / L, len(nodes)


def test_theta_vs_bruteforce():
    import random
    rng = random.Random(12345)
    for k in (3, 4, 5):
        for _ in range(20):
            gaps = [rng.randint(1, 8) for _ in range(k)]
            tot = sum(gaps)
            c = [Q(0)]
            acc = 0
            for g in gaps[:-1]:
                acc += g
                c.append(Q(acc, tot))
            ms = [rng.randint(1, 10) for _ in range(k)]
            mt = sum(ms)
            f = [Q(m, mt) for m in ms]
            s = Seller(c, f)
            F = s.F
            for v in [Q(1)] + [c[i] for i in range(1, k)] + [
                Q(rng.randint(1, 20), 21) for _ in range(3)
            ]:
                if v <= c[0] or v > 1:
                    continue
                th = theta_thresholds(c, F, v)
                for idx, (ti, mi, ri) in enumerate(th):
                    i = idx + 1
                    if ri >= 0 and ti > 0:
                        eps = min(ti, v - ti) / 1000
                        if eps > 0:
                            assert missed_costs(c, F, v, ti - eps)[i] is True
                            assert missed_costs(c, F, v, ti)[i] is True
                            assert missed_costs(c, F, v, ti + eps)[i] is False
                    elif ri >= 0 and ti == 0:
                        assert missed_costs(c, F, v, Q(0))[i] is True
                        assert missed_costs(c, F, v, min(c[1], v) / 1000)[i] is False
                    else:
                        assert missed_costs(c, F, v, Q(0))[i] is False
    print("theta vs brute-force: PASS")


def test_staircase_benchmarks():
    benchmarks = [
        (3, [Q(1, 6), Q(1, 4)], Q(7, 8)),
        (5, [Q(n, 10**12) for n in (87341320220, 112671202115, 129072804143, 141769916827)],
         Q(901996502713, 10**12)),
        (6, [Q(n, 10**12) for n in (68649787158, 88102834782, 101393447721, 110949417010, 119018257556)],
         Q(908703919160, 10**12)),
        (7, [Q(n, 10**8) for n in (5630307, 7157420, 8265670, 9060784, 9686575, 10241737)],
         Q(91332648, 10**8)),
    ]
    for k, a_list, x in benchmarks:
        s, a_l, c, f = build_staircase(a_list, x)
        K, nb = staircase_K(s, a_l, c, f)
        env = CanonicalEnv(s, K)
        S_lo, S_hi, _ = env.score_interval(tol=Q(1, 10**12))
        assert S_lo == S_hi == 1, (
            f"k={k}: expected exact score 1, got [{float(S_lo)}, {float(S_hi)}]")
        print(f"k={k} staircase: PASS (K={float(K):.10f}, nodes={nb}, score exactly 1)")


def test_monotonicity_small():
    """n_K nondecreasing and child cutoffs < parent, on a few small sellers."""
    import random
    rng = random.Random(999)
    tested = 0
    for k in (3, 4):
        for _ in range(5):
            gaps = [rng.randint(1, 6) for _ in range(k)]
            tot = sum(gaps)
            c = [Q(0)]
            acc = 0
            for g in gaps[:-1]:
                acc += g
                c.append(Q(acc, tot))
            ms = [rng.randint(1, 8) for _ in range(k)]
            mt = sum(ms)
            f = [Q(m, mt) for m in ms]
            s = Seller(c, f)
            K = Q(rng.choice([2, 3, 5]), 1)
            env = CanonicalEnv(s, K)
            prev_hi = Q(0)
            for step in range(1, 11):
                v = s.c[-1] * Q(step, 10)
                lo, hi = env.n_interval(v, tol=Q(1, 10**10), max_splits=60)
                assert lo >= prev_hi - Q(1, 10**10), (
                    f"n_K decreased: prev_hi={float(prev_hi)} > lo={float(lo)} at v={float(v)}")
                prev_hi = hi
            for v in [Q(1)] + [s.c[i] for i in range(1, k)]:
                if v <= s.c[1]:
                    continue
                for (ti, mi, ri) in s.theta_at(v):
                    if ri >= 0 and ti > 0:
                        assert ti < v, f"theta={ti} >= v={v}"
            tested += 1
    print(f"monotonicity and child < parent: PASS ({tested} sellers)")


if __name__ == "__main__":
    test_theta_vs_bruteforce()
    test_staircase_benchmarks()
    test_monotonicity_small()
    print("ALL SELF-TESTS PASS")
