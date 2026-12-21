#!/usr/bin/env python3
"""Independent exact replay of the adjacent-merge comparisons.

Uses original seller labels rather than indexing the merged seller ranks.
Reserve probes cover all cells for each finite test law. These finite tests
are not the proof for general buyers or a certificate for an eight-cost value.
"""
from fractions import Fraction as Q
from random import Random


def cdf(cost, mass, price):
    return sum((w for c, w in zip(cost, mass) if c <= price), Q(0))


def direct_bid(cost, mass, value, reserve):
    # Exact objective on the admissible point R and the support prices.
    # Opt-out is the initial zero-profit choice with no traded labels.
    best = (Q(0), Q(0))
    accepted = frozenset()
    for price in {reserve, *(c for c in cost if c >= reserve)}:
        traded = frozenset(i for i, c in enumerate(cost) if c <= price)
        q = sum((mass[i] for i in traded), Q(0))
        candidate = (q * (value - price), -q)
        if candidate > best:
            best, accepted = candidate, traded
    return accepted


def raw_loss(cost, mass, value, traded):
    assert all(cost[i] <= value for i in traded)
    return sum((w * max(value - c, 0)
                for i, (c, w) in enumerate(zip(cost, mass)) if i not in traded), Q(0))


def benchmark(cost, mass, value):
    return sum((w * max(value, c) for c, w in zip(cost, mass)), Q(0))


def reserve_ends(cost, mass, value):
    # Between adjacent seller prices only the reserve bid varies with R.
    # All fixed bids and opt-out keep their payoff.
    support = sorted(set(cost))
    ends = {Q(0), value, *support}
    for idx in range(len(support) - 1):
        lo, hi = support[idx:idx + 2]
        q_reserve = cdf(cost, mass, lo)
        for price in support[idx + 1:]:
            x = value - (value - price) * cdf(cost, mass, price) / q_reserve
            if lo <= x <= hi:
                ends.add(x)
    return ends


def probes(ends):
    cuts = sorted(ends)
    return tuple(cuts) + tuple((a + b) / 2 for a, b in zip(cuts, cuts[1:])) + (cuts[-1] + 1,)


def compare_instance(cost, mass, j, values, weights, refined):
    a, b = cost[j - 1:j + 1]
    d = b - a
    p, y = sum(mass[:j]), mass[j]
    F = p + y
    eta = F * d / (mass[j - 1] + y if refined else y)
    assert eta >= d
    new_cost = cost[:j] + (a,) + cost[j + 1:]
    ends = {Q(0)}
    changed = []
    old_bench = new_bench = caps = Q(0)
    for v, w in zip(values, weights):
        u = v if refined and v <= a else max(v - eta, 0)
        h = v - u
        total = benchmark(cost, mass, v)
        changed_total = benchmark(new_cost, mass, u)
        assert changed_total <= total
        if refined:
            assert total - changed_total >= y * d
            keep_missed = h - y * min(d, h)
            possibly_new_trade = (1 - F) * h + min(y * max(v - b, 0), p * d) if u > 0 else Q(0)
            cap = max(keep_missed, possibly_new_trade) if v > a else Q(0)
            assert 0 <= cap <= (eta - y * d) * (v > a)
        else:
            cap = eta
        ends |= reserve_ends(cost, mass, v) | reserve_ends(new_cost, mass, u)
        old_bench += w * total
        new_bench += w * changed_total
        caps += w * cap
        changed.append((v, u, cap, w))
    assert old_bench > 0
    opt_old = opt_new = None
    count = 0
    for R in probes(ends):
        this_old = this_new = Q(0)
        for v, u, cap, w in changed:
            old_set = direct_bid(cost, mass, v, R)
            new_set = direct_bid(new_cost, mass, u, R)
            added = new_set - old_set
            assert added <= {j}
            if j in added:
                assert j - 1 in old_set and y * max(v - b, 0) <= p * d
            old_loss = raw_loss(cost, mass, v, old_set)
            new_loss = raw_loss(new_cost, mass, u, new_set)
            assert old_loss - new_loss <= cap
            if refined and v <= a:
                assert old_loss == new_loss
            this_old += w * old_loss
            this_new += w * new_loss
            count += 1
        opt_old = this_old if opt_old is None else min(opt_old, this_old)
        opt_new = this_new if opt_new is None else min(opt_new, this_new)
    assert opt_old <= opt_new + caps
    # Test the integrated signed-debit algebra using the attained best
    # reserve ratio of THIS reduced finite instance (not a lower bound
    # for the worst-case ratio of all shorter instances).
    g = 1 - opt_new / new_bench if new_bench > 0 else Q(1)
    rho = 1 - opt_old / old_bench
    assert (g - rho) * old_bench <= caps - (1 - g) * (old_bench - new_bench)
    if refined and g > rho:
        joint_mass = sum((w for v, w in zip(values, weights) if v > a), Q(0))
        assert joint_mass > 0
        coefficient = F / (mass[j - 1] + y) - y
        assert coefficient > 0 and d >= (g - rho) * old_bench / (joint_mass * coefficient)
        signed = joint_mass * coefficient - (1 - g) * y
        assert signed > 0 and d >= (g - rho) * old_bench / signed
    return count, new_bench == 0


def sharp_tie_check():
    cost = (Q(0), Q(1, 2), Q(3, 5))
    moved = (Q(0), Q(1, 2), Q(1, 2))
    mass = (Q(1, 2), Q(1, 4), Q(1, 4))
    R, v, u = Q(0), Q(6, 5), Q(1)
    # Both old and new games have exact ties between low and full
    # acceptance. The adverse action must accept only label 0.
    for c, t, hi in ((cost, v, cost[-1]), (moved, u, moved[-1])):
        assert mass[0] * t == t - hi
        assert direct_bid(c, mass, t, R) == {0}
    before = raw_loss(cost, mass, v, {0})
    after_adverse = raw_loss(moved, mass, u, {0})
    after_full = raw_loss(moved, mass, u, {0, 1, 2})
    assert before - after_adverse <= Q(1, 5) - Q(1, 40) < before - after_full


def zero_benchmark_check():
    cost = (Q(0), Q(7, 12))
    mass = (Q(2, 5), Q(3, 5))
    val, w = (Q(0), Q(1, 12), Q(5, 12)), (Q(1, 5), Q(3, 5), Q(1, 5))
    for refined in (False, True):
        _, is_zero = compare_instance(cost, mass, 1, val, w, refined)
        assert is_zero


def exact_floors():
    tau = Q(204903, 250000)
    epsilon = Q(231, 281) - tau
    D0 = (1 - tau)**2 / 4
    old = D0 * epsilon**2
    new = D0 * epsilon / (1 / (2 * epsilon) - epsilon)
    assert old == Q(60346079835981097041, 1233765625000000000000000000)
    assert new == Q(60346079835981097041, 616875394381487750000000000)
    assert 2 * old < new and Q(97, 10**9) < new < Q(98, 10**9)


def main():
    rng = Random(70619)
    counts = [0, 0]
    for n in range(2, 9):
        for i in range(4):
            minimum = Q(0) if i % 2 else Q(rng.randrange(1, 13), 19)
            c = [minimum]
            for _ in range(n - 1):
                c.append(c[-1] + Q(rng.randrange(1, 12), 17))
            c = tuple(c)
            raw = [rng.randrange(1, 24) for _ in c]
            f = tuple(Q(x, sum(raw)) for x in raw)
            for j in range(1, n):
                a, b = c[j - 1:j + 1]
                d = b - a
                old_shift = sum(f[:j + 1]) * d / f[j]
                new_shift = sum(f[:j + 1]) * d / (f[j - 1] + f[j])
                values = sorted({
                    Q(0), minimum, a, (a + b) / 2, b, b + Q(1, 59),
                    a + new_shift, b + old_shift, c[-1] + new_shift + Q(1, 31),
                    Q(10**3) + Q(j, n),
                })
                raw = [rng.randrange(1, 17) for _ in values]
                weights = tuple(Q(x, sum(raw)) for x in raw)
                for refined in (False, True):
                    cnt, _ = compare_instance(c, f, j, values, weights, refined)
                    counts[int(refined)] += cnt
    assert min(counts) > 20000
    sharp_tie_check()
    zero_benchmark_check()
    exact_floors()
    print("PASS independent monetary label comparisons; baseline, refined", *counts)
    print("PASS adverse tie seam, zero merged benchmark, and exact rational floors")


if __name__ == "__main__":
    main()
