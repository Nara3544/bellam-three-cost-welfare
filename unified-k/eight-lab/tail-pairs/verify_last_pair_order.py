#!/usr/bin/env python3
"""Exact identity/derivative regression for LAST_PAIR_ORDER; not coverage."""
from dataclasses import dataclass
from fractions import Fraction as F
from math import prod
from random import Random


@dataclass(frozen=True)
class Dual:
    v: F
    d: F = F(0)

    @staticmethod
    def coerce(a):
        return a if isinstance(a, Dual) else Dual(F(a))

    def __add__(self, other):
        b = self.coerce(other)
        return Dual(self.v + b.v, self.d + b.d)

    __radd__ = __add__

    def __neg__(self):
        return Dual(-self.v, -self.d)

    def __sub__(self, other):
        return self + -self.coerce(other)

    def __rsub__(self, other):
        return self.coerce(other) + -self

    def __mul__(self, other):
        b = self.coerce(other)
        return Dual(self.v * b.v, self.v * b.d + self.d * b.v)

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = self.coerce(other)
        return Dual(self.v / b.v, (self.d * b.v - self.v * b.d) / b.v**2)

    def __rtruediv__(self, other):
        return self.coerce(other) / self


def full_tree(a, r):
    """Independent path expansion rooted at (rank=len(a), z=1, weight=1)."""
    p = [sum(a[:j]) for j in range(len(a))]
    gaps = [[prod(1 - k for k in a[i+1:j])
             for i in range(j)] for j in range(len(a)+1)]

    def visit(j, z, w):
        g = h = 0
        for i in range(j):
            s = (1 - z) * gaps[j][i]
            t = a[i] * s
            gain = w * (a[i] - t)
            weight = gain / (r + p[i] + t)
            G, H = visit(i, t, weight)
            g += gain + G
            h += weight + H
        return g, h

    return visit(len(a), 1, 1)


def normalized(a, r, K):
    q = prod(1 - k for k in a)
    d = (1+r)*(1/q - 1) - sum(a)
    return (1+r)/q, d/K


def raw_prefix(a, t, r, D):
    if not a:
        return 1 - D/(r+t)
    Q = r + sum(a) + t
    N = Q - D
    for j, aj in enumerate(a):
        s = aj * prod(1-ak for ak in a[j+1:]) * (1-t)
        N += (aj-s) * raw_prefix(a[:j], s, r, D)
    return N/Q


def own_odds(a, r, G, H):
    c, d = normalized(a, r, 1)
    return (c + d*H)/G


def check(a, r, K, same_pair=False, old=None):
    c, D = normalized(a, r, K)
    assert 0 < D <= r and 0 < K <= F(91, 20)
    i = len(a) - 2
    p = a[:i]
    u, v = a[-2:]
    g, h = full_tree(a, r) if old is None else old
    s = g - D*h
    assert s == sum(aj * raw_prefix(a[:j], F(0), r, D)
                    for j, aj in enumerate(a))
    n0 = raw_prefix(p, F(0), r, D)
    vu = raw_prefix(p, u, r, D)
    tail = u*n0 + v*vu
    assert s == sum(aj * raw_prefix(p[:j], F(0), r, D)
                    for j, aj in enumerate(p)) + tail

    if same_pair:
        assert u == v
        b = p + (Dual(u, F(1)), Dual(v, F(-1)))
        c_ad, D_ad = normalized(b, r, K)
        assert c_ad == Dual(c) and D_ad == Dual(D)
        g_ad, h_ad = full_tree(b, r)
        s_ad = g_ad - D_ad*h_ad
        nt = raw_prefix(p, Dual(u, F(1)), r, D)
        assert nt.v == vu and nt.d > 0
        assert s_ad.v == s and s_ad.d == u*nt.d - (vu-n0) < 0
        assert (-K*s_ad).d > 0
        return
    assert u > v
    b = p + (v, u)
    c1, D1 = normalized(b, r, K)
    assert (c1, D1) == (c, D)
    G1, H1 = full_tree(b, r)
    n_v = raw_prefix(p, v, r, D)
    assert (G1-D*H1)-s == u*(n_v-n0)-v*(vu-n0) > 0
    if c == K*s:
        assert own_odds(b, r, G1, H1) < K


def run():
    rng = Random(51021)
    fixed_checks = stationary_checks = own_checks = 0
    for m in range(2, 10):
        for _ in range(10):
            p = tuple(F(rng.randrange(2, 13), 100) for __ in range(m-2))
            u = F(rng.randrange(8, 14), 100)
            v = F(rng.randrange(2, 8), 100)
            r = F(rng.randrange(18, 35), 100)
            a = p + (u, v)
            check(a, r, F(91, 20))
            fixed_checks += 1
            check(p + (v, v), r, F(91, 20), same_pair=True)
            stationary_checks += 1

    p = tuple(F(j, 1000) for j in (48,60,69,76,81))
    r = F(91, 1000)
    for n in range(1, 5):
        a = p + (F(88+n, 1000), F(88-n, 1000))
        gh = full_tree(a, r)
        K = own_odds(a, r, *gh)
        check(a, r, K, old=gh)
        own_checks += 1
    print("PASS:", fixed_checks, "fixed-comparison swaps;",
          stationary_checks, "exact tie derivatives;",
          own_checks, "activated own-odds swaps")


if __name__ == "__main__":
    run()
