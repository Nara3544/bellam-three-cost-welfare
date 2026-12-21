#!/usr/bin/env python3
"""Independent money-coordinate directional checks for the local isolator.

The primary all-box enclosure is in verify_local_sharp.py. This diagnostic
does not turn point samples into an interval or global proof.
"""
from fractions import Fraction as Q
from random import Random

import verify_local_sharp as cert


class T(tuple):
    """Exact coefficients of 1, t, t^2, with equality as Taylor tuples."""

    def __new__(cls, a, b=0, c=0):
        if isinstance(a, cls):
            return a
        return tuple.__new__(cls, (Q(a), Q(b), Q(c)))

    def __add__(self, other):
        return T(*(x + y for x, y in zip(self, T(other))))

    __radd__ = __add__

    def __neg__(self):
        return T(*(-x for x in self))

    def __sub__(self, other):
        return self + (-T(other))

    def __rsub__(self, other):
        return T(other) + (-self)

    def __mul__(self, other):
        a, b, c = self
        d, e, f = T(other)
        return T(a*d, a*e+b*d, a*f+b*e+c*d)

    __rmul__ = __mul__

    def __truediv__(self, other):
        a, b, c = self
        d, e, f = T(other)
        assert d
        u = a/d
        v = (b-u*e)/d
        return T(u, v, (c-u*f-v*e)/d)

    def __rtruediv__(self, other):
        return T(other)/self


def economics(z, direction):
    """Explicit money-unit costs, masses and node probabilities."""
    z = tuple(T(x, dx) for x, dx in zip(z, direction))
    a = z[:6] + ((z[6]-z[5])/(1-z[5]),)
    x = 1/(1+z[7])
    fprod = T(1)
    cum = []
    for aj in a:
        fprod *= 1-aj
        cum.append(fprod)
    q = fprod
    cost = (T(0),) + tuple(1-x*p for p in cum)
    mass = (q,) + tuple(q*aj/p for aj, p in zip(a, cum))
    assert sum(mass) == T(1)
    M = sum(f*c for f, c in zip(mass, cost))

    def gain(v):
        vals = [v-c for c in cost]
        for s in vals:
            if not s[0]:
                assert s == T(0), "unexpected change in a cost contact"
        return sum(f*s for f, s in zip(mass, vals) if s[0] > 0)

    W = T(0)
    L = T(0)
    n = 1

    def descend(v, w):
        nonlocal W, L, n
        for j, c in enumerate(cost[1:], start=1):
            if c[0] == v[0]:
                assert v == c
            if c[0] >= v[0]:
                continue
            g = w*mass[j]*(v-c)
            a_j = a[j-1]
            v2 = c - a_j/(1-a_j)*(v-c)
            assert 0 < v2[0] < c[0] < v[0]
            g2 = gain(v2)
            assert g2[0] > 0
            w2 = g/g2
            assert w2[0] > 0
            W += w2
            L += g
            n += 1
            descend(v2, w2)

    descend(T(1), T(1))
    return (1+M*W)/L, n


def chart(a, r):
    return tuple(a[:6]) + (a[5]+(1-a[5])*a[6], r)


def contains(iv, x):
    return Q(iv.a, cert.S) <= x <= Q(iv.b, cert.S)


def match(jet, z, direction):
    series, n = economics(z, direction)
    assert n == 65
    k, dk, kth = series
    gd = sum(g*d for g, d in zip(jet.g, direction))
    hd = sum(jet.h[i][j]*direction[i]*direction[j]
             for i in range(cert.N) for j in range(cert.N))
    assert contains(jet.v, k)
    assert contains(gd, dk)
    assert contains(hd, 2*kth)


def exact_claims():
    """Check published rational numerical claims, not display rounding."""
    radius = Q(1, 10**5)
    inner = Q(1, 10**58)
    outer, _, mu = cert.hessian_pd(radius)
    assert all(cert.A0[i][i] != 0 for i in range(cert.N))
    frob2 = sum(Q(a, 10**6)**2 for row in cert.A0 for a in row)
    m = Q(mu, cert.S)/frob2
    assert m >= Q(1547, 500)
    c, g = cert.objective(cert.CENTER, True)
    X, _ = cert.objective(cert.local_box(inner), True)
    P = []
    for row in cert.J0:
        interval_row = [cert.I.q(Q(k, 10**12))*g.v for k in row]
        point_row = [(iv.a + iv.b)//2 for iv in interval_row]
        P.append([cert.I(i, i) for i in point_row])
    rho = Q(cert.normalized(P, X), cert.S)
    eta = Q(max(i.mag for i in cert.mat_vec(P, c.g)), cert.S)
    assert 0 <= rho <= Q(3, 10**10)
    assert 0 <= eta <= Q(1, 10**62)
    assert eta+rho*inner < inner
    grad2 = sum(Q(gi.mag, cert.S)**2 for gi in c.g)
    lower = Q(c.v.a, cert.S)-grad2/(2*m)
    upper = Q(c.v.b, cert.S)
    assert lower > 0
    klo = 45436146362329279887110357413992489221035527794718926411
    flo = 8196122808638203740766950262248028729147701039549613172
    d = 10**55
    assert Q(klo, d) < lower <= upper < Q(klo+1, d)
    assert Q(flo, d) < lower/(1+lower) <= upper/(1+upper) < Q(flo+1, d)
    # Chart image of the *inner* cube lies strictly inside A2's expanded
    # 2^-18 box in old coordinates (a1,...,a7,x). This identifies the roots.
    z = cert.local_box(inner)
    old = z[:6] + ((z[6]-z[5])/(1-z[5]), 1/(1+z[-1]))
    A2lo = (12477, 15685, 18138, 19937, 21322, 22480, 23540, 240300)
    A2hi = (12482, 15690, 18143, 19942, 21327, 22485, 23545, 240305)
    for iv, lo, hi in zip(old, A2lo, A2hi):
        assert Q(lo, 2**18) < Q(iv.a, cert.S) <= Q(iv.b, cert.S) < Q(hi, 2**18)
    assert Q(81961228086382037407669502622480287291477010395496, 10**50) < Q(flo, d)
    assert Q(flo+1, d) < Q(81961228086382037407669502622480287291477010395497, 10**50)
    # An optimizer is unnecessary. The rounded rational witness is strictly
    # above the local point and below the documented witness upper endpoint.
    w = tuple(Q(i, 10**8) for i in
              (4760681, 5984306, 6920037, 7606151, 8134557, 8576518, 8980633, 91667995))
    K_w, n = economics(chart(w[:7], (1-w[-1])/w[-1]), (0,)*8)
    assert n == 65
    rho_w = K_w[0]/(1+K_w[0])
    assert Q(flo+1, d) < Q(819612280863820575, 10**18) < rho_w < Q(819612280863820576, 10**18)
    print("exact local claims and A2 overlap: PASS")
    return outer


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    outer = exact_claims()
    z = chart(tuple(Q(x, 1000) for x in (48, 60, 69, 76, 81, 86, 90)),
              Q(91, 1000))
    cert_at_point, _ = cert.objective(z, True)
    # Basis and pair sums determine the entire gradient and symmetric Hessian.
    directions = [tuple(int(k in support) for k in range(8))
                  for support in [(i,) for i in range(8)] +
                  [(i, j) for i in range(8) for j in range(i)]]
    for d in directions:
        match(cert_at_point, z, d)
    prng = Random(82245)
    count = len(directions)
    for _ in range(8):
        # Non-monotone physical hazards, well outside the certified local box.
        a = tuple(Q(prng.randrange(5, 88), 100) for _ in range(7))
        z = chart(a, Q(prng.randrange(3, 91), 100))
        jz, _ = cert.objective(z, True)
        match(jz, z, tuple(prng.randrange(-3, 4) for _ in range(8)))
        count += 1
    # Also probe the full outer-box enclosures at rational near-center corners.
    zround = tuple(Q(int(c*10**8), 10**8) for c in cert.CENTER)
    for _ in range(4):
        z = tuple(c + Q(prng.choice((-1, 1)), 2*10**5) for c in zround)
        assert all(abs(c-x) < Q(1, 10**5) for c, x in zip(cert.CENTER, z))
        match(outer, z, tuple(prng.randrange(-3, 4) for _ in range(8)))
        count += 1
    print("independent money-coordinate value/derivative comparisons:", count)


if __name__ == "__main__":
    main()
