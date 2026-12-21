#!/usr/bin/env python3
"""Exact identity replay for fixed-survival deformations below 1 or 2 higher ranks."""
from fractions import Fraction as Q
from random import Random
from functools import cache


class J:
    __slots__ = ('x', 'd')

    def __init__(self, x=0, d=0):
        if isinstance(x, J):
            self.x, self.d = x.x, x.d
        else:
            self.x, self.d = Q(x), Q(d)

    def __add__(self, rhs):
        rhs = J(rhs)
        return J(self.x + rhs.x, self.d + rhs.d)

    __radd__ = __add__

    def __neg__(self):
        return J(-self.x, -self.d)

    def __sub__(self, rhs):
        return self + -J(rhs)

    def __rsub__(self, lhs):
        return J(lhs) + -self

    def __mul__(self, rhs):
        rhs = J(rhs)
        return J(self.x * rhs.x, self.d * rhs.x + self.x * rhs.d)

    __rmul__ = __mul__

    def __truediv__(self, rhs):
        rhs = J(rhs)
        return J(self.x / rhs.x, (self.d * rhs.x - self.x * rhs.d) / rhs.x**2)

    def __rtruediv__(self, lhs):
        return J(lhs) / self


def literal(a, r):
    """Normalizing denominators via P-products and literal descending paths."""
    p, P = [J(0)], [J(1)]
    for x in a:
        p.append(p[-1] + x)
        P.append(P[-1] * (1 - x))

    G, H = J(0), J(0)

    def visit(h, w, last):
        nonlocal G, H
        for j in range(1, last + 1):
            g = a[j-1] * (1 - h / P[j])
            if g.x == 0:
                assert g.d == 0
                continue
            assert g.x > 0
            # b=p_j-g at the child, independent of the parent rank.
            hp = P[j-1] - a[j-1] * h / (1 - a[j-1])
            numerator = w * g
            weight = numerator / (r + p[j] - g)
            G += numerator
            H += weight
            visit(hp, weight, j - 1)

    visit(J(0), J(1), len(a))
    A = p[-1]
    C = (1 + r) / P[-1]
    d = C - 1 - r - A
    return C, d, H, G


class Prefix:
    def __init__(self, a, r, D):
        self.a, self.D = a, D
        self.e, self.P = [r], [Q(1)]
        for h in a:
            self.e.append(self.e[-1] + h)
            self.P.append(self.P[-1] * (1 - h))

    def branches(self, i):
        for j in range(1, i + 1):
            aj = self.a[j-1]
            yield j-1, aj, aj * self.P[i] / self.P[j]

    @cache
    def n(self, i, t):
        V = self.e[i] + t
        x = V - self.D
        for j, a, h in self.branches(i):
            s = h * (1 - t)
            x += (a - s) * self.n(j, s)
        return x / V

    @cache
    def d(self, i, t):
        V = self.e[i] + t
        x = 1 - self.n(i, t)
        for j, a, h in self.branches(i):
            s = h * (1 - t)
            x += h * (self.n(j, s) - (a - s) * self.d(j, s))
        return x / V

    @cache
    def diffs(self, i, l, r):
        e = self.e[i]
        Ql, Qr = e + l, e + r
        num = self.D
        coeff = Q(0)
        for j, a, h in self.branches(i):
            sl, sr = h * (1 - l), h * (1 - r)
            Sc, Ec = self.diffs(j, sl, sr)
            g1 = a - sr
            num += (h * (1 + e) - a) * self.n(j, sl) - Ql * h * g1 * Sc
            coeff += h**2 * (Sc + g1 * Ec)
        S = num / (Ql * Qr)
        return S, (S + coeff) / Qr

    def deflate(self, i, u):
        e = self.e[i]
        E = self.d(i, u)
        for j, a, h in self.branches(i):
            s0, su = h, h * (1-u)
            S, Echild = self.diffs(j, s0, su)
            E += h**2 * (S + (a-su) * Echild)
        return E / e


def verify(a, r, high):
    i = len(a) - high - 2
    u, v, w = a[i:i+3]
    g = v-u
    sig = (1-v)/(1-u)
    delta = g/(1-u)
    e = r + sum(a[:i])
    B = u+v-u*v
    L = e+u+v
    y = u*(1-v)
    T = u*v
    AA = [J(x) for x in a]
    AA[i] = J(u, 1)
    AA[i+1] = J(v, -sig)
    C, d, H, G = literal(AA, r)
    K = (C.x + d.x*H.x)/G.x
    assert C.d == 0 and d.d == -delta
    D = d.x / K
    P = Prefix(tuple(a[:i]), r, D)
    n = lambda x: P.n(i, x)
    nprime = lambda x: P.d(i, x)
    E = P.deflate(i, u)
    assert E == P.diffs(i, Q(0), u)[1]
    assert u*u*E == n(u) - n(Q(0)) - u*nprime(u)
    assert n(Q(0)) + v*nprime(u) - sig*n(u) == g*(nprime(u)+n(u)/(1-u))-u*u*E

    part = (1+n(y)-n(B))
    W = nprime(u) + (n(u)+H.x/K+w*(1-T/L)*part/L)/(1-u)
    answer = g * W - u*u*E + w*T*sig*nprime(y)/L
    if high == 2:
        z = a[-1]
        t = 1-w
        U, V = AA[i], AA[i+1]
        Y = U*(1-V)*t
        Jp = U+(1-U)*V*t
        Xp = U*(1-V*t)
        coeff = V*w*U*V*t/(e+U+V*t)
        def njet(x): return J(n(x.x), nprime(x.x)*x.d)
        M = (U-Y)*njet(Y)+V*w*njet(Jp)+coeff*(1+njet(Xp)-njet(Jp))
        high_den = e+U+V+w
        sb = 1-(1-B)*t
        X = (e+sb)*n(sb)
        correction = (high_den-e-sb+X+M)/high_den
        answer += z*correction.d

        # Test coefficient derivative formula (2), including cancellations.
        yy, jj, xx = Y.x,Jp.x,Xp.x
        Jdot = w
        ydot = t*sig
        xdot = w+t*sig
        cdot = w*t*((-sig*T+v*delta)/(e+u+v*t)
                  -v*T*(w+t*delta)/(e+u+v*t)**2)
        Md = ((1-ydot)*n(yy)+(u-yy)*nprime(yy)*ydot
            -sig*w*n(jj)+v*w*nprime(jj)*Jdot
            +cdot*(1+n(xx)-n(jj))
            +coeff.x*(nprime(xx)*xdot-nprime(jj)*Jdot))
        assert M.d == Md
        assert correction.d == (Md - delta*(correction.x-1))/high_den.x

    actual = (C+d*H-K*G).d
    assert answer == -actual / K
    return K


if __name__ == "__main__":
    count = [0,0]
    rng = Random(839810)
    for k in range(3,8):
        for sample in range(40):
            a = sorted(Q(rng.randrange(7,110), 1000) for _ in range(k))
            r = Q(rng.randrange(60,155),1000)
            for high in (1,2):
                if high + 2 <= k:
                    verify(a,r,high)
                    count[high-1]+=1
    print("PASS exact stationarity equations and divided differences", *count)

def compare_H(a, r):
    C,d,H,G=literal([J(x) for x in a],r)
    p=[Q(0)]
    P=[Q(1)]
    for x in a:
        p.append(p[-1]+x)
        P.append(P[-1]*(1-x))
    ub=low=Q(0)
    for j in range(len(a)):
        root=a[j]/(r+p[j])
        cap=prod=Q(1)
        for i in range(j-2,-1,-1):
            prod*=1-a[i+1]
            cap*=1+a[i]*(1-prod)/(r+p[i])
        low+=root
        ub+=root*cap
    gain=low+sum(a[j]*p[j] for j in range(len(a)))/(2*r)
    assert low<=H.x<=min(ub,gain,p[-1]/r)
    lo2=hi2=Q(0)
    for j,aj in enumerate(a):
        w=aj/(r+p[j]); sl=sh=Q(1)
        for k in range(j-1):
            s=a[k]*P[j]/P[k+1]
            branch=(a[k]-s)/(r+p[k]+s)
            tail=Q(1)
            for l in range(k):
                tail*=1+a[l]*(1-P[k+1]/P[l+1])/(r+p[l])
            sl+=branch
            sh+=branch*tail
        lo2+=w*sl
        hi2+=w*sh
    assert lo2<=H.x<=hi2
    return H.x,lo2,hi2,low,ub,gain,p[-1]/r
if __name__ == '__main__':
    rng=Random(16002)
    for _ in range(300):
        a=[Q(rng.randrange(10,251),1000) for _ in range(rng.randrange(2,8))]
        r=Q(rng.randrange(30,350),1000)
        compare_H(a,r)
    sample=[Q(x,1000) for x in [53,63,70,75,80,85,90]]
    print('PASS H bound 300; representative exact values rounded for diagnostics:',*map(float,compare_H(sample,Q(92,1000))))
