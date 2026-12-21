#!/usr/bin/env python3
"""Exact replay for LAST_HAZARD_ELIMINATION; not a global certificate."""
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


def own_odds(a, r, G, H):
    c, d = normalized(a, r, 1)
    return (c + d*H)/G




def coefficients(a, r, K):
    """a = nonempty bottom prefix; b (omitted) is the final hazard."""
    A = sum(a)
    c = (1+r)/prod(1-j for j in a)
    U = 1+r+A
    G0, H0 = full_tree(a, r)
    # Unit top incoming gain, with no new hazard anywhere below this node.
    def unit(j, z):
        S = r + sum(a[:j]) + z
        G, H = F(1), 1/S
        for k in range(j):
            s = a[k] * (1-z) * prod(1-l for l in a[k+1:j])
            child_G, child_H = unit(k, s)
            edge = (a[k]-s)/S
            G += edge*child_G
            H += edge*child_H
        return G,H
    g,h=unit(len(a), F(0))
    C = c*(1 + H0 + h)
    ell = H0 + U*h + K*g
    alpha = c*(1+H0) - U*H0 - K*G0
    beta = C-ell-alpha
    gamma = ell-h
    assert C > h > 0 and gamma > 0
    return alpha,beta,gamma,h


def poly(co, b):
    a, beta, gamma, h = co
    return a + b*(beta+b*(gamma+b*h))


def derivative(co, b):
    a, beta, gamma, h = co
    return beta + b*(2*gamma+3*h*b)


def disc(co):
    a,b,c,d = co
    return b*b*c*c - 4*a*c*c*c - 4*d*b*b*b - 27*d*d*a*a + 18*d*c*b*a


def check_odds_gap(a,r,b0,bt):
    """Identity with the linear tangent retained; zero tangent at a minimum."""
    G0,H0=full_tree(a,r)
    G,H=full_tree(a+(b0,),r)
    K=own_odds(a+(b0,),r,G,H)
    alpha,beta,gamma,h=coefficients(a,r,K)
    C=beta+gamma+h+alpha
    Gt,Ht=full_tree(a+(bt,),r)
    T=derivative((alpha,beta,gamma,h),b0)/(1-b0)
    gap=own_odds(a+(bt,),r,Gt,Ht)-K
    assert Gt*gap == T*(bt-b0)+(bt-b0)**2*(C/((1-b0)**2*(1-bt))-h)


def check_point(a,r,K,bt, co=None):
    co=coefficients(a,r,K) if co is None else co
    G,H=full_tree(a+(bt,),r)
    C,D=normalized(a+(bt,),r,1)
    assert (1-bt)*(C+D*H-K*G) == poly(co,bt)
    Gs,Hs = full_tree(a+(Dual(bt,F(1)),),r)
    Cs,Ds = normalized(a+(Dual(bt,F(1)),),r,1)
    assert ((1-Dual(bt,F(1)))*(Cs+Ds*Hs-K*Gs)).d==derivative(co,bt)


def bracket(co):
    lo,hi=F(0),F(1)
    assert derivative(co,lo)<0<derivative(co,hi)
    for _ in range(24):
        mid=(lo+hi)/2
        if derivative(co,mid)>0: hi=mid
        else: lo=mid
    return lo,hi


def diagnose(co):
    a,b,c,d=co
    if a<=0:
        return None
    assert c>0 and d>0 and derivative(co,1)>0
    if b>=0:
        assert poly(co,F(1,10))>0
        return "monotone"
    lo,hi=bracket(co)
    s=disc(co)
    if s>0:
        assert min(poly(co,lo),poly(co,hi),poly(co,(lo+hi)/2))<0
        return "violation"
    if s<0:
        # Lower bound on the polynomial over [lo,hi] containing its minimum:
        # tangent of convex P at lo, with possibly negative slope.
        assert poly(co,lo)+(hi-lo)*derivative(co,lo)>0
        return "positive"
    # Ratio at the repeated root of a cubic; exactly no rounded square roots.
    bt=(9*d*a-b*c)/(2*(c*c-3*d*b))
    assert lo<=bt<=hi and poly(co,bt)==derivative(co,bt)==0
    return "contact"


def run():
    K=F(204903,45097)
    rng=Random(12024)
    count=0
    for m in range(1,8):
        for _ in range(8):
            a=tuple(F(rng.randrange(1,17),100) for j in range(m))
            bt=F(rng.randrange(5,50),100)
            r=F(rng.randrange(5,25),100)
            check_point(a,r,K,bt)
            check_odds_gap(a,r,bt,F(1,3))
            count+=1
    a=tuple(F(j,10000) for j in (476,598,692,761,813,858))
    x=F(9167,10000); r=(1-x)/x
    c=coefficients(a,r,K)
    assert diagnose(c)=="positive"
    near=(F(454361,100000),F(454362,100000))
    assert diagnose(coefficients(a,r,near[0]))=="positive"
    assert diagnose(coefficients(a,r,near[1]))=="violation"
    assert diagnose(coefficients(a,F(1),F(1,8)))=="monotone"
    # Synthetic exact type controls for the cubic theorem (not tree inputs).
    assert diagnose((F(1),F(-3),F(2),F(1)))=="positive"
    assert diagnose((F(1,100),F(-3),F(2),F(1)))=="violation"
    assert diagnose((F(3,4),F(-11,4),F(2),F(1)))=="contact"
    assert diagnose((F(1),F(0),F(2),F(1)))=="monotone"
    print("PASS:",count,"exact full-tree values, AD derivatives, and tangent identities; 4 tree signs and 4 cubic types")


if __name__ == "__main__":
    run()
