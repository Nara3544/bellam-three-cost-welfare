#!/usr/bin/env python3
"""Directed rational Taylor model for a box after eliminating the last hazard."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import prod
from random import Random

from verify_last_hazard_elimination import coefficients, derivative, poly

DIM = 7
PAIRS = list(combinations_with_replacement(range(DIM), 2))
PAIR = {p: k for k, p in enumerate(PAIRS)}
TRIPLES = [(i, j, k, PAIR[i, j], PAIR[i, k], PAIR[j, k])
           for i, j, k in combinations_with_replacement(range(DIM), 3)]


class Interval:
    """Closed interval of exact signed dyadic endpoints on a 2**-80 grid."""
    scale = 1 << 80

    def __init__(self, lo, hi=None, *, raw=False):
        if raw:
            self.lo, self.hi = lo, hi
        else:
            a = F(lo) * self.scale
            b = a if hi is None else F(hi) * self.scale
            self.lo = a.numerator // a.denominator
            self.hi = -((-b.numerator) // b.denominator)

    @classmethod
    def cast(cls, a):
        return a if isinstance(a, cls) else cls(a)

    @classmethod
    def grid(cls, a, b):
        return cls(a, b, raw=True)

    def __add__(self, a):
        b = self.cast(a)
        return self.grid(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __neg__(self):
        return self.grid(-self.hi, -self.lo)

    def __sub__(self, a):
        return self + -self.cast(a)

    def __rsub__(self, a):
        return self.cast(a) + -self

    def __mul__(self, a):
        b = self.cast(a)
        p = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return self.grid(min(p)//self.scale, -((-max(p))//self.scale))

    __rmul__ = __mul__

    def inv(self):
        assert self.lo > 0 or self.hi < 0
        s = self.scale**2
        return self.grid(s//self.hi, -((-s)//self.lo))

    def __truediv__(self, a):
        return self*self.cast(a).inv()

    def __rtruediv__(self, a):
        return self.cast(a)*self.inv()

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        if n == 0:
            return self.cast(1)
        if n == 1:
            return self
        if n == 2 and self.lo < 0 < self.hi:
            return self.grid(0, -((-max(-self.lo, self.hi)**2)//self.scale))
        h = self**(n//2)
        return h*h if n % 2 == 0 else h*h*self

    @property
    def left(self):
        return F(self.lo, self.scale)

    @property
    def right(self):
        return F(self.hi, self.scale)

    @property
    def mid(self):
        return F(self.lo+self.hi, 2*self.scale)

    @property
    def width(self):
        return F(self.hi-self.lo, self.scale)

    @property
    def mag(self):
        return F(max(abs(self.lo), abs(self.hi)), self.scale)

    def contains(self, a):
        return self.left <= a <= self.right


I = Interval
ZERO = I(0)


class Jet:
    """Outward enclosures of ordinary derivatives through degree three."""
    def __init__(self, val, grad=None, hess=None, third=None):
        self.v = I.cast(val)
        self.g = (ZERO,)*DIM if grad is None else tuple(I.cast(u) for u in grad)
        self.h = (ZERO,)*len(PAIRS) if hess is None else hess
        self.t = (ZERO,)*len(TRIPLES) if third is None else third

    @classmethod
    def cast(cls, a):
        return a if isinstance(a, cls) else cls(a)

    @classmethod
    def var(cls, a, j):
        return cls(a, [int(i == j) for i in range(DIM)])

    def __add__(self, a):
        b = self.cast(a)
        return self.cast_type(self.v+b.v,
                              tuple(u+v for u,v in zip(self.g,b.g)),
                              tuple(u+v for u,v in zip(self.h,b.h)),
                              tuple(u+v for u,v in zip(self.t,b.t)))

    __radd__ = __add__

    @staticmethod
    def cast_type(v, g, h, t):
        return Jet(v,g,h,t)

    def __neg__(self):
        return Jet(-self.v, tuple(-u for u in self.g),
                   tuple(-u for u in self.h), tuple(-u for u in self.t))

    def __sub__(self, a):
        return self + -self.cast(a)

    def __rsub__(self, a):
        return self.cast(a) + -self

    def __mul__(self, a):
        b = self.cast(a)
        u,v,U,V = self.g,b.g,self.h,b.h
        return Jet(
            self.v*b.v,
            tuple(p*b.v+self.v*q for p,q in zip(u,v)),
            tuple(U[l]*b.v+u[i]*v[j]+u[j]*v[i]+self.v*V[l]
                  for l,(i,j) in enumerate(PAIRS)),
            tuple(self.t[l]*b.v+U[ij]*v[k]+U[ik]*v[j]+U[jk]*v[i]
                  + u[i]*V[jk]+u[j]*V[ik]+u[k]*V[ij]+self.v*b.t[l]
                  for l,(i,j,k,ij,ik,jk) in enumerate(TRIPLES)))

    __rmul__ = __mul__

    def inv(self):
        a = self.v.inv()
        a2,a3,a4 = a*a,a*a*a,a*a*a*a
        u,U = self.g,self.h
        return Jet(
            a, tuple(-a2*g for g in u),
            tuple(2*a3*u[i]*u[j]-a2*k for (i,j),k in zip(PAIRS,U)),
            tuple(-a2*self.t[l]+2*a3*(U[ij]*u[k]+U[ik]*u[j]+U[jk]*u[i])
                  - 6*a4*u[i]*u[j]*u[k]
                  for l,(i,j,k,ij,ik,jk) in enumerate(TRIPLES)))

    def __truediv__(self, a):
        return self*self.cast(a).inv()

    def __rtruediv__(self, a):
        return self.cast(a)*self.inv()

    def __pow__(self, n):
        assert isinstance(n,int) and n >= 0
        if n == 0:
            return self.cast(1)
        if n == 1:
            return self
        h = self**(n//2)
        return h*h if n % 2 == 0 else h*h*self


def family(a, x, K):
    """Independent prefix and unit highest-root-branch calculation."""
    r = (1-x)/x
    sums = [sum(a[:j]) for j in range(len(a)+1)]
    gaps = [[prod(1-l for l in a[k+1:j]) for k in range(j)]
            for j in range(len(a)+1)]
    c = (1+r)/prod(1-j for j in a)
    U = 1+r+sums[-1]

    def unit(j, z, endpoint):
        inv = 1/(r+sums[j]+z)
        G,H = 1,inv
        for k in range(j-int(endpoint)):
            s = a[k]*(1-z)*gaps[j][k]
            g,h = unit(k,s,False)
            edge = (a[k]-s)*inv
            G += edge*g
            H += edge*h
        return G,H

    G0 = H0 = 0
    for j,aj in enumerate(a):
        g,h = unit(j,0,True)
        G0 += aj*g
        H0 += aj*h
    g,h = unit(len(a),0,True)
    C = c*(1+H0+h)
    ell = H0+U*h+K*g
    alpha = c*(1+H0)-U*H0-K*G0
    return alpha,C,ell,h


def evaluate(pt, t, K, as_jet=False):
    if as_jet:
        pt = tuple(Jet.var(x,j) for j,x in enumerate(pt))
    alpha,C,ell,h = family(pt[:-1],pt[-1],K)
    f = alpha+C*t/(1-t)-ell*t-h*t**2
    g = C/(1-t)**2-2*h*t-ell
    return f,g,C,h


def quadratic_floor(P, grad, c):
    """Compute true global quadratic minimum after exact LDL or fail."""
    n = len(grad)
    M = [list(row) for row in P]
    g = list(grad)
    for k in range(n):
        piv = M[k][k]
        if piv <= 0:
            return None
        c -= g[k]**2/(2*piv)
        for i in range(k+1,n):
            g[i] -= g[k]*M[i][k]/piv
            for j in range(k+1,n):
                M[i][j] -= M[i][k]*M[k][j]/piv
    return c


def certify(pt, widths, t, K):
    assert len(pt) == len(widths) == DIM and 0 < t < 1
    assert all(0 < p-w <= p+w < 1 for p,w in zip(pt,widths))
    box = tuple(I(p-w,p+w) for p,w in zip(pt,widths))
    f0,g0,_,_ = evaluate(pt,t,K,as_jet=True)
    fB,gB,CB,hB = evaluate(box,t,K,as_jet=True)
    # g(a,x) = F_b(a,x,t) approximated by a linear model with remainder.
    glin = [p.mid for p in g0.g]
    gstar = g0.v.mid
    gerr = g0.v.width/2
    gerr += sum(p.width*w/2 for p,w in zip(g0.g,widths))
    gerr += sum(p.mag*widths[i]*widths[j]/(2 if i==j else 1)
                for (i,j),p in zip(PAIRS,gB.h))
    gmag = abs(gstar)+sum(abs(p)*w for p,w in zip(glin,widths))

    # Bracket the minimizer from below using F_bb >= 2(C-h), then use
    # the sharper exact reciprocal tangent remainder on that bracket.
    curv = (CB.v-hB.v).left
    assert curv > 0
    floor_b = max(F(0),t-(gmag+gerr)/(2*curv))
    mu = (CB.v/((1-t)**2*(1-floor_b))-hB.v).left
    assert mu > 0
    err = (2*gmag*gerr+gerr**2)/(4*mu)
    # Taylor cubic remainder for f(a,x)=F_K(a,x,t) on the projected box.
    for (i,j,k,*_),p in zip(TRIPLES,fB.t):
        multiplicity = 6 if i==k else 2 if i==j or j==k else 1
        err += p.mag*widths[i]*widths[j]*widths[k]/multiplicity
    # The pointwise projected lower bound is f-g^2/(4*mu).
    constant = f0.v.left-gstar**2/(4*mu)-err
    const_debit = sum(p.width*w/2 for p,w in zip(f0.g,widths))
    gradient = [p.mid-gstar*q/(2*mu) for p,q in zip(f0.g,glin)]
    H = [[F(0)]*DIM for _ in range(DIM)]
    for (i,j),p in zip(PAIRS,f0.h):
        H[i][j] = H[j][i] = p.mid-glin[i]*glin[j]/(2*mu)
        const_debit += p.width*widths[i]*widths[j]/(4 if i==j else 2)
    constant -= const_debit
    relaxed = quadratic_floor(H,gradient,constant)
    crude = constant-sum(abs(g)*w for g,w in zip(gradient,widths))
    for i in range(DIM):
        crude+=min(F(0),H[i][i])*widths[i]**2/2
        for j in range(i+1,DIM):
            crude-=abs(H[i][j])*widths[i]*widths[j]
    return crude if relaxed is None else max(crude,relaxed)


def anchor(pt,K):
    lo,hi = F(0),F(1)
    _,C,ell,h = family(pt[:-1],pt[-1],K)
    assert C-ell < 0
    for _ in range(20):
        mid = (lo+hi)/2
        if C/(1-mid)**2-2*h*mid-ell > 0:
            hi = mid
        else:
            lo = mid
    return (lo+hi)/2


def checks(K):
    rng=Random(44)
    for i in range(8):
        a=tuple(F(rng.randrange(20,100),1000) for j in range(6))
        x=F(rng.randrange(901,980),1000)
        b=F(rng.randrange(60,180),1000)
        f,g,_,_=evaluate(a+(x,),b,K)
        q=coefficients(a,(1-x)/x,K)
        assert f*(1-b)==poly(q,b)
        assert g*(1-b)-f==derivative(q,b)
        if i == 0:
            ad_f,ad_g,_,_=evaluate(a+(x,),b,K,as_jet=True)
            assert ad_f.v.contains(f) and ad_g.v.contains(g)
    print("PASS eight exact independent tree/residual value and derivative checks",
          flush=True)


K=F(204903,45097)
CENTER=tuple(F(i,10000) for i in (476,598,692,761,813,858,9167))
MIXED=tuple(F(i,10**8) for i in (4628405,5774758,6655780,7304271,7801693,8212345,91693281))


def run():
    checks(K)
    cases=[
        ("CENTER",CENTER,(F(1,1600),)*7,F(449,10**9),F(188343,2097152)),
        ("MIXED",MIXED,(F(1,1000),)*7,F(3439,10**8),F(205669,2097152)),
    ]
    for name,p,w,floor,t in cases:
        assert t==anchor(p,K)
        residual=certify(p,w,t,K)
        assert residual>floor, (name,residual)
        print(name,"certified residual >",floor,"for all b in (0,1)",flush=True)



def segment():
    """Certify a full sup-norm tube around the projected connecting segment."""
    eps = F(1,4000)
    n = 8
    rho = F(1,2*n)
    floor = F(149,10**8)
    min_floor = None
    for j in range(n):
        t0,t1 = F(j,n),F(j+1,n)
        mid = (t0+t1)/2
        center = tuple(a+(b-a)*mid for a,b in zip(CENTER,MIXED))
        widths = tuple(eps+abs(b-a)*rho for a,b in zip(CENTER,MIXED))
        # Direct exact containment at each parameter endpoint. Every
        # component is affine so it remains inside throughout the interval.
        for t in (t0,t1):
            assert all(abs(a+(b-a)*t-c)+eps <= w
                       for a,b,c,w in zip(CENTER,MIXED,center,widths))
        result=certify(center,widths,anchor(center,K),K)
        assert result>floor,(j,result)
        min_floor=result if min_floor is None else min(min_floor,result)
    assert min_floor>floor
    print("SEGMENT 8 overlapping projected boxes, radius",eps,
          "and residual >",floor,"for all b in (0,1)",flush=True)


if __name__=="__main__":
    run()
    segment()
