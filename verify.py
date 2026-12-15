#!/usr/bin/env python3
"""Exact Bernstein proof for the k=3 reserve bound.
Python >=3.9; no packages, floating point, SAT/SMT or optimization software.
The algorithm aborts on any unresolved box. Do not run with -O.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, factorial

if not __debug__:
    raise RuntimeError("assertions must be enabled")

class P(dict):
    """Four-variable integer polynomial, in the monomial basis."""
    def __init__(self, n):
        super().__init__({(0,0,0,0): n} if type(n) is int else n)
    def __add__(self, other):
        ans=P(self)
        for k,v in P(other).items():
            ans[k]=ans.get(k,0)+v
        return ans
    __radd__=__add__
    def __neg__(self): return P({k:-v for k,v in self.items()})
    def __sub__(self, other): return self + (-other)
    def __rsub__(self, other): return -self + other
    def __mul__(self, other):
        ans=P({})
        for k,u in self.items():
            for j,v in P(other).items():
                e=tuple(a+b for a,b in zip(k,j))
                ans[e]=ans.get(e,0)+u*v
        return ans
    __rmul__=__mul__

a,b,x,t=[P({tuple(int(i==j) for i in range(4)):1}) for j in range(4)]

def active(k):
    # k = 3 K. Return 3 G_K, with y = x t.
    p=(1-a)*(1-b)
    y=x*t
    m=1-p-p*(a*x+b*y)
    X=1-x
    D=1+a*x-y
    T=1-x+a*y
    E=1-x+a*x
    return ((3-k*p*(a*x+b*y))*X*D*T
            + 3*m*(a*x*D*T+b*y*X*E)
            - k*p*b*y*a*(x-y)*X*T)

def inactive():
    # In this polynomial x denotes V, and t denotes z.
    m=b*(1-(1-b)*x)+a*(1-b)*(1-x)*(1-(1-a)*t)
    return ((1-a)*(1-x)*(1-t)*(3*(1+a*t)-17*b*(1-b)*x*(1+2*a*t))
            + 3*m*b*x*(1-(1-a)*t))

def bern(poly, deg):
    # beta_i = sum_{j<=i} c_j prod_k(C(i_k,j_k)/C(n_k,j_k)).
    # Multiply all coefficients in the box by prod_k n_k!.
    res={i:0 for i in product(*(range(n+1) for n in deg))}
    for j,c in poly.items():
        if not c: continue
        assert j in res
        for i in product(*(range(v,n+1) for v,n in zip(j,deg))):
            term=c
            for h,v,n in zip(i,j,deg):
                term *= comb(h,v)*factorial(v)*factorial(n-v)
            res[i]+=term
    return res

def split(B, deg, axis):
    # de Casteljau at 1/2. Common positive multiplier 2^n on each child.
    n=deg[axis]
    left,right={},{}
    for i in B:
        if i[axis]: continue
        keys=[i[:axis]+(j,)+i[axis+1:] for j in range(n+1)]
        row=[B[k] for k in keys]
        for j in range(n+1):
            left[keys[j]]=row[0] << (n-j)
            right[keys[n-j]]=row[-1] << (n-j)
            row=[s+t for s,t in zip(row,row[1:])]
    return left,right

def falling(B):
    # The Bernstein coefficients of the derivative in t are a
    # common positive multiple of the forward coefficient differences.
    return all(v<=B[i[:3]+(i[3]-1,)] for i,v in B.items() if i[3])

def verify(Phi, deg, Psi=None):
    # Phi: k=17 polynomial. Psi, when provided: k=0 polynomial.
    count=Counter()
    def check(B,C,depth,top):
        if min(B.values())>=0:
            count["nonnegative"]+=1
            return
        if top and C is not None and falling(B) and falling(C):
            count["decreasing_to_diagonal"]+=1
            return
        assert depth<16, "box not certified"
        axis=depth%4
        L,R=split(B,deg,axis)
        U,V=split(C,deg,axis) if C is not None else (None,None)
        check(L,U,depth+1,top and axis!=3)
        check(R,V,depth+1,top)
    check(bern(Phi,deg),bern(Psi,deg) if Psi is not None else None,0,True)
    return dict(count)

def run():
    A,B,X=F(1,6),F(1,4),F(7,8)  # a,b,x on the diagonal, not original A,B
    p=(1-A)*(1-B)
    m=1-p-p*(A+B)*X
    K=(1+m*(A*X/(1-X)+B*X/(1-X+A*X)))/(p*X*(A+B))
    assert K==F(38653,6825) and K<F(17,3)
    case_i=verify(inactive(),(3,3,2,2))
    case_a=verify(active(17),(5,3,4,3),active(0))
    assert case_i=={"nonnegative":40}
    assert case_a=={"nonnegative":40,"decreasing_to_diagonal":9}
    print("Diagonal witness:", K, "loss", 1/(1+K))
    print("Inactive:",case_i)
    print("Active:",case_a)
    print("All boxes certified.")
if __name__ == "__main__":
    run()
