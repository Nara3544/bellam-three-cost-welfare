#!/usr/bin/env python3
"""Exact independent original-tree check for highest-two stationarity formula."""
from fractions import Fraction as F
from random import Random
from math import prod
from dataclasses import dataclass

@dataclass(frozen=True)
class J:
    v: F
    d: F=F(0)
    dd:F=F(0)

    @staticmethod
    def cast(a):
        return a if isinstance(a,J) else J(F(a))

    def __add__(self,a):
        b=self.cast(a)
        return J(self.v+b.v,self.d+b.d,self.dd+b.dd)

    __radd__=__add__

    def __neg__(self):
        return J(-self.v,-self.d,-self.dd)

    def __sub__(self,a):
        return self+-self.cast(a)

    def __rsub__(self,a):
        return self.cast(a)+-self

    def __mul__(self,a):
        b=self.cast(a)
        return J(self.v*b.v,
                 self.v*b.d+self.d*b.v,
                 self.v*b.dd+2*self.d*b.d+self.dd*b.v)

    __rmul__=__mul__

    def inv(self):
        assert self.v>0
        q=1/self.v
        return J(q,-q*q*self.d,2*q**3*self.d**2-q*q*self.dd)

    def __truediv__(self,a):
        return self*self.cast(a).inv()

    def __rtruediv__(self,a):
        return self.cast(a)*self.inv()

def full(a,r):
    """Independent literal path sum for the entire tree."""
    def walk(j,t,w):
        G=H=0
        for i in range(j):
            y=a[i]*prod(1-z for z in a[i+1:j])*(1-t)
            g=w*(a[i]-y)
            h=g/(r+sum(a[:i])+y)
            b,c=walk(i,y,h)
            G+=g+b
            H+=h+c
        return G,H
    return walk(len(a),1,1)

def unit(a,r,t,D):
    """Use power-tree sums directly, not a n/H derivative recurrence."""
    Q=r+sum(a)+t
    def walk(j,z,w):
        G=H=0
        for i in range(j):
            zz=a[i]*prod(1-x for x in a[i+1:j])*(1-z)
            g=w*(a[i]-zz)
            h=g/(r+sum(a[:i])+zz)
            b,c=walk(i,zz,h)
            G+=g+b
            H+=h+c
        return G,H
    G,H=walk(len(a),t,1/Q)
    return 1+G-D*(H+1/Q)


def recurrence(a,r,lo,hi,D):
    """Value, H coefficient, secant, negated repeated-right divided difference."""
    i=len(a)
    e=r+sum(a)
    Q0,Q1=e+lo,e+hi
    if not i:
        return (1-D/Q0,1-D/Q1,1/Q0,1/Q1,D/(Q0*Q1),D/(Q0*Q1**2))
    N0,N1,H0,H1=Q0-D,Q1-D,F(1),F(1)
    A,B,C=D,F(0),F(0)
    for j,aj in enumerate(a):
        h=aj*prod(1-x for x in a[j+1:])
        s0,s1=h*(1-lo),h*(1-hi)
        g0,g1=aj-s0,aj-s1
        n0,n1,k0,k1,Z,E=recurrence(a[:j],r,s0,s1,D)
        N0+=g0*n0
        N1+=g1*n1
        H0+=g0*k0
        H1+=g1*k1
        A+=(h*(1+e)-aj)*n0
        B+=h*g1*Z
        C+=h*h*(Z+g1*E)
    Z=(A-Q0*B)/(Q0*Q1)
    return (N0/Q0,N1/Q1,H0/Q0,H1/Q1,Z,(Z+C)/Q1)

def replay():
    R=Random(69528182)
    n=0
    while n<160:
        a=tuple(sorted(F(R.randint(3,155),1000) for _ in range(7)))
        u,v=a[-2:]
        r=F(R.randint(21,229),1000)
        A=sum(a)
        K=F(204903,45097)
        z=(1+r)/prod(1-t for t in a)
        D=(z-1-r-A)/K
        if not 0<D<r:
            continue
        # K at actual point is used in the independent derivative check even
        # when outside the cutoff; frozen artificial D below is only diagnostic.
        G,H=full(a,r)
        k=(z+(z-1-r-A)*H)/G
        j=J(u,F(1)); merged=u+v-u*v
        jj=(merged-j)/(1-j)
        G,H=full(a[:-2]+(j,jj),r)
        d=z-1-r-A
        residual=z+(z-1-r-sum(a[:-2])-j-jj)*H-k*G
        Q=r+sum(a[:-2]); Dw=d/k
        l=unit(a[:-2],r,F(0),Dw)
        f=unit(a[:-2],r,J(u,F(1)),Dw)
        c=f.d+(f.v+H.v/k)/(1-u)
        M=f.v-l-u*f.d
        assert residual.v==0 and residual.d/k==M-(v-u)*c
        V=(z+(z-1-r-sum(a[:-2])-j-jj)*H)/G
        assert V.d==residual.d/G.v
        # Independent Taylor and ordinary divided differences including reversed
        # and coalescing inputs; recursion production uses both possibilities.
        for L,T in [(F(0),u),(u,F(0)),(u,u)]:
            out=recurrence(a[:-2],r,L,T,D)
            lj=unit(a[:-2],r,L,D)
            tj=unit(a[:-2],r,J(T,F(1)),D)
            assert out[:2]==(lj,tj.v)
            zs=(tj.v-lj)/(T-L) if T!=L else tj.d
            ee=(zs-tj.d)/(T-L) if T!=L else -tj.dd/2
            assert out[4:]==(zs,ee)
            hl=-unit(a[:-2],r,L,F(1))+unit(a[:-2],r,L,F(0))
            ht=-unit(a[:-2],r,T,F(1))+unit(a[:-2],r,T,F(0))
            assert out[2:4]==(hl,ht)
        n+=1
    return n

if __name__=="__main__":
    print("PASS exact split stationarity and divided differences",replay())
