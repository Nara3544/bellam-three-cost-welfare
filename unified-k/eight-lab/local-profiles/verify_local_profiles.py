#!/usr/bin/env python3
"""Exact low and all-high local certificate for nearby eight-cost sellers."""
from fractions import Fraction as F

# Off-diagonal c_i/cum-mass interval certificate near exact rounded center.
class I:
    """A closed rational interval.  There is no floating-point arithmetic."""
    def __init__(self,l,h=None):
        self.l=F(l)
        self.h=self.l if h is None else F(h)
        assert self.l<=self.h
    @classmethod
    def c(cls,x):
        return x if isinstance(x,cls) else cls(x)
    def __add__(self,y):
        o=self.c(y)
        return I(self.l+o.l,self.h+o.h)
    __radd__=__add__
    def __neg__(self):
        return I(-self.h,-self.l)
    def __sub__(self,y):
        return self+-self.c(y)
    def __rsub__(self,y):
        return self.c(y)+-self
    def __mul__(self,y):
        o=self.c(y)
        v=[a*b for a in (self.l,self.h) for b in (o.l,o.h)]
        return I(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(self,y):
        o=self.c(y)
        assert o.l>0 or o.h<0
        return self*I(1/o.h,1/o.l)
    def __rtruediv__(self,y):
        return self.c(y)/self

def from_interval_H(cum,c,R):
    return tuple(I(t-R,t+R) for t in cum[:-1])+(I(1),), (I(0),)+tuple(I(t-R,t+R) for t in c[1:])

def positive(v):
    return I(max(v.l,0),max(v.h,0))

def lower_E(C,Fcum,v):
    return sum(Fcum[i].l*max(F(0),min(v,C[i+1].l)-C[i].h) for i in range(len(C)-1)) + max(F(0),v-C[-1].h)


def gains(C,G,v):
    return sum(gi*positive(v-ci) for ci,gi in zip(C,G))

def proxy(C,Fcum,g,q,M,K,v,j):
    """Enclose n(y) for actual y = upper trial input clipped at c_{j+1}.

    More generally v is any enclosure of a physical evaluation argument,
    j covers every possibly active positive rank, and recursion intervals
    may extend past a physical boundary due to dependency. The actual
    argument is always in its rank-appropriate physical interval.
    """
    if j==0:
        if v.h<=0:
            return I(0)
        if v.l<=0:
            return I(F(0),max(F(0),K-M.l/(q.h*v.h)))
        return positive(K-M/(q*v))
    assert v.l>0
    E=gains(C,g,v)
    total=I(0)
    for i in range(1,j+1):
        W=positive(v-C[i])
        if W.h<=0:
            continue
        th=v-(v-C[i])*Fcum[i]/Fcum[i-1]
        th=I(max(F(0),th.l),min(C[i].h,max(F(0),th.h)))
        j2=i-1
        while j2>0 and th.h<=C[j2].l:
            j2-=1
        total+=g[i]*W*proxy(C,Fcum,g,q,M,K,th,j2)
    return positive(K+(total-M)/E)


def uniform_monotonic(C,Fcum,g,M,K):
    q=Fcum[0]
    for j in range(1,len(C)-1):
        fast=I(0)
        for i in range(1,j+1):
            T=C[j+1]-(C[j+1]-C[i])*Fcum[i]/Fcum[i-1]
            if i>1:
                assert T.l>C[i-1].h
            else:
                assert T.l>M.h/(Fcum[0].l*K)
            et=lower_E(C,Fcum,T.l)
            assert et>0
            fast+=g[i]*positive(C[j+1]-C[i])*(Fcum[i]-Fcum[i-1])*K/et
        E=gains(C,g,C[j+1])
        b=Fcum[j]*M - E*fast
        assert b.l>F(83,1000)


def slab_true(C,Fcum,g,M,K,L,H):
    assert C[-1].l<=L<=H
    cap=F(0)
    for i in range(1,len(C)):
        # any later rank can supply a profit lower bound, so use their
        # maximum evaluated at L on each possible lower acceptance cell.
        T=[]
        for j in range(i):
            qq=(L-C[j])*Fcum[j]
            for k in range(i,len(C)):
                z=(L-C[k])*Fcum[k]
                if qq.h<z.l:
                    break
            else:T.append(j)
        if not T:continue
        j=max(T)
        u=(L-(L-C[i])*Fcum[i]/Fcum[j])
        for k in range(i+1,len(C)):
            vv=L-(L-C[k])*Fcum[k]/Fcum[j]
            if vv.h<u.h:u=vv
        up=max(F(0),min(C[i].h,u.h))
        assert up<=C[-1].h
        # Use a smaller prefix only when the upper argument remains below
        # its next cost for every seller in the box.
        jj=i-1
        while jj>0 and up<=C[jj].l:
            jj-=1
        # The actual evaluation argument is min(up,c_i), not up by itself.
        # It is at least min(up,lower c_i) and it is <= up.
        v=I(min(up,C[i].l),up)
        c=proxy(C,Fcum,g,Fcum[0],M,K,v,jj)
        cap+=(g[i]*(1-C[i]/H)*c).h
    return cap

def low_upper(C,Fcum,g,M,K):
    return proxy(C,Fcum,g,Fcum[0],M,K,C[-1],len(C)-2).h


def raw_at(C,Fcum,g,M,K,v,j):
    if j==0:
        assert v.l>M.h/(Fcum[0].l*K)
        return K-M/(Fcum[0]*v)
    E=gains(C,g,v)
    total=I(0)
    for i in range(1,j+1):
        W=positive(v-C[i])
        if W.h<=0:continue
        R=Fcum[i]/Fcum[i-1]
        T=R*C[i]-(R-1)*v
        assert T.l>0 and (i<2 or T.l>C[i-1].h),(i,T,C[i-1],C[i],v)
        z=raw_at(C,Fcum,g,M,K,T,i-1)
        total+=g[i]*W*z
    ans=K+(total-M)/E
    return ans

def up_deriv(C,Fcum,g,M,K,v,j):
    if j==0:
        assert v.l>M.h/(Fcum[0].l*K)
        return M/(Fcum[0]*v*v)
    E=gains(C,g,v)
    N=raw_at(C,Fcum,g,M,K,v,j)
    Wsum=I(0)
    for i in range(1,j+1):
        R=Fcum[i]/Fcum[i-1]
        T=R*C[i]-(R-1)*v
        assert T.l>0 and (i<2 or T.l>C[i-1].h),(i,T,C[i-1],C[i],v)
        ct=raw_at(C,Fcum,g,M,K,T,i-1)
        U=up_deriv(C,Fcum,g,M,K,T,i-1)
        Wsum+=g[i]*(ct-(v-C[i])*(R-1)*U)
    return (Fcum[j]*(K-N)+Wsum)/E

def derivative_lower(C,Fcum,g,M,K,low,high):
    s=I(low,high)
    U0=I(0)
    for i in range(1,len(C)):
        j=i-1
        R=Fcum[i]/Fcum[j]
        T=R*C[i]-(R-1)*s
        assert T.l>C[i-1].h and T.h<C[i].l,(i,T,C[i-1],C[i])
        N=raw_at(C,Fcum,g,M,K,T,j)
        Up=up_deriv(C,Fcum,g,M,K,T,j)
        U0+=g[i]*(C[i]*N/(s*s)-(1-C[i]/s)*(R-1)*Up)
    return U0.l

def setup(R):
    a=tuple(F(i,10000) for i in (476,598,692,761,813,858,898))
    x,K=F(9167,10000),F(204903,45097)
    P=[F(1)]
    for j in a:
        P.append(P[-1]*(1-j))
    FF,C=from_interval_H([P[-1]/p for p in P],[F(0)]+[1-p*x for p in P[1:]],R)
    g=[FF[0]]+[hi-lo for hi,lo in zip(FF[1:],FF)]
    assert all(j.l>0 for j in g)
    assert all(a.h<b.l for a,b in zip(C,C[1:]))
    M=sum(fi*cc for fi,cc in zip(g,C))
    assert M.l>0
    return C,FF,g,M,K


def low_cell_scope(C,Fcum):
 for j in range(1,len(C)-1):
   for i in range(1,j+1):
      W=Fcum[i]/Fcum[i-1]
      T=(W*C[i]-(W-1)*C[j+1]).l
      assert T>(C[i-1].h if i>1 else 0),(j,i)
def all_scope(C,Fcum,v):
 for i in range(1,len(C)-1):
   for j in range(i+1,len(C)):
      ai=(v-C[i])*Fcum[i] - (v-C[j])*Fcum[j]
      assert ai.l>0,(i,j,ai)
def center_bounded(R):
    AA=setup(R);C,FF,g,M,K=AA
    low_cell_scope(C,FF)
    vl=1-110*R
    vh=1+110*R
    all_scope(C,FF,vl)
    V0=low_upper(*AA)
    assert V0 < F(47,10) < K+1
    uniform_monotonic(C,FF,g,M,K)
    Hcap=F(8)
    assert C[-1].h < F(19,20) < vl < vh < Hcap
    assert Hcap*g[-1].l>C[-1].h
    right=slab_true(*AA,vh,Hcap)
    close=slab_true(*AA,vl,vh)
    left=derivative_lower(*AA,F(19,20),vl)
    assert close < F(10**9-18,10**9) < 1 and right<F(696,1000)<1 and left>F(354,1000)>0
    l0=C[-1].l
    es=[l0,F(47,100),F(1,2),F(3,5),F(7,10),F(4,5),F(9,10),F(93,100),F(95,100)]
    assert all(l<h for l,h in zip(es,es[1:]))
    b=F(0)
    for l,h in zip(es,es[1:]):

        v=slab_true(*AA,l,h)
        b=max(b,v)
    assert b < F(984,1000)<1
    print("PASS: full low/high canonical tests on independent seller box.")
    print("  radius 1/54000000; central high score < 999999982/10^9;")
    print("  far high score < 984/1000 or dominated by central score.")


if __name__=="__main__":
    center_bounded(F(1,54000000))
