#!/usr/bin/env python3
if not __debug__:
    raise RuntimeError("run without -O")
from fractions import Fraction as F
# Stress check the exact concavity and denominator-sign after fixed mean.
from random import Random
r=Random(1510912)
N=0
for _ in range(300):
    q=F(r.randint(16,97),100)
    b=F(r.randint(10,24),100)
    B=b*(q+(1-q)*F(r.randint(10,90),100))
    k=F(r.randint(410,451),100)
    d=k*B*F(r.randint(8,64),100)
    cap=F(r.randint(70,200),100)
    kap=q*b/B
    def ph(x):return min(cap,(k-d/x)/kap)
    vals=[(d/k+(B-d/k)*F(r.randint(1,99),100),r.randint(1,30)) for _ in range(12)]
    W=sum(w for x,w in vals)
    mean=sum(w*x for x,w in vals)/W
    assert sum(w*ph(x) for x,w in vals)/W<=ph(mean)
    delta=B-mean
    score=sum(w*ph(x) for x,w in vals)
    assert score*(B-delta)*kap<=W*(k*(B-delta)-d)
    z0=score/cap
    assert z0<=W
    N+=1
print("PASS exact concave leakage regressions",N)

def check_point(row):
    # C is a rational amount here; no logarithm or exp in this regression.
    K,Q,b,c,mu,z,W,H,C=map(F,row)
    Lplus=K+1
    d=C-1-z+mu
    h=d/(K*Q)
    B=b-mu
    assert 0<h<c<=b<1 and B>0 and H>W>0
    assert (1-Q)*h<=mu<=(1-Q)*b
    n_bound=(K-d/B)/(Q*b/B)
    U=b*C*(1+H)/B*((1-Q)*h+(mu-(1-Q)*h)/Lplus)
    beta=(B-d/K)/(b-h)/(2*(1-c)*(1-Q))
    L0=(1-Q)*b-mu
    Zhi=min((1-Q)*(z-Q*c*W),W*((1-Q)-mu))
    # Static proven transition floor Z≥U/N; exact score-only/weight test may then refine.
    Zlo=U/n_bound
    assert Zlo<Zhi
    todo=[(Zlo,Zhi,0)]
    counts=[0,0,0]
    while todo:
        x,y,dep=todo.pop()
        delta=beta*(x/W)*max(0,x/W-L0)
        if delta>=B-d/K:
            counts[0]+=1
            continue
        n=min(n_bound,(K-d/(B-delta))/(Q*b/B))
        if U>y*n:
            counts[1]+=1
            continue
        if U+K*x*delta/(B-delta)>(K*B-d)*(H-W):
            counts[2]+=1
            continue
        assert dep<20,(x,y)
        mid=(x+y)/2
        todo.extend([(x,mid,dep+1),(mid,y,dep+1)])
    return counts
points=[
 ["4.04",".955",".085",".0764",".0035",".440","1.479","1.549","1.64872"],
 ["4.04",".95",".09",".08",".0042",".445","1.50","1.58","1.64872"],
]
print("PASS exact aggregate diagnostic rejections",*[check_point(p) for p in points])
