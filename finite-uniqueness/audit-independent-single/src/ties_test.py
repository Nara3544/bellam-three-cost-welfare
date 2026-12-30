"""Exact enumeration of all reserve regions and profit-maximizing bids on sample trees."""
from fractions import Fraction as F
from itertools import accumulate
from math import prod
import random

def test(r,a):
    one=F(1);zero=F(0)
    m=len(a);P=[one]+list(accumulate([1-t for t in a],lambda x,y:x*y))
    x=one/(1+r);s=1-x
    costs=[zero]+[1-x*v for v in P[1:]]
    cdf=[P[-1]/p for p in P];w=[cdf[0]]+[cdf[i]-cdf[i-1] for i in range(1,m+1)]
    assert max(w[1:])<w[0]
    def gain(t,rank=m):
        return sum(z*max(0,t-c) for z,c in zip(w[:rank+1],costs[:rank+1]))
    mass={};edges={}
    def go(v,prob):
        assert v not in mass;mass[v]=prob
        for i,c in enumerate(costs[1:],1):
            if v<=c:continue
            l=w[i]*(v-c)
            child=c-l/cdf[i-1]
            edges[child]=(v,i)
            go(child,prob*l/gain(child))
    go(one,one)
    assert len(mass)==1+2**(m-1)
    base=sum(q*gain(v) for v,q in mass.items() if v!=one)
    reserves=sorted(set(costs)|set(mass))
    reserves+= [(a+b)/2 for a,b in zip(reserves,reserves[1:])]+[F(2)]
    rho=[F(0),F(1,7),F(1,2),F(2,3),one]
    best=[None]*len(rho)
    for R in reserves:
        bad=good=zero;uplift=zero
        for v,q in mass.items():
            bids=[(zero,zero)]
            for p in {R}|{c for c in costs if c>=R}:
                if v<p:continue
                j=max(i for i,c in enumerate(costs) if c<=p)
                bids.append(((v-p)*cdf[j],gain(v,j)))
            top=max(y for y,z in bids)
            tied=[z for y,z in bids if y==top]
            low=min(tied);high=max(tied)
            bad+=q*(gain(v)-low)
            good+=q*(gain(v)-high)
            if v==one:uplift=high-low
        extra=mass[R]*gain(R) if R in edges else zero
        if R<one:
            assert bad==base+extra
            b=int(R in edges and edges[R][0]!=one)
            assert bad-good==uplift+(1+b)*extra
        else:assert good>=base
        for j,v in enumerate(rho):
            diff=base-((1-v)*bad+v*good)
            if best[j] is None or best[j]<diff:best[j]=diff
    for j,v in enumerate(rho):
        assert best[j]==P[-1]*x*(v*(sum(a)-a[0])+max(0,2*v-1)*a[0])
    return len(reserves),len(reserves)*len(mass)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    rng=random.Random(83124498)
    cases=points=rows=0
    for m in range(1,8):
        for _ in range(3):
            a=[F(rng.randrange(1,11),70) for j in range(m)]
            r=F(rng.randrange(1,12),37)
            p,n=test(r,a);points+=p;rows+=n;cases+=1
    print('PASS exact tie-rule comparisons, trees',cases,'reserves',points,'bidding problems',rows)
    print('PASS five mixtures per tree, tests',5*cases)
