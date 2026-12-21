#!/usr/bin/env python3
"""Exact rational regression for localization by mass-preserving adjacent merge."""
from fractions import Fraction as F
from random import Random


def seller(c,masses):
    assert 0==c[0] and c[-1]<1 and all(a<b for a,b in zip(c,c[1:]))
    ff=[];z=F(0)
    for f in masses:
        assert f>0; z+=f; ff.append(z)
    assert z==1
    return tuple(c),tuple(masses),tuple(ff)


def action(s,v,R):
    c,f,ff=s
    if R>=v:return -1
    t=max(j for j,cj in enumerate(c) if cj<=R)
    opts=[(ff[t]*(v-R),t)]
    opts += [(ff[j]*(v-c[j]),j) for j in range(t+1,len(c))]
    return max(opts,key=lambda x:(x[0],-x[1]))[1]


def loss(s,v,R):
    c,f,ff=s
    j=action(s,v,R)
    return sum(f[i]*max(v-c[i],0) for i in range(j+1,len(c)))


def w(s,v):
    return sum(f*max(v,c) for c,f in zip(*s[:2]))


def cuts(s,v):
    c,f,ff=s
    return {v,*c,*(v-ff[j]*(v-c[j])/ff[t]
                    for j in range(1,len(c)) for t in range(j)
                    if c[t]<=v-ff[j]*(v-c[j])/ff[t]<=c[t+1])}


def probes(s1,v1,s2,v2):
    rr=sorted(cuts(s1,v1)|cuts(s2,v2))
    return [*rr,*[(a+b)/2 for a,b in zip(rr,rr[1:])],rr[-1]+1]


def check_max_eta(s,j):
    c,f,ff=s
    a,T=c[j-1:j+1];d=T-a;p=ff[j-1];y=f[j]
    bound=ff[j]*d/y
    target=seller([*c[:j],*c[j+1:]],[*f[:j-1],f[j-1]+y,*f[j+1:]])
    n=0
    for v in set(c)|{F(1),F(3,5),F(1,5)}:
        u=max(F(0),v-bound)
        assert w(target,u)<=w(s,v)
        for R in probes(s,v,target,u):
            assert loss(target,u,R)>=loss(s,v,R)-bound
            # If old adverse accepted a different rank than j-1, no rank
            # beyond the old accepted original seller labels may newly trade.
            z=action(s,v,R);pidx=action(target,u,R)
            if z!=j-1:
                target_old_rank=pidx if pidx<j-1 else pidx+1
                assert target_old_rank<=z
            n+=1
    return n


def go():
    rng=Random(141)
    nchecks=0
    for n in range(2,10):
        for _ in range(12):
            c=[F(0)]+[F(u,1000) for u in sorted(rng.sample(range(30,920),n-1))]
            raw=[rng.randrange(8,50) for _ in c]
            f=[F(u,sum(raw)) for u in raw]
            s=seller(c,f)
            for j in range(1,n):
                nchecks+=check_max_eta(s,j)
    assert nchecks>50000
    print("PASS mass-preserving merge at every adjacent rank",nchecks)

def eight_floor():
    K=F(204903,45097); t=K/(K+1); g=F(231,281)
    b=(g-t)**2*(1-t)**2/4
    assert F(4,10**8)<b<F(5,10**8)
    print("PASS explicit eight-cost positive spacing floor")

if __name__=="__main__":
    go()
    eight_floor()
