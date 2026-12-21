#!/usr/bin/env python3
"""Exact audit of clipped comparisons on constructed finite sellers.

The pointwise proof is analytic. This script checks sampled raw expressions
using independent adverse-cutoff enumeration and a safe cost-coefficient
majorant; it does not sample a running maximum as a substitute for a proof.
"""
from fractions import Fraction as Q
from itertools import accumulate
from math import prod
from random import Random


def gain(c, f, v):
    return sum(w*max(0,v-x) for x,w in zip(c,f))


def high_blocks(c,f):
    F = list(accumulate(f))
    p = [(1-x)*y for x,y in zip(c,F)]
    th, selected = [], []
    l = 1
    while l < len(c):
        m = max(range(l,len(c)), key=p.__getitem__)  # first maximizing index
        t = max(0,1-p[m]/F[l-1])
        th.extend([t]*(m-l+1))
        selected.extend([p[m]]*(m-l+1))
        l=m+1
    # Independent per-rank cutoff check: scan the available earlier
    # cost-step profit lines against the best feasible suffix bid.
    for i in range(1,len(c)):
        B = max(p[i:])
        possible = [1-B/F[l] for l in range(i)
                    if p[l]>=B]
        assert th[i-1] == max([Q(0)]+possible)
    return th,selected


def check(c,f,K,T,g):
    th,selected=high_blocks(c,f)
    oldM=sum(x*w for x,w in zip(c,f))
    j=sum(gain(c,f,t)*K<=oldM for t in th)
    if not 0<j<len(th):
        return None
    assert all(gain(c,f,t)*K<=oldM for t in th[:j])
    assert all(gain(c,f,t)*K>oldM for t in th[j:])
    s=th[j]
    q=sum(f[:j+1])
    w=sum(x*y for x,y in zip(c[:j+1],f[:j+1]))/q
    A=1-w/s
    Y=[p/q for p in selected[j:]]
    a=[fi/Fi for fi,Fi in zip(f[j+1:], list(accumulate(f))[j+1:])]
    P=[Q(1)]
    for ai in a:
        P.append(P[-1]*(1-ai))
    assert P[-1]==q
    cutoff=[1-P[i]*Yi for i,Yi in enumerate(Y)]
    aligned=c[:j+1]+tuple(1-P[i+1]*Yi for i,Yi in enumerate(Y))
    assert c[j]<=s<c[j+1] and 0<w<s and Y[0]==1-s
    assert all(aligned[i]<=c[i] for i in range(len(c)))
    assert all(x<y for x,y in zip(aligned,aligned[1:]))
    assert all(t<=U<ci for t,U,ci in zip(th[j:],cutoff,aligned[j+1:]))
    newM=sum(x*w for x,w in zip(aligned,f))
    eta=Q(j,j+1)**(j+1)
    zeta=(1-g)*(T+1); rho=(1-g)*(K+1)
    assert 0<rho<=zeta<1 and oldM>=newM>0
    refold=f[-1]*c[-1]; refnew=f[-1]*aligned[-1]
    original_delta=oldM-rho*(oldM-refold)
    delta=(1-zeta)*newM+zeta*refnew
    termcount=num_sample=0
    for target in range(j+1,len(c)):
        U=cutoff[target-j-1]; t=th[target-1]
        D=gain(aligned,f,U); G=gain(aligned[j+1:],f[j+1:],U)
        assert 0<D<1
        # Use the same floor g for both cases; the target-specific
        # floor then has no smaller a guarantee by support monotonicity.
        new_prefix=sum(fi*ci for fi,ci in zip(f[:target],aligned[:target]))
        old_prefix=sum(fi*ci for fi,ci in zip(f[:target],c[:target]))
        delta_i=newM-zeta*new_prefix
        org_delta_i=oldM-rho*old_prefix
        assert original_delta>=delta>0 and org_delta_i>=delta_i>=delta
        B=T+zeta-delta/D
        Bi=T+zeta-delta_i/D
        # For these samples require the finite upper formula already
        # positive as the proof implies under the known lower floor.
        assert 0<Bi<=B<T+1
        if target<len(c)-1:
            assert Bi<B
        # Rational upper coefficient inequalities (avoid irrational
        # j-th roots). Test the low aggregate's analytic bound via
        # rational feasible coarse coefficients before taking maxima.
        lterm=eta*T*w*(T*A*U/(newM/q)-1)
        beta=Bi/T
        tighter=(eta if beta>=Q(j,j+1)
                 else beta*(1-beta/j)**j)
        assert 0<=tighter<=eta
        tight_l=tighter*T*w*(T*A*U/(newM/q)-1)
        assert 0<=tight_l<=lterm
        points={Q(0),t,t/2,t/3,2*t/3}
        points.update(p for p in c if p<=t)
        for u in sorted(points):
            if u==0: continue
            e=gain(c,f,u)
            assert e<=D
            old_cap=max(0,K+rho-org_delta_i/e)
            assert old_cap<=Bi
            old_top=max(0,K+rho-original_delta/e)
            assert old_cap<=old_top<=B
            num_sample+=1
        termcount+=1
    return (j,len(th)-j,termcount,num_sample,
            any(x<y for x,y in zip(aligned,c)),
            any(0<t<=c[j] for t in th[:j]))


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    # Exact stronger four-cost floor suffices for all shorter supports
    # tested here; see the pinned source in AUDIT.md.
    g=Q(83,100)
    K=Q(4)
    T=Q(9,2)
    assert T/(1+T)<g
    cases=terms=points=aligned_decrease=positive_inactive=0
    shapes=set()
    r=Random(196212)
    for k in range(3,6):
        for i in range(240):
            c=(Q(0),)+tuple(Q(v,100) for v in sorted(r.sample(range(1,73),k-1)))
            w=[r.randrange(1,31) for _ in c]
            f=tuple(Q(b,sum(w)) for b in w)
            res=check(c,f,K,T,g)
            if res is None: continue
            cases+=1
            shapes.add(res[:2])
            terms+=res[2]
            points+=res[3]
            aligned_decrease+=res[4]
            positive_inactive+=res[5]
    assert cases>0 and aligned_decrease>0 and positive_inactive>0
    print("PASS money-coordinate domains, clipped caps, deeper comparisons",
          cases,terms,points,aligned_decrease,positive_inactive,sorted(shapes))


if __name__=="__main__":
    main()
