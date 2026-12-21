#!/usr/bin/env python3
"""Exact rational regression for quantitative adjacent seller-count separation."""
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


def regression():
    rng=Random(113)
    merged_f=split_f=0
    cases=0
    for n in range(2,10):
        for _ in range(7):
            c=[F(0)]+[F(u,1000) for u in sorted(rng.sample(range(10,920),n-1))]
            raw=[rng.randrange(2,70) for i in range(n)]
            f=[F(u,sum(raw)) for u in raw]
            s=seller(c,f)
            y=f[-1];a,T=c[-2:];d=T-a;p=1-y
            h=max(F(0),1-(1-T)/p)
            width=T-max(a,h)
            t=T-width/2;z=(1-T)/(1-t)
            assert t>a and t>h and p<z<1
            debit=(z-p)*(T-t)
            assert debit>=y**2*width/4
            if h>a:
                assert debit>=y**3*(1-T)/(4*p)
            assert width==min(d,y*(1-T)/p)
            s_merge=seller(c[:-1],[*f[:-2],f[-2]+f[-1]])
            s_split=seller([*c[:-1],t,T],[*f[:-1],z-p,1-z])
            for v in sorted({F(i,20) for i in range(21)}|set(c)|{h,t}):
                u=max(F(0),v-d/y)
                assert w(s_merge,u)<=w(s,v)
                for R in probes(s,v,s_merge,u):
                    # Exhaustive acceptance patterns for original and merged.
                    assert loss(s_merge,u,R)>=loss(s,v,R)-d/y
                    merged_f+=1
                if v<=h or v==1:
                    assert w(s_split,v)==w(s,v)-(debit if v!=1 else 0)
                    for R in probes(s,v,s_split,v):
                        assert loss(s_split,v,R)>=loss(s,v,R)
                        split_f+=1
            cases+=1
    assert cases==56 and merged_f>5000 and split_f>1000
    print("PASS exact merge and split adverse comparisons",cases,merged_f,split_f)


def cap_endpoint_regression():
    # Replay the positive old-profit / zero new-profit seam and the strict
    # old partial-win / adverse-tie new branch at their exact rational cuts.
    s=seller([F(0),F(7,25),F(31,50)],[F(37,100),F(49,100),F(14,100)])
    a,T=s[0][-2:];p=1-s[1][-1];h=1-(1-T)/p
    t=(max(a,h)+T)/2;z=(1-T)/(1-t)
    s1=seller([F(0),a],[s[1][0],1-s[1][0]])
    s2=seller([F(0),a,t,T],[F(37,100),F(49,100),z-p,1-z])
    assert action(s,F(1),h)==1 and action(s2,F(1),h)==1
    assert action(s2,F(1),t)==2
    assert loss(s2,F(1),t)>loss(s,F(1),t)==0
    assert action(s1,F(1,10),F(1,10))==-1
    print("PASS exact adverse tie seams")


def base_case():
    # Exact simple two-cost witness with λ₂≥1/11, normalized high=1.
    s=seller([F(0),F(2,3)],[F(1,2)]*2)
    v=(F(4,15),F(1))
    rr=probes(s,v[0],s,v[1])
    Z=sum(w(s,u) for u in v)
    L=min(sum(loss(s,u,R) for u in v) for R in rr)
    assert L/Z==F(1,11)
    print("PASS exact starting two-cost witness",L/Z)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    regression()
    base_case()
    cap_endpoint_regression()
