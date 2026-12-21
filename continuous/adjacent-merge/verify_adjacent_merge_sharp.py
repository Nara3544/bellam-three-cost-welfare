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


def old_ranks(action_index,j):
    return (action_index if action_index<j-1 else action_index+1)


def optimization_regression():
    rng=Random(1243);nc=0;strict=0
    for n in range(2,10):
        for _ in range(14):
            c=[F(0)]+[F(u,1000) for u in sorted(rng.sample(range(30,920),n-1))]
            raw=[rng.randrange(9,75) for _ in c]
            f=[F(u,sum(raw)) for u in raw]
            s=seller(c,f)
            for j in range(1,n):
                a,b=c[j-1:j+1];d=b-a;p=s[2][j-1];z=f[j];fj=p+z
                t=seller([*c[:j],*c[j+1:]],[*f[:j-1],f[j-1]+z,*f[j+1:]])
                for v in set(c)|{F(1),F(7,10),F(3,10),F(1,5)}:
                    # Shift only above a. Untouched types need no protection
                    # from a new profitable bid in [a,b).
                    lower = s[2][j-2] if j>=2 else F(0)
                    E=fj*d/(fj-lower)
                    # Can keep full type when the moved label already cannot trade
                    # and the changed lower bid cannot gain positive profit.
                    u=v if v<=a else max(F(0),v-E)
                    assert w(t,u)<=w(s,v)
                    assert fj>0 and z*(1-z)>0 and fj/(p-lower+z)-z>0
                    for R in probes(s,v,t,u):
                        oldq=action(s,v,R)
                        newq=old_ranks(action(t,u,R),j)
                        if oldq!=j-1:
                            assert newq<=oldq
                        drop=loss(s,v,R)-loss(t,u,R)
                        h=v-u;top=f[j]*max(F(0),v-b)
                        cap=h-z*min(d,h)
                        if oldq==j-1 and newq>=j:
                            cap=max(cap,(1-fj)*h+min(top,p*d))
                        assert drop<=cap<=E-z*d
                        strict+=cap<E
                        nc+=1
    assert nc==111290 and strict==nc
    print("PASS improved shift/debit",nc,strict)

def floor_certificate():
    K=F(204903,45097);tau=K/(K+1);g=F(231,281);eps=g-tau
    third=(1-tau)**2/4
    # Every positive mass exceeds eps. For j>=2, y,z>=eps,
    # D>=third, Pr(V>a)<=1, and c-coefficient<=1/(2 eps)-eps.
    # For j=1 same bound is valid because its coefficient is <1.
    assert 0<eps<F(1,3)
    floor=eps*third/(1/(2*eps)-eps)
    assert F(97,10**9)<floor<F(98,10**9)
    print("PASS eight-cost improved uniform spacing floor",97)

def sharp_debit():
    s=seller([F(0),F(49,100),F(1,2)],[F(1,2),F(1,4),F(1,4)])
    t=seller([F(0),F(49,100)],[F(1,2),F(1,2)])
    d=F(1,100);y=F(1,4);eta=F(1,50);v=R=F(1);u=v-eta
    assert loss(s,v,R)-loss(t,u,R)==eta-y*d
    # At first rank eta=d; pushing from buyer just above a=0 to zero
    # makes D'=0 in the two-cost case, with no division used.
    s=seller([F(0),F(1,4)],[F(3,4),F(1,4)])
    t=seller([F(0)],[F(1)])
    v=F(1,10);d=F(1,4);y=F(1,4);u=F(0)
    assert w(t,u)==0 and w(s,v)>0
    for R in probes(s,v,t,u):
        assert loss(s,v,R)-loss(t,u,R)<=(1-y)*v
    print("PASS exact shutdown equality and zero merged benchmark")

if __name__=="__main__":
    optimization_regression()
    floor_certificate()
    sharp_debit()
