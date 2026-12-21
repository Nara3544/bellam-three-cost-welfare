#!/usr/bin/env python3
"""Exact Fraction regression of the adjacent pair transport interface."""
from fractions import Fraction as R
from functools import cache
from random import Random

def raw(a, r, D):
    P=[R(1)]
    p=[R(0)]
    for x in a:
        P.append(P[-1]*(1-x));p.append(p[-1]+x)
    @cache
    def n(j,s):
        q=r+p[j]+s
        h=q-D
        for l in range(j):
            x=a[l]*P[j]/P[l+1]*(1-s)
            h+=(a[l]-x)*n(l,x)
        return h/q
    return n,P,p

def gain_d(a,r):
    q=R(1)
    for x in a:
        q*=1-x
    return (1+r)*(1/q-1)-sum(a)

def interface(f,e,u,v,s):
    t=1-s;E=e+u+v+s
    B=u+(1-u)*v; S=1-(1-B)*t
    y=u*(1-v)*t
    J=u+(1-u)*v*t
    x=u*(1-v*t)
    C=u*v*v*s*t/(e+u+v*t)
    M=(u-y)*f(y)+v*s*f(J)+C*(1+f(x)-f(J))
    return E, S,M

def test():
    rng=Random(723315)
    total=0; strict=0; margin=0
    for i in range(2200):
        # Arbitrarily reorder upper hazards. Only the input constraints enter.
        m=rng.randint(0,4); k=rng.randint(1,5)
        a=tuple(sorted(R(rng.randint(1,60),1000) for _ in range(m)))
        v=R(rng.randint(2,155),1000)
        u=min(R(3,10),v+R(rng.randint(1,131),1000))
        b=tuple(R(rng.randint(1,63),1000) for _ in range(k))
        A=sum(a)+u+v+sum(b)
        if A>R(79,100):continue
        r=R(rng.randint(20,230),1000)
        d=gain_d(a+(u,v)+b,r)
        D=d/R(9,2)
        if D>r or r+sum(a)<u*v:continue
        f,P,p=raw(a,r,D)
        ft=lambda x:f(m,x)
        orig,P,p=raw(a+(u,v)+b,r,D)
        swap,Rs,ps=raw(a+(v,u)+b,r,D)
        e=r+sum(a)
        qpair=m+2
        B=u+(1-u)*v
        F=(ft(v)-ft(R(0)))/v-(ft(u)-ft(R(0)))/u
        if F<=0:continue
        for s in (R(0),R(1,1000), R(rng.randint(1,998),1000),R(999,1000)):
            Q,X,M1=interface(ft,e,u,v,s)
            _,_,M2=interface(ft,e,v,u,s)
            z=swap(qpair,s)-orig(qpair,s)
            assert Q*z==M2-M1
            assert z >= -u*v*F/(1-u)**2  # diagnostic on these rational profiles, not a theorem about all sampled prefixes
            total+=1
            for j in sorted({qpair+1,len(p)-1}):
                prod=R(1)
                for ell in range(qpair,j):
                    prod*=1-(a+(u,v)+b)[ell]
                s0=1-prod*(1-s)
                Qb=e+u+v+s0
                q=r+p[j]+s
                mb=Qb*(swap(qpair,s0)-orig(qpair,s0))
                w=q-Qb
                sw=0
                for l in range(qpair,j):
                    h=(a+(u,v)+b)[l]*P[j]/P[l+1]*(1-s)
                    g=(a+(u,v)+b)[l]-h
                    sw+=g
                    mb+=g*(swap(l,h)-orig(l,h))
                assert sw==w and Qb/q>0 and 0<=sw/q<1
                assert q*(swap(j,s)-orig(j,s))==mb
                assert (swap(j,s)-orig(j,s))>=-u*v*F/(1-u)**2
        Dtot=sum(z*swap(j,R(0)) for j,z in enumerate(a+(v,u)+b))-sum(z*orig(j,R(0)) for j,z in enumerate(a+(u,v)+b))
        assert Dtot>=u*v*F*(1-sum(b)/(1-u)**2)>0
        strict+=1
        if strict==120:break
    assert strict==120
    print("PASS exact arbitrary upper-interface points",total,"and root-score swaps",strict)

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable exact proof assertions")
    test()
