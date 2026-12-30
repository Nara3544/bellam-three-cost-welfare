#!/usr/bin/env python3
"""Supplemental directed-arithmetic tests. No external dependencies."""
from decimal import Decimal as D, localcontext
from random import Random
from block import I, S, Jet, F, CENTER, at, fields, system

def inside(x,y):
    return x.l<=y*S<=x.h

def hull(a,b):
    return I(at(a).l,at(b).h)

def algebra():
    rng=Random(1579)
    for i in range(800):
        def new(lo,hi):
            return F(rng.randint(lo,hi),rng.randrange(1,100001))
        a,b=sorted([new(-100000,100000) for _ in range(2)])
        c,d=sorted([new(1,100000) for _ in range(2)])
        X,Y=hull(a,b),hull(c,d)
        tests=(X+Y,X-Y,X*Y,X/Y)
        for x in (a,b):
            for y in (c,d):
                assert all(inside(t,r) for t,r in zip(tests,(x+y,x-y,x*y,x/y)))
        v=[new(-100000,100000) for _ in range(3)]
        w=[new(-100000,100000) for _ in range(3)]
        x=Jet(a,v);y=Jet(c,w)
        p=((x-2)*(x+y)+3)/(1+y)
        q=((a-2)*(a+c)+3)/(1+c)
        assert inside(p.v,q)
        for der,vi,wi in zip(p.d,v,w):
            val=((2*a+c-2)*vi+(a-2-q)*wi)/(1+c)
            assert inside(der,val)
    print('PASS integer intervals vs rational endpoints 12800, rational jet components 3200')

def direct(r,a,k):
    L=r+a
    C=(1+r)*a.exp()
    delta=C-1-L
    log=(L/r).ln()
    # Integral from r to L of exp(-x)/x, using the entire series after log.
    term=D(1)
    acc=log
    for n in range(1,160):
        term/= -n
        acc+=term*(L**n-r**n)/n
    H=(1+L)*r.exp()*acc+(-a).exp()
    G=(r-1)*(H-1)+(1+L)*log-a
    U=k*(L-1)+(delta+k*(1-r))*(-a).exp()
    return 1+L+delta*H-k*G,(1+L-r*H)*(k-delta/r)-r*H*a.exp(),H*(C-1)+U/(L*(1+L))-k,H,G-a,1+L-r*H

def independent():
    with localcontext() as ctx:
        ctx.prec=240
        R,A,K=CENTER
        x=[D(n.numerator)/D(n.denominator) for n in CENTER]
        z=system(R,R,A,A,K,K)
        values=direct(*x)
        for interval,num in zip([e.v for e in z]+list(fields(R,A)),values):
            assert inside(interval,F(num))
        step=D('1e-77')
        for i in range(3):
            def move(m):
                t=x.copy()
                t[i]+=m*step
                return direct(*t)
            before,after=move(-1),move(1)
            for j in range(3):
                a=(after[j]-before[j])/(2*step)
                assert abs(D(z[j].d[i].center())/S-a)<D('1e-148')
        print('PASS independent Decimal series, center equations, h and G inside intervals')
        print('PASS all nine Jacobian components vs 240-digit central differences, tolerance 1e-148')
if __name__=='__main__':
    if not __debug__:raise ValueError('enable assertion checks')
    algebra()
    independent()
