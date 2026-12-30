#!/usr/bin/env python3
"""Independent finite-bid and derivative checks. No external packages."""
from random import Random
from math import cos, pi, log, log1p, exp, expm1, fsum
from fractions import Fraction as F
from bisect import bisect_right
from collections import Counter

def nodes(n):
    for i in range(n):
        x=cos(pi*(i+.75)/(n+.5))
        for j in range(14):
            a,b=1.,x
            for k in range(2,n+1):
                a,b=b,((2*k-1)*x*b-(k-1)*a)/k
            der=n*(a-x*b)/(1-x*x)
            x-=b/der
        yield (x+1)/2,1/((1-x*x)*der**2)

RULE=tuple(nodes(28))
def quad(func,a,b):
    return (b-a)*fsum(w*func(a+(b-a)*x) for x,w in RULE)

def close(x,y):
    assert abs(x-y)<2e-10*(1+abs(x)+abs(y)),(x,y)
    checks['floating']+=1

def finite(w,C,v,extra):
    # Cost support C may have a positive minimum. All inputs are integers.
    weights=[F(x,sum(w)) for x in w]
    scale=sum(y*(v-c) for y,c in zip(weights,C))
    c=[y/scale for y in C]
    V=v/scale
    d=(V-1)*F(25,101)+extra
    if not 0<d<1: return
    n=len(c)
    f=[sum(weights[:i+1]) for i in range(n)]
    X=[sum(a*max(F(0),x-y) for a,y in zip(weights,c)) for x in c]
    q=[(V-x)*a for x,a in zip(c,f)]
    Y=[x+y for x,y in zip(X,q)]
    assert Y[-1]==1 and all(a<b for a,b in zip(Y,Y[1:]))
    def idx(y): return bisect_right(X,y)-1
    def price(y):
        i=idx(y)
        return c[i]+(y-X[i])/f[i]
    def remaining(y):
        i=idx(y)
        winner=max([(Y[i]-y,-y)]+[(q[j],-X[j]) for j in range(i+1,n)])
        return winner[0],-winner[1]
    def direct(y):
        p=price(y)
        candidates=[p]+[z for z in c if z>p]
        def gain(x):return (V-x)*sum(a for z,a in zip(c,weights) if z<=x)
        bid=max(candidates,key=lambda x:(gain(x),-x))
        profit,b=remaining(y)
        assert profit==gain(bid) and bid==price(b)
        assert 1-b-profit==sum(a*(V-z) for z,a in zip(c,weights) if z>bid)
        checks['bids']+=1
    h=remaining(d)[1]
    T=Y[idx(h)]; t=1-T
    if not t: return
    assert T>F(1,2)
    if c[0]:checks['positive_minimum']+=1
    if h>d:checks['initial_gap']+=1
    M=f[idx(h)]*(price(h)-price(0))-h
    if M>0:checks['initial_mean']+=1
    if extra: checks['extra']+=1
    cut={d,h,F(1)}|{x for x in X if x>d}
    for i in range(n-1):
        y=Y[i]-max(q[i+1:])
        if max(d,X[i])<y<X[i+1]: cut.add(y)
    cut=sorted(cut)
    for y in cut[:-1]: direct(y)
    s={d:F(0)}
    u=F(0)
    R=-d
    delta=penalty=sfint=eta=0.
    gaps=[]
    start=None
    def integral(U,y,i):
        assert y*s[y]==y-d+sum(w*(price(y)-Cj)*s[x] for w,Cj,x in zip(weights,c,X) if d<x<y)
        assert U>=0
        checks['scores']+=1
    for a,b in zip(cut,cut[1:]):
        y=(a+b)/2
        i=idx(y)
        direct(y)
        qtop,right=remaining(y)
        ua=u/f[i]
        D=a-ua
        assert D>=d
        if h==a:
            uh=ua
        for x in (y,b):
            s[x]=s[a]+D*(1/a-1/x)
            integral(u+f[i]*(x-a),x,i)
        u+=f[i]*(b-a)
        R+=(1-right-qtop)*(s[b]-s[a])
        if a<h:
            assert right==h
            continue
        if y==right:
            assert start is None
            continue
        assert right>=b
        if start is None:
            start=a
            Da=D
            ninside=0
            assert remaining(a)[1]==a
        ninside+=1
        Q=Y[i]-y
        jump=Y[i]-Y[idx(start)]
        assert 0<qtop-Q<=y-start and qtop-Q+jump==y-start
        assert Da<=D<=Da+y*jump/Q
        assert jump>=(1-f[idx(start)]/f[i])*Q
        checks['pieces']+=1
        sfint+=float(s[a]) * float(b-a)+float(D)*(float((b-a)/a)-log(float(b/a)))
        delta+=float(D)*(log(float(b/a))+float((qtop-Y[i])*(1/a-1/b)))
        penalty+=float(D)*(float(right*(1/a-1/b))-log(float(b/a)))
        eta+=log(float((Y[i]-a)/(Y[i]-b)))-float((b-a)/qtop)
        if b==right:
            gaps.append((float(start),float(b),float(qtop)))
            start=None
            checks['gaps']+=1
            if ninside>1: checks['hidden']+=1
    assert start is None and gaps
    assert sum(b-a for a,b,_ in gaps)<.5+1e-14
    close(float(R),sfint-penalty-float(d))
    H=1.
    I=0.
    for a,b,Q in reversed(gaps):
        x=a/Q
        y=log1p((b-a)/a)
        Ha=H*exp((a-b)/Q)+quad(lambda v:exp(-x*expm1(v)),0,y)/Q
        I+=a*Ha-b*H+Q*(H-Ha)+y
        H=Ha
    Vg=float(T)*exp(fsum((b-a)/Q for a,b,Q in gaps))
    close(float(V-c[0]),Vg*float(1+M/T)*exp(eta))
    Ds=float(s[h]-(1-d/h))
    D1=float(h-d-uh)
    tf,hf,df,m=float(t),float(h),float(d),float(M)
    L=Ds*tf+D1*(tf/hf+1-H)
    st=I-df*(H-1)+L
    close(sum(b-a for a,b,_ in gaps),tf)
    assert tf/hf+1-H>=-1e-10 and Vg*H/4.04>tf
    assert sfint-st<=float(t/T)*delta+2e-10
    assert float(t/T)*delta<=penalty+tf*eta+2e-10
    z=min(hf,2*df*tf/(tf+df*(H-1)))
    B=tf/z+1-H
    assert L<=m*(1-df/z)*B+2e-10
    d0=(Vg-1)/4.04
    coef=Vg/(4.04*float(T))
    dn=d0+coef*m
    high=I-dn*H+m*(1-dn/z)*B
    assert float(R)<=high+2e-10
    checks['samples']+=1

def finite_tests():
    rng=Random(648118)
    for n in range(3,13):
        for trial in range(100):
            v=rng.randint(60,160)
            low=rng.randrange(4) if trial%5==0 else 0
            C=[low]+sorted(rng.sample(range(5,v),n-1))
            w=[rng.randint(2,30) for _ in C]
            w[0]+=trial%7*sum(w)//4
            finite(w,C,v,F(trial%4,200))
    # All positive costs have the same profit in the next series.
    from math import factorial
    for n in range(3,20):
        v=factorial(3*n)
        C=[0]+[v-v*(2*n-1)//(2*n+i) for i in range(1,n)]
        finite([2*n]+[1]*(n-1),C,v,F(0))
    for tag in ('hidden','initial_gap','initial_mean','positive_minimum','gaps','extra'):
        assert checks[tag]>5,(tag,checks)
    print('PASS rational bids and scores, gap and mean comparisons',sorted(checks.items()))

if __name__=='__main__':
    if not __debug__: raise ValueError('enable assertion checks')
    checks=Counter()
    finite_tests()
