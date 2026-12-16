"""Exact finite regression checks for TRUE-RADIAL.md (not its proof).

Run Python 3.10+ with assertions enabled. No third-party dependencies.
Checks physical bid losses, the signed-residue expansion, stationarity brackets,
and an exact rational instance of the global displacement inequality.
"""
from fractions import Fraction as F
from math import prod
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

def verify(a):
    m=len(a)
    P=[F(1)]
    p=[F(0)]
    for t in a:
        assert 0<t<1
        P.append(P[-1]*(1-t))
        p.append(p[-1]+t)
    q=P[m]
    f=[q]+[q*a[i-1]/P[i] for i in range(1,m+1)]
    CDF=[q/u for u in P]
    assert sum(f)==1
    A=p[m]
    d1=1/q-1
    d0=d1-A
    assert d0>0

    # Build the actual tree at x=1/2 by money-unit formulas. Record each
    # coordinate b and each weight rational function as a constant divided
    # by a product of distinct linear factors. No sign recursion used here.
    x=F(1,2)
    c=[F(0)]+[1-t*x for t in P[1:]]
    M=sum(w*t for w,t in zip(f,c))
    def gain(v):
        return sum(w*max(0,v-t) for w,t in zip(f,c))
    nodes=[(F(1),F(1),F(1),())]
    for u,w,g,path in nodes:
        for i in range(1,m+1):
            if c[i]>=u:
                break
            v=c[i]-a[i-1]*(u-c[i])/(1-a[i-1])
            assert 0<v<c[i] and v>=c[i-1]
            b=2*gain(v)/q-1
            assert b>=0 and (not path or b<path[-1])
            gg=g*2*f[i]*(u-c[i])/q
            ww=w*f[i]*(u-c[i])/gain(v)
            den=path+(b,)
            assert ww==gg/prod(1+t for t in den)
            nodes.append((v,ww,gg,den))
    assert len(nodes)==1+(1<<(m-1))
    nonroot=nodes[1:]
    poles=sorted({path[-1] for _,_,_,path in nonroot})
    assert poles[0]==0 and poles[-1]==p[m-1]

    # Check the true best-reserve welfare against direct bid optimization at
    # every endpoint, each intervening open cell, and above the largest type.
    L=sum(w*gain(v) for v,w,_,_ in nonroot)
    B=1+M*sum(w for _,w,_,_ in nonroot)
    assert B+L==sum(w*(gain(v)+M) for v,w,_,_ in nodes)
    def loss(v,R):
        profit,negative_gain=max([(F(0),F(0))]+[
            ((v-max(R,c[i]))*CDF[i],
             -sum(f[j]*(v-c[j]) for j in range(i+1)))
            for i in range(m+1) if max(R,c[i])<v and
            (i==m or R<c[i+1])])
        return gain(v)+negative_gain
    cuts=set(c)
    for v,_,_,_ in nodes:
        cuts.add(v)
        for i in range(1,m+1):
            if c[i]>=v:break
            for j in range(i):
                R=v-(v-c[i])*CDF[i]/CDF[j]
                if c[j]<=R<c[j+1]:
                    cuts.add(R)
    cuts=sorted(cuts)
    probes=cuts+[(u+v)/2 for u,v in zip(cuts,cuts[1:])]+[max(cuts)+1]
    assert min(sum(w*loss(v,R) for v,w,_,_ in nodes) for R in probes)==L

    # Direct partial fractions: separately sum every complete path.
    H={t:F(0) for t in poles}
    G={t:F(0) for t in poles}
    for v,w,g,path in nonroot:
        for pay,den in ((H,path),(G,path[:-1])):
            for t in den:
                pay[t]+=g/prod(u-t for u in den if u!=t)
    @lru_cache(None)
    def signed(b,t):
        i=max(j for j,v in enumerate(p) if v<=b)
        h=P[i]*(1+p[i]-b)
        L=b-1+h
        top=F(1)
        for j in range(1,i+1):
            if b==p[j]:continue
            g=a[j-1]*(1-h/P[j])
            u=p[j]-g
            assert 0<=u<b<=t
            v,w=signed(u,t)
            top-=g*v/(t-u)
            L-=g*w/(t-u)
        return top,L
    last=F(0)
    for t in poles:
        h,e=signed(t,t)
        weight=sum(g/prod(j-t for j in path[:-1]) for _,_,g,path in nonroot if path[-1]==t)
        assert H[t]==weight*h and G[t]==weight*e
        assert h>0 and e>=0
        if t<=1:
            assert e/h>=last
            last=e/h
    assert G[0]==0
    def value(r):
        H0=sum(H[t]/(r+t) for t in poles)
        G0=A+sum(G[t]/(r+t) for t in poles)
        Hp=-sum(H[t]/(r+t)**2 for t in poles)
        Gp=-sum(G[t]/(r+t)**2 for t in poles)
        N=(1+r)/q+(d0+d1*r)*H0
        Np=1/q+d1*H0+(d0+d1*r)*Hp
        return N/G0,(Np*G0-N*Gp)/(G0*G0),G0
    assert value(F(1))[0]==B/L
    lo=F(1)
    hi=F(1)
    while value(lo)[1]>=0:lo/=2
    while value(hi)[1]<=0:hi*=2
    for _ in range(16):
        mid=(lo+hi)/2
        if value(mid)[1]<0:lo=mid
        else:hi=mid
    assert value(lo)[1]<0<=value(hi)[1]
    # Since kappa<=K(lo) and r0 in [lo,hi], taking the larger endpoint
    # distance gives a sufficient test of the displacement bound at r.
    for r in [F(1,16),F(1),F(4)]:
        val,_,g=value(r)
        delta=max(abs(r-lo),abs(r-hi))
        assert g*(val-value(lo)[0])>=delta**2/(q*(r+d0/d1))
    print("PASS m",m,"nodes",len(nodes),"reserve probes",len(probes),
          "poles",len(poles),"stationary r bracket",lo,hi)

for sample in [
    [F(1,4)],
    [F(1,5),F(1,3)],
    [F(1,3),F(2,5),F(4,7),F(3,8)],
    [F(i,100) for i in (6,7,8,9,10,10)],
    [F(i,10) for i in (3,4,5,6,7,8)],
]:
    verify(sample)
