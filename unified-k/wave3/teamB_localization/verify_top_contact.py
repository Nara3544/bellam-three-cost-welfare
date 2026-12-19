"""Rational regression: integrate actual bids and compare to the cell charge."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import accumulate
from random import Random

rng=Random(210)
K=Q(91,20)
counts=[0,0,0,0]
one=Q(1)
if not __debug__:
    raise RuntimeError("Assertions required")

def check(m,p,r,strip):
    a=[Q(0)]+[Q(rng.randrange(3,9),100) for _ in range(m)]
    P=[one,*accumulate((1-y for y in a[1:]),lambda u,v:u*v)]
    q=P[-1]
    F=[q/u for u in P]
    f=[q]+[F[i]-F[i-1] for i in range(1,m+1)]
    x=Q(4,5)
    s=1-x
    y=x*(Q(199,200) if strip else one)
    z=[Q(0)]+[1-P[i]*(x if i<p else y) for i in range(1,m+1)]
    c=z.copy()
    for i in range(p,r):
        c[i]=z[i]+Q(rng.randrange(1,100),100)*(z[r]-z[i])
        if i>p and c[i]<=c[i-1]:
            c[i]=(c[i-1]+z[r])/2
    for i in range(r+1,m+1):
        c[i]=z[i]+Q(rng.randrange(0,3),100)*P[i]
        z[i]=c[i]
    assert all(c[i]<c[i+1] for i in range(m))
    M=sum(u*t for u,t in zip(f,z))
    if sum(u*t for u,t in zip(f,c))>=q*K*s:return
    @lru_cache(None)
    def n(v):
        if v>z[r]:return n(z[r])
        E=q*v
        kids=Q(0)
        for i in range(1,r+1):
            if v<=z[i]:break
            g=f[i]*(v-z[i])
            E+=g
            kids+=g*n(z[i]-g/F[i-1])
        return max(0,K+(kids-M)/E) if E else Q(0)
    def loss(cost,v):
        # All changes in bid rank occur at a cost or a reserve/cost tie.
        pts={Q(0),v}
        for i,t in enumerate(cost):
            if t<v:
                pts.add(t)
                for j in range(i):
                    b=v-F[i]*(v-t)/F[j]
                    if cost[j]<b<cost[j+1]:pts.add(b)
        gain=sum(u*max(0,v-t) for u,t in zip(f,cost))
        mean=sum(u*t for u,t in zip(f,cost))
        result=(K+1)*gain-(mean+gain)
        pts=sorted(pts)
        for l,h in zip(pts,pts[1:]):
            R=(l+h)/2
            j=max(i for i,t in enumerate(cost) if t<=R)
            win=max(range(j,m+1),key=lambda i:F[i]*(v-max(R,cost[i])))
            traded=sum(f[i]*(v-cost[i]) for i in range(win+1))
            result-=(n(h)-n(l))*traded
        if v==1:result-=(K+1-n(v))*gain
        return result
    prev=1-y*P[p-1]
    budget=Q(0)
    for i in range(p,r):
        delta=n(z[i])-n(prev)
        assert delta>0
        budget+=q*y*delta*sum(a[i+1:r+1])
        prev=z[i]
    assert loss(z,one)-loss(c,one)>=budget>0
    counts[0]+=1
    counts[1]+=int(strip)
    counts[2]+=int(r<m)
    for v in [s,*c[1:],*z[p:r],*(s+(c[-1]-s)*j/9 for j in range(1,9))]:
        assert loss(z,v)-loss(c,v)>=-budget*(v-s)/(1-v)
        counts[3]+=1

for _ in range(100):
    m=rng.randrange(4,9)
    p=rng.randrange(1,m)
    check(m,p,rng.randrange(p+1,m+1),p>1 and rng.randrange(2))
assert min(counts)>0
print("PASS sellers, strip, later ranks, low comparisons:",*counts)
