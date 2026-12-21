#!/usr/bin/env python3
if not __debug__:
    raise RuntimeError("run without -O")
from fractions import Fraction as F
from random import Random
r=Random(42209)
# Compare literal adverse prefix success by crossing cutoffs.
count=0;missing=0
for _ in range(150):
    n=r.randint(3,9)
    c=[F(0)]+[F(i,30) for i in sorted(r.sample(range(1,25),n-1))]
    l=r.randint(1,n-2)
    mass=[r.randint(1,20) for i in c]
    S=sum(mass);mass=[F(i,S) for i in mass]
    collapse=[sum(mass[:l+1])]+[F(0)]*l+mass[l+1:]
    def FF(p,f):return sum(y for x,y in zip(c,f) if x<=p)
    def bid(R,v,f):
        cand=sorted({R,*{x for x in c if x>=R}})
        best=max((v-p)*FF(p,f) for p in cand)
        assert best>0
        return min(p for p in cand if (v-p)*FF(p,f)==best)
    for nv in range(5,12):
        v=F(nv,10)
        for nr in range(16):
            R=F(nr,40)
            p1=bid(R,v,mass);p2=bid(R,v,collapse)
            for j in range(l+1,n):
                if c[j]<v and p1<c[j]:
                    assert p2<c[j]
                    missing+=1
                count+=1
print("PASS literal bid monotone tests",count,missing)
# Finite independent signed telescope, with rational trees that are not claimed attained.
checks=0
for _ in range(150):
    n=12
    par=[r.randrange(i) for i in range(1,n)]
    g=[F(r.randint(1,30),100) for _ in par]
    L=[F(1)]+[F(n-i+15,29) for i in range(1,n)]
    Delta=[F(0)]+[F(n-i,1000) for i in range(1,n)]
    muc=max(Delta)+F(1,100)
    d=F(1,10);k=F(403,100);kbar=F(456,100)
    d1=d-muc
    lc=[x+y for x,y in zip(L,Delta)]
    w=[F(1)]+[F(0)]*(n-1)
    wc=w.copy()
    for i,j in enumerate(par,1):
        w[i]=w[j]*g[i-1]/L[i]
        wc[i]=wc[j]*g[i-1]/lc[i]
    nv=[F(0)]*n
    for i in range(n-1,0,-1):
        nv[i]=(kbar*lc[i]-d1+sum(g[j-1]*nv[j] for j in range(i+1,n) if par[j-1]==i))/lc[i]
    score=sum(g[i-1]*nv[i] for i in range(1,n) if par[i-1]==0)
    G=sum(w[i]*L[i] for i in range(1,n));W=sum(w[1:])
    Gc=sum(wc[i]*lc[i] for i in range(1,n));Wc=sum(wc[1:])
    assert score==kbar*Gc-d1*Wc
    assert score==kbar*G-d*W+sum(w[i]*(muc+(kbar-nv[i])*Delta[i]) for i in range(1,n))
    checks+=1
g=F(45436,10000)-F(4481460,10**6)
assert g==F(3107,50000)
assert g/(F(45436,10000)*F(548146,10**5))>F(1,401)
print("PASS exact fixed-topology telescope and k9 gap floor",checks)

# Verified lower ratio pins, rounded downward, and conservative mass floors.
ratio_bounds = [F(i, 10**17) for i in (
    83065234636779748, 82575523973809726,
    82224527686805553, 81961228086382037,
)]
from math import factorial
exp1_lower = F(19, 7)
assert sum(F(1, factorial(n)) for n in range(6)) > exp1_lower
Kplus = F(4481460, 10**6)
U9 = F(817566823906909671, 10**18)
assert U9 / (1 - U9) < Kplus
for ratio, denom in zip(ratio_bounds, (24, 38, 65, 148)):
    Kbar = ratio / (1 - ratio)
    assert Kbar > Kplus
    assert exp1_lower * (Kbar - Kplus) / (Kbar * (Kplus + 1)) > F(1, denom)
print("PASS exact support-count mass floors: 1/24 1/38 1/65 1/148")
