"""Interval bounds for the support cost of a randomized reserve policy.

Finite rows read the integer enclosures in ACCURATE. The asymptotic
coefficient is computed from LIMIT with no finite table input.
"""
from pathlib import Path
from csv import DictReader
from math import prod
import argparse
from limit import (I,ZERO,ONE,UNIT,display,req,expand,rat,rng,endpoints,
                   Profile,sqrt)
from rarity import logpos

data=Path(__file__).resolve().parents[1]/'results'

def second():
    p=Profile(endpoints())
    Z=p.integrate(p.r,p.Q,512)
    b=Z/sqrt(p.jet(p.r,1)[0])
    h=p.r/b**3
    J=128
    avg=sum((logpos(j*UNIT)/(1<<j) for j in range(1,J+1)),ZERO)
    avg+=I(0,((J+2)*UNIT/(1<<J)).hi)
    diff=logpos(h)-avg
    req(h.lo>2*ONE and diff.lo>0,'second coefficient')
    print('h(r)',display(h,24))
    print('mean log gap',display(avg,24))
    print('asymptotic displacement',display(diff,24))

def bounds_for(tex,inputs):
    k=int(tex['k'])
    m=k-1
    radius=rat(tex['radius']).hi
    def value(u):
        return expand(sum((I.hex(t) for t in u.split(',')),ZERO),radius)
    r,*w=map(value,inputs)
    req(len(w)==m and all(0<x.lo<x.hi<ONE for x in w),'trial')
    a=[ZERO]+w
    rho=[v/(1-v) for v in a]
    P=[UNIT]
    for x in w:P.append(P[-1]*(1-x))
    c=[ZERO]+[1-p/(1+r) for p in P[1:]]
    f=[P[m]]+[P[m]*a[j]/P[j] for j in range(1,m+1)]
    M=sum((t*x for t,x in zip(c,f)),ZERO)
    g=rng(tex['welfare_lo'],tex['welfare_hi'])
    lam=1-g
    bounds=[ZERO,ZERO,ZERO,ZERO]
    checked=[0]
    margin=[ONE*10**30]
    def charge(B,rows):
        if not rows:return
        # Each row contains a_b^+ and A_b in the parent's scale.
        lower=sum((x for x,y in rows),ZERO)
        fees=sum((y for x,y in rows),ZERO)
        R=B/fees
        req(R.lo>ONE,'simple construction')
        margin[0]=min(margin[0],R.lo)
        n=len(rows)
        bounds[2]+=n/logpos(R)
        l=I(R.lo)
        u=B/I(max(y.hi for x,y in rows))
        if n>1:
            # Staggered construction. Product R*(1-(R-1)c_i) >= 1.
            lo,hi=l.lo,u.hi+ONE
            for _ in range(55):
                z=I((lo+hi)//2)
                fact=[1-(z-1)*y/B for x,y in rows]
                if all(t.lo>0 for t in fact) and (z*prod(fact)).lo>ONE:lo=z.lo
                else:hi=z.lo
            l=I(lo)
        bounds[3]+=n/logpos(l)
        for x,y in rows:
            bounds[0]+=1/logpos(B/x)
            bounds[1]+=1/logpos((B-lower+x)/x)
    def node(v,l,at_cost,root=False):
        # l=last positive cost strictly below v.  at_cost is zero or l+1.
        checked[0]+=1
        req(c[l].hi<v.lo,'active costs')
        if not root and not at_cost:req(v.hi<c[l+1].lo,'no higher active cost')
        E=f[0]*v
        grad=f[0]
        val=ZERO
        source=ZERO
        nextL=ZERO
        nextR=ZERO
        rows=[]
        for i in range(1,l+1):
            cost=f[i]*(v-c[i])
            if root:
                b=c[i-1] if i>1 else r/(1+r)
                t=node(b,max(0,i-2),i-1)
            else:
                b=c[i]-rho[i]*(v-c[i])
                t=node(b,i-1,0)
            y,dyplus,dyminus,flow=t
            E+=cost
            grad+=f[i]
            val+=cost*y
            source+=f[i]*y
            nextL+=cost*rho[i]*dyplus
            nextR+=cost*rho[i]*dyminus
            rows.append((cost*rho[i]*dyplus,cost*rho[i]*flow))
        if root:
            req((source-lam-nextL).lo>0,'root slack')
            req(val.lo<=lam.hi and val.hi>=lam.lo,'root identity')
            charge(source-lam,rows)
            return
        y=g+(val-lam*M)/E
        d0=((g-y)*grad+source-nextL)/E
        d1=((g-y)*grad+source-nextR+(g*f[at_cost] if at_cost else 0))/E
        req(y.lo>0 and y.hi<ONE and min(d0.lo,d1.lo)>0,'derivatives')
        charge(E*d0+nextL,rows)
        return y,d1,d0,d1+nextR/E
    node(UNIT,m,0,True)
    req(checked[0]==1+2**(m-1),'path count')
    a,b,c,d=bounds
    req(0<a.lo<=b.hi and b.lo<d.hi and d.hi<=c.hi+100,'bracket')
    print('k',k,'contacts',checked[0]-1,'min R lower',display(I(margin[0]),5),
          'simple',display(a,7),display(c,7),'improved',display(b,7),display(d,7),
          'relative span',display(d/b-1,7),flush=True)

def finite():
    rows={int(r['k'])-1:r for r in DictReader(open(data/'accurate.tsv'),delimiter='\t')}
    centers={int(m):values for m,*values in map(str.split,open(data/'accurate-centers.txt'))}
    for m in range(7,14):bounds_for(rows[m],centers[m])

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--finite',action='store_true')
    ap.add_argument('--limit',action='store_true')
    args=ap.parse_args()
    if not args.finite:second()
    if not args.limit:finite()
    print('PASS randomized reserve bounds')
