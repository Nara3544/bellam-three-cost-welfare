#!/usr/bin/env python3
"""Independent finite Fraction regression of the all-radial tube anchors."""
from fractions import Fraction as F
from random import Random

if not __debug__:
    raise RuntimeError("assertions are required")

def prod(xs):
    out = F(1)
    for x in xs:
        out *= x
    return out


def tree(a):
    """Independent coordinate walk. Path multiplicities are preserved."""
    P = [F(1)]
    p = [F(0)]
    for u in a:
        P.append(P[-1]*(1-u))
        p.append(p[-1]+u)
    rows = []

    def go(h, raw, ancestors, parent_rank):
        for j in range(1,parent_rank):
            if h >= P[j]:
                continue
            u = a[j-1]
            child = P[j-1]-u*h/(1-u)
            gain = u*(1-h/P[j])
            b = 1-child+sum(a[i-1]*max(F(0),1-child/P[i])
                            for i in range(1,len(P)))
            assert F(0) <= b and (not ancestors or b < ancestors[-1])
            assert b == p[j]-gain
            rows.append((raw*gain,ancestors,b))
            go(child,raw*gain,ancestors+(b,),j)
    go(F(0),F(1),(),len(P))
    return p,P,rows


def true_value(a,K,r,q,rows):
    A = sum(a)
    C = (1+r)*q
    d = (q-1)*(1+r)-A
    g=h=gp=hp=F(0)
    for raw,anc,b in rows:
        w = raw/prod(r+x for x in anc)
        dw = -w*sum((1/(r+x) for x in anc),start=F(0))
        g += w
        gp += dw
        h += w/(r+b)
        hp += (dw-w/(r+b))/(r+b)
    return C+d*h-K*g,q+(q-1)*h+d*hp-K*gp


S=1<<42
K=F(204903,45097)
C=[F(x,10000) for x in (476,598,692,761,813,858,898)]
P=[F(x,10**8) for x in (4628405,5774758,6655780,7304271,7801693,8212345,11112145)]
DATA=[
    (F(0),F(1,8),399864844253),
    (F(1,8),F(1,4),400327358543),
    (F(1,4),F(1,2),401021129979),
    (F(1,2),F(1),402639929997),
]

def main():
    for left,right in zip(DATA,DATA[1:]):
        assert left[1]==right[0]
    assert DATA[0][0]==0 and DATA[-1][1]==1
    rng=Random(961228)
    points=leaf=0
    for t0,t1,raw in DATA:
        r0=F(raw,S)
        assert r0>0
        for j in range(21):
            theta=[t0,(t0+t1)/2,t1][j] if j<3 else t0+(t1-t0)*F(rng.randrange(65),64)
            dz=[F(rng.randrange(-16,17),16*5000) for _ in C]
            a=[c+theta*(p-c)+d for c,p,d in zip(C,P,dz)]
            _,P0,rows=tree(a)
            Q=1/P0[-1]
            A=sum(a)
            D,B=true_value(a,K,r0,Q,rows)
            t=1-A/(Q-1)
            assert t>0 and Q>abs(B)
            q=Q-abs(B)
            k=(r0+t)/(4*q)
            assert D-k*B*B>0
            for r in (r0,F(1,100000),F(1,10),F(1),F(50)):
                ee=D+B*(r-r0)+(Q-B)*(r-r0)**2/(r+t)
                value,_=true_value(a,K,r,Q,rows)
                assert value>=ee>=D-k*B*B>0
                points+=1
            leaf+=1
    print(f"PASS {len(DATA)} joined theta intervals, {leaf} exact hazard anchors, {points} positive radius comparisons")

if __name__=="__main__":
    main()
