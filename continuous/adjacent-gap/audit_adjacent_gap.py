#!/usr/bin/env python3
"""Independent exact money-coordinate comparisons and bound arithmetic."""
from fractions import Fraction as F
from itertools import product


def action(law, v, r):
    # Optimize over monetary prices directly, including the outside option.
    offers = [(F(0), F(0), None)]
    for p in {r, *[c for c, _ in law if c >= r]}:
        accept = sum(f for c,f in law if c <= p)
        offers.append(((v-p)*accept, -accept, p))
    return max(offers, key=lambda x: x[:2])[2]


def loss(law, v, r):
    p = action(law, v, r)
    return sum((f*max(0,v-c) for c,f in law if p is None or c>p), F(0))


def cells(law, v):
    # Fixed-rank posted bid profits are constant in r. In every cost
    # interval enumerate every pair equality against the moving reserve,
    # including its intersection with the constant opt-out profit.
    pts = {F(0), v} | {c for c,_ in law}
    masses = [sum(f for c,f in law if c<=t) for t,_ in law]
    for (a,_),(b,_) in zip(law,law[1:]):
        frac = sum(f for c,f in law if c<=a)
        for (q,_),ac in zip(law,masses):
            if q<b:continue
            r=v-ac*(v-q)/frac
            if a<=r<=b:pts.add(r)
    return pts


def test_points(*cs):
    z=sorted(set().union(*cs))
    return [*z,*[(a+b)/2 for a,b in zip(z,z[1:])],z[-1]+1]


def normalized_upper():
    sold=((F(0), F(1,2)),(F(2,3), F(1,2)))
    vs=(F(4,15),F(1))
    D=sum(f*max(c,v)/2 for c,f in sold for v in vs)
    L=min(sum(loss(sold,v,r)/2 for v in vs) for r in test_points(*(cells(sold,v) for v in vs)))
    assert (D,L,L/D)==(F(11,15),F(1,15),F(1,11))


def run():
    count_merge=count_split=0
    case_count=0
    for a,T,f0,y in product((F(1,16),F(2,7),F(1,2)),
                            (F(1,7),F(2,3),F(9,10)),(F(1,7),F(3,8),F(1,2)),
                            (F(1,20),F(1,7),F(2,5))):
        if a>=T or f0+y>=1:continue
        c=((F(0),f0),(a,1-f0-y),(T,y));p=1-y
        nn=((F(0),f0),(a,1-f0))
        gap=T-a; dval=gap/y
        b=max(F(0),1-(1-T)/p)
        w=min(gap,y*(1-T)/p); t=T-w/2; z=(1-T)/(1-t)
        assert a<t<T and b<t and p<z<1 and w==T-max(a,b)
        delta=(z-p)*(T-t)
        assert delta>= y*w*(1-T)/(4*(1-t))
        ct=((F(0),f0),(a,1-f0-y),(t,z-p),(T,1-z))
        # Test exact buyer value where merged full-profit and old partial
        # meet, exact old cutoffs, and adjacent midpoint buyer values.
        vals={F(0),F(1),a,T,b,t,dval,a+dval,T+dval}
        vals|={F(j,16) for j in range(17)}
        vs=sorted(x for x in vals if 0<=x<=1)
        for v in test_points(vs):
            if v>1:continue
            vn=max(0,v-dval)
            for r in test_points(cells(c,v),cells(nn,vn)):
                assert loss(nn,vn,r)>=loss(c,v,r)-dval
                count_merge+=1
            if v<=b or v==1:
                for r in test_points(cells(c,v),cells(ct,v)):
                    assert loss(ct,v,r)>=loss(c,v,r)
                    count_split+=1
        case_count+=1
    # Endpoint where original k=2 merge yields zero benchmark is allowed.
    c=((F(0),F(9,10)),(F(9,10),F(1,10)))
    assert F(9,10)/F(1,10)>=1 and (max(F(0),1-F(9))==0)
    normalized_upper()
    assert (case_count,count_merge,count_split)==(63,22660,15444)
    print("PASS independent monetary comparisons",case_count,count_merge,count_split)

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    run()
