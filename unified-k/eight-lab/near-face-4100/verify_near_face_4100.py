#!/usr/bin/env python3
"""Exact improved elementary-symmetric transport bound."""
from fractions import Fraction as Q
from math import comb


def compute(unit, epsilon, relative=False):
    K=Q(204903,45097)
    delta=Q(231,50)-K
    assert unit%512==0
    lo_tick,hi_tick = 177*unit//512,403*unit//512
    minimum=None
    counts=0
    for j in range(lo_tick,hi_tick):
        a,b=Q(j,unit),Q(j+1,unit)
        P=(1-a/7)**-7
        assert P<K+1
        R=max(Q(19,1000),(P-1-b)/(K+1-P))
        Gmax=min((1+b/7)**7-1,b+Q(3,14)*b**2)
        V=(1+b/6)**6+sum((d-1)*comb(7,d)*(b/7)**d for d in range(2,8))/R
        width=b*epsilon if relative else epsilon
        margin=delta*(a-width)-K*width*(V+Gmax/R)
        minimum=margin if minimum is None else min(minimum,margin)
        counts+=1
    assert counts==hi_tick-lo_tick
    return minimum,counts


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    fixed,fn=compute(4096,Q(1,4100))
    relative,rn=compute(512,Q(1,1500),relative=True)
    assert fn==1808 and fixed>Q(6,100000)
    assert rn==226 and relative>Q(82,100000)
    print("PASS 1808 slabs: every hazard > 1/4100, margin > 6/100000")
    print("PASS 226 slabs: every hazard > A/1500, margin > 82/100000")


if __name__=="__main__":
    main()
