#!/usr/bin/env python3
"""Rational exclusion of a positive contribution from the initial costs."""
from collections import Counter
from fractions import Fraction as F
from math import isqrt
from block import S, at, fields, price, excess, exponential

K=F(101,25)

def lower(u):
    return F(u.l,S)

def exclude(r,s,a,b):
    # box r..s, a..b in the coordinates r,A
    if (excess(s,a)-at(K*s)).l>0:
        return 'inactive'
    c=lower(exponential(a)[0]/K)
    assert c>0
    if (price(r,a)-at(K*(b*(1+b/4)+b/(4*c)))).l>0:
        return 'C'
    if not r: return
    H=lower(fields(s,a)[0])
    p=lower(excess(r,a)/K)
    w=(H-1)/(2*b)
    u=w+c*H/b
    assert p>0 and w>=0 and u>0
    if s*s*u<=p:
        cost=p/s+u*s
    else:
        cost=F(2*isqrt((S*S*p*u)//1),S)
    B=1+w*p-cost
    if B<=0: return 'B'
    extra=K*b*B**2/(4*c)
    G=at(b)+fields(r,b)[1]
    if (price(r,a)+excess(r,a)*at(H-1)-K*G-at(extra)).l>0:
        return 'T'

def cover():
    ct=Counter()
    def walk(r,s,a,b,depth):
        reason=exclude(r,s,a,b)
        if reason:
            ct[reason]+=1
            return depth
        assert depth<60,(r,s,a,b)
        if 4*(s-r)>b-a:
            x=(r+s)/2
            boxes=((r,x,a,b),(x,s,a,b))
        else:
            x=(a+b)/2
            boxes=((r,s,a,x),(r,s,x,b))
        return max(walk(*box,depth+1) for box in boxes)
    depth=walk(F(0),F(24),F(1,10),F(2),0)
    print('PASS augmented block with positive benefit impossible K <=',K,
          'depth',depth,'leaves',sum(ct.values()),'reasons',sorted(ct.items()))

if __name__=='__main__':
    if not __debug__: raise ValueError('enable assertion checks')
    cover()
