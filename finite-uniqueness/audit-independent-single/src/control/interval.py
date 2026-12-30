#!/usr/bin/env python3
"""Exclude a singular point. Python >= 3.8, integer fractions only."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt

S = 10**10

def lo(x):
    return F((x*S)//1, S)

def root(x):
    return F(isqrt((x*S*S)//1), S)

@lru_cache(None)
def log_pair(x):
    assert 1 <= x <= 5
    z = (x-1)/(x+1)
    n = 18
    a = 2*sum(z**i/i for i in range(1, 2*n, 2))
    b = a + 2*z**(2*n+1)/((2*n+1)*(1-z*z))
    return lo(a), -lo(-b)

def negexp(x):
    assert x >= 0
    # e^(-x) lies between the polynomials of degrees 15 and 16.
    s = u = F(1)
    for i in range(1, 16):
        u *= -x/i
        s += u
    return max(F(0),lo(s)), min(F(1),-lo(-(s-u*x/16)))

def exclude(v,w,h,j,K,m,strong):
    d = (v-1)/K
    z = 1-root(v*h/K)
    if z < 0 or z*z < d:
        return 'basic'
    ell = (1+(v-1)*h)/K
    T = negexp(ell)[1]
    if strong and T*z*z + w*z**4/2 < d:
        return 'improved'
    if T*j < 1:
        return 'T'
    A = ell + log_pair(v)[0]
    q = (1-T)/(ell+log_pair(w)[1])
    if T-q < d:
        return 'alpha'
    assert 1-q*(1+A) >= 0 and q > 0
    f,g = negexp(A/m)
    bound = f**m + sum(f**i*(1-g)/(1-q*(1+A*F(2*m-2*i-1,2*m)))
                       for i in range(m))
    if bound > j:
        return 'Jensen'

def cover(K,m,strong):
    stats = Counter()
    def walk(v,w,h,j,depth):
        reason = exclude(v,w,h,j,K,m,strong)
        if reason:
            stats[reason] += 1
            return depth
        assert depth < 48
        if 12*(w-v) >= j-h:
            p = (v+w)/2
            children = ((v,p,h,j),(p,w,h,j))
        else:
            p = (h+j)/2
            children = ((v,w,h,p),(v,w,p,j))
        return max(walk(*child,depth+1) for child in children)
    depth = walk(F(1),F(5),F(1),F(5),0)
    print('PASS no singular point K <=',K,'strengthened',strong,
          'm',m,'leaves',sum(stats.values()),'depth',depth,
          'reasons',sorted(stats.items()))

if __name__ == '__main__':
    if not __debug__:
        raise ValueError('enable assertion checks')
    cover(F(101,25),8,False)
    cover(F(41,10),4,True)
