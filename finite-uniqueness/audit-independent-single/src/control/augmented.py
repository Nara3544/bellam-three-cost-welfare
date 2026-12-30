#!/usr/bin/env python3
"""The augmented objective with an initial group of costs. Fraction-only cover."""
from collections import Counter
from fractions import Fraction as F
from interval import root, negexp, log_pair

K=F(101,25)
k=1/K

def exclude(v,w,h,j,m):
    d0=(v-1)*k
    if h>K: return 'basic'
    # upper bound for D(h) solving L(D)=h
    D=((1-k*h)/(1+root(1+(h-1)*(1-k*h))))**2
    L=(1-root(d0))**2/(k+d0)
    if d0>D or L<h: return 'basic'
    ell=k+d0*h-(D-d0)*(L-h)/4
    assert ell>0
    T=negexp(ell)[1]
    if T*j<1: return 'T'
    A=ell+log_pair(v)[0]
    q=(1-T)/(ell+log_pair(w)[1])
    if T-q<d0: return 'alpha'
    assert 1-q*(1+A)>=0 and q>0
    f,g=negexp(A/m)
    b=f**m+sum(f**i*(1-g)/(1-q*(1+A*F(2*m-2*i-1,2*m))) for i in range(m))
    if b>j: return 'Jensen'

def cover(m):
    stats=Counter()
    def walk(v,w,h,j,depth):
        reason=exclude(v,w,h,j,m)
        if reason:
            stats[reason]+=1
            return depth
        assert depth<48,(v,w,h,j)
        if 12*(w-v)>=j-h:
            p=(v+w)/2
            children=((v,p,h,j),(p,w,h,j))
        else:
            p=(h+j)/2
            children=((v,w,h,p),(v,w,p,j))
        return max(walk(*child,depth+1) for child in children)
    depth=walk(F(1),F(5),F(1),F(5),0)
    print('PASS augmented singular exclusion K <=',K,'m',m,
          'leaves',sum(stats.values()),'depth',depth,'reasons',sorted(stats.items()))

if __name__=='__main__':
    if not __debug__: raise ValueError('enable assertion checks')
    cover(8)
