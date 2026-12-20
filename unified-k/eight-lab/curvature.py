"""Orthant-wise lower bounds for the Taylor quadratic form."""
from itertools import product
from direct_box import evaluate, Q, SCALE, norm, CENTER

def positive(M):
    # Fraction-free symmetric elimination, positive leading minors.
    prev=1
    for k in range(8):
        pivot=M[k][k]
        if pivot<=0:
            return False
        for i in range(k+1,8):
            for j in range(i,8):
                M[i][j],rem=divmod(pivot*M[i][j]-M[k][i]*M[k][j],prev)
                assert rem==0
        prev=pivot
    return True

def test(mid,r):
    H=evaluate(r).H
    available=mid.v.lo-r*sum(map(norm,mid.g))
    shift=int(available/(4*r*r))-1
    assert shift>0
    for tail in product([-1,1],repeat=7):
        sign=(1,)+tail
        M=[[(H[i][j].lo if sign[i]==sign[j] else H[i][j].hi)
            + (shift if i==j else 0) for j in range(8)] for i in range(8)]
        if not positive(M):
            return False
    return True

if __name__=='__main__':
    if not __debug__: raise RuntimeError('enable assertions')
    mid=evaluate(Q(0))
    for n in [1200]:
        r=Q(1,n)
        assert all(r<x<1-r for x in CENTER)
        assert test(mid,r)
        print("PASS direct curvature",r,128)
