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
    assert all((v.lo,v.hi)==(H[j][i].lo,H[j][i].hi)
               for i,row in enumerate(H) for j,v in enumerate(row))
    count=0
    shift=int(available*9/(40*r*r))
    assert shift>0
    for tail in product([-1,1],repeat=7):
        sign=(1,)+tail
        M=[[(H[i][j].lo if sign[i]==sign[j] else H[i][j].hi)
            + (shift if i==j else 0) for j in range(8)] for i in range(8)]
        if not positive(M):
            return False
        count+=1
    bound=(available-4*shift*r*r)/SCALE
    assert count==2**(len(H)-1) and bound>0
    print("radius",r,"orthants checked",count,"residual floor (trillionths)",bound*10**12//1)
    return True

if __name__=='__main__':
    if not __debug__: raise RuntimeError('enable assertions')
    mid=evaluate(Q(0))
    for n in [1200]:
        r=Q(1,n)
        assert all(r<x<1-r for x in CENTER)
        assert test(mid,r)
        print("PASS direct curvature")
