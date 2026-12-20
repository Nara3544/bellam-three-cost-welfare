"""Taylor lower bound on the actual diagonal welfare, no forced majorant."""
from a2_hessian import Q, I, AD, SCALE, CENTER, margins

from math import prod

def residual(al,x):
    q = prod(1 - a for a in al)
    M = 1 - q * (1 + x * sum(al))
    SM = 0 * al[0]
    SG = 0 * al[0]

    def tree(j, z, w):
        nonlocal SM, SG
        for i in range(j):
            s = prod(1 - al[u] for u in range(i + 1, j)) * (1 - z)
            g = al[i] * x * (1 - s)
            zz = al[i] * s
            E = 1 + x * (sum(al[:i]) - 1 + zz)
            wg = w * g
            W = wg / E
            SM += W
            SG += q * wg
            tree(i, zz, W)

    tree(7, 1, 1 + 0 * al[0])
    B = 1 + M * SM
    denominator = B + SG
    assert (denominator.v.lo if isinstance(denominator, AD) else denominator) > 0
    return 180388*B-819612*SG

def evaluate(r):
    v = [AD.var(i, I.bounds(x-r, x+r)) for i,x in enumerate(CENTER)]
    return residual(v[:-1],v[-1])

def norm(v):
    return max(-v.lo,v.hi)

def floor(mid,r):
    J=evaluate(r)
    err=sum(norm(J.H[i][j]-mid.H[i][j]) for i in range(8) for j in range(8))
    return (mid.v.lo-r*sum(map(norm,mid.g))-r*r*err/2)/SCALE

if __name__=='__main__':
    if not __debug__: raise RuntimeError('enable assertions')
    mid=evaluate(Q(0))
    assert min(margins(mid.H))>0
    for n in [3000]:
        r=Q(1,n)
        assert all(r < x < 1-r for x in CENTER)
        lb=floor(mid,r)
        assert lb > Q(183,1000)
        print("PASS direct", r, lb*10**12//1)
