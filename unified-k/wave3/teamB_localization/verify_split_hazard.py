"""Rational tests of frozen cutoff feasibility, independent of stationarity."""
from fractions import Fraction as F
from itertools import accumulate
from random import Random

rng = Random(1701)
counts = [0]*5

def seller(a, Y):
    P = [F(1), *accumulate((1-h for h in a[1:]), lambda u,v:u*v)]
    return [1-p*y for p,y in zip(P,Y)], [P[-1]/p for p in P]

def cutoff(c, f, v, i):
    # Last reserve from which a price of acceptance below f[i]
    # can match the best bid covering i.
    profit = max((v-c[l])*f[l] for l in range(i,len(c)))
    return max([F(0)] + [min(c[l+1],v-profit/f[l]) for l in range(i)
                         if (v-c[l])*f[l]>=profit])

def check(a,Y,j):
    c,f = seller(a,Y)
    step = min(a[j]/2,F(1,10**7))
    aa = a.copy()
    aa[j] -= step
    cc,ff = seller(aa,Y)
    b,y = a[j],Y[j]
    x = Y[-1]
    r = Y.index(x,j)
    Q = f[0]/f[j-1]
    U = 1-Q*x
    stack = [(F(1),F(1))]
    counts[0]+=1
    counts[1]+=int(r>j)
    while stack:
        v,vv = stack.pop()
        assert [t<v for t in c]==[t<vv for t in cc]
        if v!=1 and vv!=v:
            def gain(c,f,v):
                return v+sum((v-t)*(f[l]-f[l-1])/f[0]
                             for l,t in enumerate(c) if l and t<v)
            assert gain(c,f,v)-gain(cc,ff,vv)==step*y
        for i in range(1,len(c)):
            if c[i]>=v:
                break
            t = cutoff(c,f,v,i)
            tt = t
            if i>=j:
                assert t>=U
                if v==1 and i<=r:
                    assert t==U
                elif t>=c[j]:
                    tt -= step*(1-t)/(1-b)
                    counts[2]+=1
                    counts[3]+=int(t==c[j])
                else:
                    tt -= step*Q*y
                    counts[4]+=1
            assert tt<=cutoff(cc,ff,vv,i)
            stack.append((t,tt))

for _ in range(180):
    m = rng.randrange(4,8)
    j = rng.randrange(2,m)
    a = [F(0)]+[F(rng.randrange(7,14),100) for i in range(m)]
    Y = [F(1)]+[F(4,5)]*(j-1)+[F(rng.randrange(66,71),100) for i in range(m-j)]+[F(7,10)]
    check(a,Y,j)
assert min(counts)>0
print('PASS trees, bypasses, affine moves, boundary moves, gap moves:',*counts)
