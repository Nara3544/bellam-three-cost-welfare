"""Rational upper witness, with full univariate reserve partition."""
from fractions import Fraction as Q
if not __debug__:raise RuntimeError("Run without -O.")
w,c,d,H=Q(1,4),Q(12,25),Q(3,4),Q(20,9)

assert 0<w<c<d<1<H
C=[Q(0),c,d,Q(1)]
V=[w,c,d,H]
F=[(H-1)/(H-z) for z in [w,c,d,1]]
f=[F[0]]+[F[i]-F[i-1] for i in [1,2,3]]
assert all(a>0 for a in f) and sum(f)==1
m=sum(a*t for a,t in zip(f,C))
G=[[a*max(v-t,0) for a,t in zip(f,C)] for v in V]
E=[sum(row) for row in G]
b=[Q(0),Q(0),Q(0),Q(1)]
for i in range(2,-1,-1):
    b[i]=sum(b[j]*G[j][i+1] for j in range(i+1,4))/E[i]
assert all(a>0 for a in b)

t=d-(d-c)*F[1]/F[0]
assert w<t<c
b[0]-=b[2]*G[2][1]/(F[0]*w)
b.insert(1,b[2]*G[2][1]/(F[0]*t))
V.insert(1,t)
G=[[a*max(v-z,0) for a,z in zip(f,C)] for v in V]
E=[sum(row) for row in G]
W=sum(a*(m+e) for a,e in zip(b,E))
K=sum(b[i]*E[i] for i in range(4))
# The objective achieved by each reserve is piecewise constant in R. In any
# interval [C[j],C[j+1]), the only moving profit is (v-R)*F[j]. Its ties
# with opt-out or eligible cost bids are at v or the listed crossings.
cuts=set(C)
for v in V:
    if 0<=v<=1:cuts.add(v)
    for j in range(3):
        for i in range(j+1,4):
            r=v-(v-C[i])*F[i]/F[j]
            if C[j]<=r<=C[j+1]:cuts.add(r)
cuts=sorted(cuts)
tests=cuts+[(x+y)/2 for x,y in zip(cuts,cuts[1:])]
def loss(R,v,row):
    # (profit, loss), max prioritizes profit then adverse loss.
    opts=[(Q(0),sum(row))]
    for p in set([R]+[z for z in C if z>=R]):
        ac=sum(a for a,t in zip(f,C) if t<=p)
        opts.append(((v-p)*ac,sum(g for g,t in zip(row,C) if t>p)))
    return max(opts)[1]
values=[sum(a*loss(R,v,row) for a,v,row in zip(b,V,G)) for R in tests]
assert t==Q(2787,6272)
assert F==[Q(44,71),Q(275,392),Q(44,53),Q(1)]
assert b==[Q(23,25),Q(69134688,2021818931),Q(15975,25088),Q(2783200,6529017),1]
assert cuts==[0,w,t,c,d,1] and min(values)==K
assert all(v==K for v in values[len(cuts):])
rho=1-K/W

assert rho==Q(4778825234814511301338273,5702914156402129919923873)<Q(419,500)
print("Verified best welfare / first-best =",rho,"< 419/500")


