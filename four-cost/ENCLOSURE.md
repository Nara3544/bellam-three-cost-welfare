# Corrected five-type family, independent 20-place enclosure

**Scope of this numerical certificate.** This supplements the strict four-cost separation. Define τ₄ as the infimum over the **specific corrected five-type family** in §1 of the separation note (same weights, not arbitrary variations). Then
 γ₄ ≤ τ₄,   0.83791557714657033313 ≤ τ₄ < 0.83791557714657033314.
This script alone only encloses the restricted family infimum. The separate proof in [SHARP.md](SHARP.md) identifies that infimum with the unrestricted four-cost welfare guarantee.

Use the coordinates of §2 of the separation note, A=1−x, C=A+ax, D=C+bx, S=a+b+g, p=(1−a)(1−b)(1−g), M=1−p−pxS. The new type t has normalized value T=t/H=C−abx=A+a(1−b)x>0. The masses in the order w,t,c,d,H are
 ax/A, abgx²/(DT), bx/C, gx/D, 1.
In H-units the equalized loss K=px[S+abgx/D], and the retained welfare W−K=1+M[ax/A+abgx²/(DT)+bx/C+gx/D]. The positive common multiplier L=ACDT clears denominators. The lower verifier proves
 (10²⁰−N)L(W−K)−N L K ≥ 0,   N=83791557714657033313,
on the entire closed four-dimensional cube by the same exact projective method as the main note. It needs 1309 leaves, maximum depth 135 and has certified volume 1. The upper verifier checks every regime of an interior rational witness by exact profit comparisons. The calculations make no assumption about stationarity or uniqueness.

```python
"""Rational upper witness, with full univariate reserve partition."""
from fractions import Fraction as Q
if not __debug__:raise RuntimeError("Run without -O.")
w,c,d,H=[Q(x) for x in ("0.240952652412578071413007978105","0.475380659429974285587364033515","0.741216577511514947691932779804","2.222804932924641708482494289616")]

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
assert cuts==[0,w,t,c,d,1] and min(values)==K
assert all(v==K for v in values[len(cuts):])
rho=1-K/W

N=83791557714657033313
assert Q(N,10**20)<=rho<Q(N+1,10**20)
print("new witness confirmed")
"""Independent exact checker for k=4: standard-library only; no Bernstein routines."""
from math import comb
from collections import defaultdict
from fractions import Fraction
indices=range(4)
zero=(0,)*4
class P(dict):
    def __add__(self,r):
        if type(r)==int:r=P({zero:r})
        ret=P(self)
        for i,a in r.items():
            ret[i]=ret.get(i,0)+a
            if not ret[i]: del ret[i]
        return ret
    __radd__=__add__
    def __neg__(self):
        return P((i,-a) for i,a in self.items())
    def __sub__(self,r):
        return self+(-r)
    def __rsub__(self,r):
        return -self+r
    def __mul__(self,r):
        if type(r)==int:r=P({zero:r})
        ret=P()
        for i,a in self.items():
            for j,b in r.items():
                k=tuple(x+y for x,y in zip(i,j))
                ret[k]=ret.get(k,0)+a*b
                if not ret[k]: del ret[k]
        return ret
    __rmul__=__mul__
def var(i):return P({tuple(int(i==j) for j in indices):1})

a,b,g,x=map(var,indices)
p=(1-a)*(1-b)*(1-g)
c=1-(1-a)*x
D=1-x+(a+b)*x
m=1-p-p*x*(a+b+g)

A=1-x;S=a+b+g; T=A+a*(1-b)*x
L=A*c*D*T
gain=p*x*(S*L+a*b*g*x*A*c*T)
retained=L+m*(a*x*c*D*T+b*x*A*D*T+g*x*A*c*T+a*b*g*x*x*A*c)
def axis_trans(A,i,deg,kind):
    # x=z/(1+z), or restrict existing homogeneous polynomial to half-box.
    new=defaultdict(int)
    for w,v in A.items():
        d=w[i]
        for j in (range(d+1) if kind=='R' else range(d,deg+1)):
            if kind=='R': C=comb(d,j)*(2**j)
            elif kind=='L': C=comb(deg-d,j-d)*(2**(deg-j))
            else:C=comb(deg-d,j-d)
            new[w[:i]+(j,)+w[i+1:]]+=v*C
    return {w:v for w,v in new.items() if v}
def pos(P):
    deg=tuple(max(k[i] for k in P) for i in indices)
    for i in indices:P=axis_trans(P,i,deg[i],'init')
    return (P,deg)
def check(F,order):
    counts=defaultdict(int)
    def rec(arr,k):
        for j,(A,d) in enumerate(arr):
            if all(v>=0 for v in A.values()):
                counts[k,j]+=1
                return
        assert k<180
        i=order[k%len(order)]
        for kind in ['L','R']:
            rec([(axis_trans(A,i,d[i],kind),d) for (A,d) in arr],k+1)
    rec(list(map(pos,F)),0)
    volume=sum(Fraction(v,2**k) for (k,j),v in counts.items())
    assert volume==1
    print("certified leaves/depth/volume",sum(counts.values()),max(k for k,j in counts),volume)


if not __debug__:raise RuntimeError('Run without -O')


def show(n,d):
 f=(d-n)*retained-n*gain
 print("degree",pos(f)[1])
 check([f],indices)

show(83791557714657033313,10**20)

```
