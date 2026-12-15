"""Independent exact checker for k=3: standard-library only; no Bernstein routines."""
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
    def divide_qy(self):
        assert all(j[1]>=1 and j[3]>=1 for j in self)
        return P(((i,j-1,k,l-1),a) for (i,j,k,l),a in self.items())
def var(i):return P({tuple(int(i==j) for j in indices):1})
p,q,x,y=map(var,indices)
a=1-p; b=1-q; t=1-x; d=x+p*t; s=d+(1-d)*y
U=d+t*y; V=d-p*t*y; Z=U+p*t*y
m0=b*p*d+q*(q+b*d); m=b*p*d+q*(q+b*s)
c0=b*(1-d)*x*d*(p+q)
e0=d*x+m0*t*(p*d+q*x)
c=b*(1-d)*x*V*(p*U+q*(1-y)*Z)
e=x*U*V+m*t*(p*U*V+q*(1-y)*x*d)
# Compare using cross products, WITHOUT dividing out abt x.
c1=b*(1-d)*x*U*(p+q*(1-y))
e1=x*U+m*t*(p*U+q*(1-y)*x)
c2=b*q*(1-y)*a*y*x*(1+2*p*t)
e2=a*y*x*(1+p*t)+(b*p*y*d+q*(q+b*y))*q*(1-y)*d
c3=p*(1-d)*x; e3=x+p*p*d*t
c4=b*q*(1-y)*y; e4=y+q*q*(q+b*y)*(1-y)
def easy(c,e): return 17697*e-100000*c
def hard(c,e): return (c0*e-e0*c).divide_qy()
def bound(c,e): return [easy(c,e),hard(c,e)]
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
        assert k<48
        i=order[k%len(order)]
        for kind in ['L','R']:
            rec([(axis_trans(A,i,d[i],kind),d) for (A,d) in arr],k+1)
    rec(list(map(pos,F)),0)
    print("certified leaves/depth/volume", sum(counts.values()),max(k for k,j in counts),sum(Fraction(v,2**k) for (k,j),v in counts.items()))
assert __debug__
for F,order in [(bound(c,e),[0,1,2,3]),(bound(c1,e1),[0,1,2,3]),([easy(c2,e2)],indices),([easy(c3,e3)],[0,2]),([easy(c4,e4)],[1,3])]:
    check(F,order)
from fractions import Fraction as F
def upper(A,B,c):
    H=(1-B*c)/(1-B)
    w=H-(H-c)*B/A
    assert 0<w<c<1<H and (H-w)*A==(H-c)*B==H-1
    m=(B-A)*c+(1-B)
    U1=(B-A)*(H-c)
    U2=(1-B)*(H-1)
    bw=U1/(A*w); bc=U2/(A*c)
    assert U1+U2==bw*A*w+U2==bw*A*w+bc*A*c
    D=H+bw*(m+A*w)+bc*(m+A*c)
    r=(U1+U2)/(D-U1-U2)
    p=1-A/B; q=1-B; a=A/B; b=B; x=w/H; d=c/H; t=1-x
    C0=a*b*t*x*d*(p+q); E0=x*d+(b*d*(p+q)+q*q)*t*(p*d+q*x)
    assert r==C0/E0
    print("H,w,bw,bc",H,w,bw,bc)
    print("r, rho",r,1/(1+r))
    assert r>F(17697,100000) and 1/(1+r)<F(849634,1000000)
    return r
upper(F(636958,10**6),F(773884,10**6),F(632928,10**6))
p,q,x = F(177,1000),F(226,1000),F(126,1000)
b=1-q; a=1-p; d=p+a*x
upper(a*b,b,d/(q+b*d))
