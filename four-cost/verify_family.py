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
L=(1-x)*c*D
m1=a*x*c*(D+b*g*x)
m2=b*x*(1-x)*D
m3=g*x*(1-x)*c
gain=p*x*((a+b+g)*L+a*b*m3)
retained=L+m*(m1+m2+m3)
poly=81*retained-419*gain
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

A=1-x;S=a+b+g
# scaled n=N/ρ; r=λ/ρ=81/419. n_w=(1-rm/(pA))+, n_c=(1-rm/(pc))+
# n_d=max(n_c,1-rm/(pD)+(abx/D)n_w)
# need p x[a n_w + b n_c+g n_d] ≤r, and n_d≤1+r
def inspect(label,poly):
 print(label,pos(poly)[1]);check([poly],indices)
# n_d=n_c
inspect("nw+,nd=nc",(81-419*p*x*S)*A*c+81*m*x*(a*c+(b+g)*A))
inspect("nw-,nd=nc",(81-419*p*x*(b+g))*c+81*m*x*(b+g))
# n_d=psi and nw+
inspect("nw+,nd=psi",poly)
# n_d=psi and nw-, nc+
inspect("nw-,nc+,nd=psi",(81-419*p*x*(b+g))*c*D+81*m*x*(b*D+g*c))
# n_d=psi and nw-, nc-
inspect("nw-,nc-,nd=psi",(81-419*p*x*g)*D+81*m*x*g)
# n_d≤1+r if nw+
inspect("nd≤1+r",81*(m+p*D)*A-419*p*a*b*x*A+81*m*a*b*x)


