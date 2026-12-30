"""Exact positivity calculation and independent interpolation for the scalar bound."""
from fractions import Fraction as Q
from math import comb
from itertools import product
from collections import defaultdict
class P:
    def __init__(self,t):
        self.d=t if isinstance(t,dict) else {(0,0,0):t}
    def __mul__(self,b):
        if not isinstance(b,P):return P({p:x*b for p,x in self.d.items() if x*b})
        d=defaultdict(int)
        for (i,j,k),x in self.d.items():
            for (l,m,n),y in b.d.items():d[i+l,j+m,k+n]+=x*y
        return P({p:c for p,c in d.items() if c})
    __rmul__=__mul__
    def __add__(self,b):
        if not isinstance(b,P):b=P(b)
        d=defaultdict(int,self.d)
        for p,x in b.d.items():d[p]+=x
        return P({p:c for p,c in d.items() if c})
    __radd__=__add__
    def __sub__(self,b):return self+(-1)*b
    def __rsub__(self,b):return (-1)*self+b
    def __pow__(self,n):
        return P(1) if not n else self*(self**(n-1))
def variables():
    a,x,y=[P({p:1}) for p in ((1,0,0),(0,1,0),(0,0,1))]
    return a,x,y
def form(a,x,y):
    v=(1-a)*x
    s=v*y
    h=1+a
    zd=3-2*v
    z=zd-2*a
    w=1-v+s
    F=9*(1-s**2)*w+8*s**2*w**2
    D=9*(1+s)
    L=20*a-11*(1-a)**2
    H=20-11*h**3*(1-v-a)
    k=a*h*(1+v)
    return (8*a**2*H*F**2*k*zd**2
        -L*v*s*h**3*(8*a*(k*F*z**2+v*z*zd*D)*D+(v**2-s**2)*zd**2*D**2))
def linear(p,axis,lo,hi,den,n):
    d=defaultdict(int)
    for j,c in p.d.items():
        m=j[axis]
        for l in range(m+1):
            z=c*comb(m,l)*lo**(m-l)*hi**l*den**(n-m)
            if not z:continue
            for i in range(n-m+1):
                r=j[:axis]+(i+l,)+j[axis+1:]
                d[r]+=z*comb(n-m,i)
    return P({p:c for p,c in d.items() if c})
def evaluate(p,ns,u,v,w):
    # Direct evaluation of the coefficient array by nested Horner loops.
    d,e,f=ns
    r=0
    for i in reversed(range(d+1)):
        y=0
        for j in reversed(range(e+1)):
            z=0
            for k in reversed(range(f+1)):
                z=z*w+p.d[i,j,k]
            y=y*v+z
        r=r*u+y
    return r
def independent(a,x,y):
    v=(1-a)*x
    s=v*y
    F=(1-s)*(1-v+s)+8*s*s*(1-v+s)**2/(9*(1+s))
    z=1-a/(Q(3,2)-v)
    k=a*(1+a)*(1+v)
    c=Q(11,20)
    H=1/(1+a)**3-c*(1-v-a)
    L=1-c*(1-a)**2/a
    diff=F*F*H*k-L*v*s*(k*F*z*z+v*z+(v*v-s*s)/(8*a))
    return diff*20*8*a**2*(1+a)**3*(3-2*v)**2*(9*(1+s))**2
def main():
    if not __debug__: raise ValueError("run with assertions")
    p=form(*variables())
    ns=tuple(map(max,zip(*p.d)))
    assert ns==(19,12,8)
    for j,sub in enumerate([(1,4,4),(0,1,1),(0,1,1)]):
        p=linear(p,j,*sub,ns[j])
    assert len(p.d)==20*13*9
    assert min(p.d.values())>0
    print("PASS rectangle (19,12,8) coefficients",len(p.d),"minimum",min(p.d.values()))
    count=0
    for u,v,w in product(*(range(n+1) for n in ns)):
        A,B,C=4*(1+u),1+v,1+w
        q=independent(Q(1+4*u,A),Q(v,B),Q(w,C))
        assert evaluate(p,ns,u,v,w)==q*A**19*B**12*C**8
        count+=1
    print("PASS tensor interpolation by substitution into the rational inequality",count)
if __name__=='__main__':
    main()
