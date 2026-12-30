"""Coefficientwise absolute majorants for the two or three stage jump terms."""
from fractions import Fraction as F
from math import comb
from functools import lru_cache
import sys

class S:
    # All entries nonnegative. Exact value at e0 is kept for the tail estimate.
    degree=8
    e0=F(1,32)
    def __init__(self,x=0,at=None):
        if isinstance(x,list):self.c=x;self.at=at
        else:self.c=[F(x)]+[F(0)]*S.degree;self.at=F(x)
    def __add__(self,y):
        y=ser(y)
        return S([a+b for a,b in zip(self.c,y.c)],self.at+y.at)
    __radd__=__add__
    def __mul__(self,y):
        y=ser(y)
        return S([sum(self.c[j]*y.c[d-j] for j in range(d+1)) for d in range(S.degree+1)],self.at*y.at)
    __rmul__=__mul__
    def invdiff(self):
        assert self.at<1 and self.c[0]==0
        v=[F(1)]
        for n in range(1,S.degree+1):
            v.append(sum(self.c[j]*v[n-j] for j in range(1,n+1)))
        return S(v,1/(1-self.at))
    def remainder(self):
        y=(self.at-sum(c*self.e0**i for i,c in enumerate(self.c)))/self.e0**(S.degree+1)
        assert y>=0
        return y

def ser(t):return t if isinstance(t,S) else S(t)
class J:
    # Two simultaneous derivatives, both under absolute values.
    def __init__(self,y=0,d=0,e=0):self.y,self.d,self.e=map(ser,(y,d,e))
    def __add__(self,t):
        b=jet(t)
        return J(self.y+b.y,self.d+b.d,self.e+b.e)
    __radd__=__add__
    def __mul__(self,t):
        b=jet(t)
        return J(self.y*b.y,self.d*b.y+self.y*b.d,self.e*b.y+self.y*b.e)
    __rmul__=__mul__
    def invdiff(self):
        y=self.y.invdiff()
        return J(y,y*y*self.d,y*y*self.e)
def jet(t):return t if isinstance(t,J) else J(t)

def major(n,deg):
    S.degree=deg
    e=S([F(0),F(1)]+[F(0)]*(deg-1),S.e0)
    xx=e*e.invdiff()
    st=[J(xx,1,0),J(e,1,1),J(xx,0,1)][:n]
    q=J(F(2,3))
    weights=J()
    second=J()
    later=J()
    def tree(n,w,l,hit):
        nonlocal weights,second,later
        if n==0:
            if hit:
                weights+=w
                second+=w*l*l
            return
        b=st[n-1]
        p=sum(st[:n-1])
        u=l*q if hit else l
        v=b*(1+u)
        skip=l+v if hit else l+q*v
        if hit:later+=w*b*l
        tree(n-1,w,skip,hit)
        tree(n-1,w*b*u*(p+v).invdiff(),v,True)
    tree(n,J(1),J(1),False)
    w=(1+e*F(2,3))*(1+e*F(5,3))
    def costs(g):
        return [(getattr(x,g)*w).remainder() for x in [weights,second,later]]
    return [costs(k) for k in ['d','e'][:n-1]]

if __name__=='__main__':
    for d in range(5,11):
        v=major(3,d)[0]
        print(d,[float(f) for f in v],[round(sum(float(f)*x for x,f in zip([.5,.01,.2],v))*b**(d-2),6) for b in [.03,.02,.015,.01,.005]])
