"""Proof checks for corrected four-cost constant. Python >=3.10, NumPy >=1.24.
Only Python arbitrary-size integers via dtype=object. No sample grid or optimizer.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from math import comb
import numpy as np
if not __debug__: raise RuntimeError("Run without -O")
indices=range(6)
zero=(0,)*6
class Poly(dict):
    def __add__(self,r):
        if type(r)==int:r=Poly({zero:r})
        ret=Poly(self)
        for i,a in r.items():
            ret[i]=ret.get(i,0)+a
            if not ret[i]: del ret[i]
        return ret
    __radd__=__add__
    def __neg__(self):
        return Poly((i,-a) for i,a in self.items())
    def __sub__(self,r):
        return self+(-r)
    def __rsub__(self,r):
        return -self+r
    def __mul__(self,r):
        if type(r)==int:r=Poly({zero:r})
        ret=Poly()
        for i,a in self.items():
            for j,b in r.items():
                k=tuple(x+y for x,y in zip(i,j))
                ret[k]=ret.get(k,0)+a*b
                if not ret[k]: del ret[k]
        return ret
    __rmul__=__mul__
def var(i):return Poly({tuple(int(i==j) for j in indices):1})



@lru_cache(None)
def matrices(n):
    H=np.array([[comb(n-i,j-i) if j>=i else 0 for i in range(n+1)] for j in range(n+1)],dtype=object)
    L=np.array([[comb(n-i,j-i)*2**(n-j) if j>=i else 0 for i in range(n+1)] for j in range(n+1)],dtype=object)
    return H,L,L[::-1,::-1]
def trans(A,i,B):
    a=np.moveaxis(A,i,0)
    return np.moveaxis((B@a.reshape(a.shape[0],-1)).reshape(a.shape),0,i)
def project(P,deg):
    A=np.zeros(tuple(d+1 for d in deg),dtype=object)
    for k,v in P.items():
        assert type(v) is int
        A[k]=v
    for i,n in enumerate(deg): A=trans(A,i,matrices(n)[0])
    return A
def decreasing(A,i):
    Z=np.moveaxis(A,i,0)
    n=len(Z)-1
    z=Z.reshape(n+1,-1)
    return all(not (z[j+1]*(j+1)>z[j]*(n-j)).any() for j in range(n))
def verify(name,f,h=None,mode="direct",order=indices):
    assert mode in ("direct","either","corner")
    if h is None:h=Poly({})
    deg=tuple(max(k[i] for k in list(f)+list(h)) for i in indices)
    counts=Counter()
    def rec(A,B,k,touches_corner):
        if A.min()>=0:
            counts["direct",k]+=1
            return
        if mode=="either" and B.min()>=0:
            counts["other",k]+=1
            return
        if mode=="corner" and touches_corner and all(decreasing(Z,i) for Z in (A,B) for i in (4,5)):
            counts["other",k]+=1
            return
        assert k<36, "unproved region"
        i=order[k%len(order)]
        for j,mat in enumerate(matrices(deg[i])[1:]):
            edge=touches_corner and (j==1 or i<4)
            need=mode=="either" or (mode=="corner" and edge)
            rec(trans(A,i,mat),trans(B,i,mat) if need else None,k+1,edge)
    rec(project(f,deg),project(h,deg) if mode!="direct" else None,0,True)
    assert sum(Fraction(v,2**k) for (kind,k),v in counts.items())==1
    print(name,deg,sum(counts.values()),max(k for _,k in counts),
          sum(v for (kind,k),v in counts.items() if kind=="other"),flush=True)

def ordered():
    a,b,g,x,r,s=map(var,indices)
    p=(1-a)*(1-b)*(1-g)
    y=x*r
    def data(z,top,bot,coarse=False):
        M=1-p*(1+a*x+b*y+g*z)
        X=1-x; D=1-y+a*x; E=1-z+a*x+b*y; T=X+a*(1-b)*z
        Y=x-y; Z=y-z; L=x-(1-b)*z
        off=0 if coarse else g*z*a*L*M*X*D
        return ((bot-top*p*(a*x+b*y+g*z))*X*D*E*T
            +bot*(a*x*M*D*E*T+b*y*M*X*E*T+g*z*M*X*D*T+off)
            -top*p*b*y*a*Y*X*E*T
            -p*g*z*(top*a*L+(top+bot)*b*Z)*X*D*T)
    verify("ordered-late",data(y*s,517,100),data(y*s,0,1),"corner")
    T=1-x+a*(1-b)*y; E=1-y+a*x+b*y
    verify("ordered-early",data(y,517,100,True),T-a*E,"either",range(5))

def omitted():
    a,b,g,y,r,s=map(var,indices)
    x=y*(1-b+b*r)
    p=(1-a)*(1-b)*(1-g)
    X=1-y
    def late(top,bot):
        z=y*s
        M=1-p*(1+a*x+b*y+g*z)
        E=1-z+a*x+b*y; T=1-x+a*(1-b)*z
        Z=y-z; L=x-(1-b)*z
        return ((bot-top*p*(a*x+b*y+g*z))*X*E*T
             +bot*((a*x+b*y)*M*E*T+g*z*M*X*T+g*z*a*L*M*X)
             -p*g*z*(top*a*L+(top+bot)*b*Z)*X*T)
    verify("omitted-late",late(517,100),late(0,1),"corner")
    C=1-(1-a)*x; t=b*y*r*s; D=C+t; T=C-a*t
    M=1-p*(1+a*x+b*y+g*y)
    f=((100-517*p*(a*x+b*y+g*y))*X*D*T
       +100*((a*x+b*y)*M*D*T+g*y*M*X*T+g*y*a*t*M*X)
       -517*p*g*y*a*t*X*T)
    verify("omitted-early",f)

def inactive():
    a,b,g,s,r,t=map(var,indices)
    V=1-s; P=(1-b)*(1-g); c=s*t; A=(1-a)*c
    M=100*(1-P*(1-a*c+b*V+g*V*r))
    D=s-a*c; E=1-a*c+b*V-V*r; J=1-(1-b)*V*r
    Y=[(0,1),(517*P*D-M,D),((517*P*D-M)*A+a*(s-c)*(517*P*A-M),D*A)]
    Z=[(0,1),(517*P*E+b*V*(1-r)*617*P-M,E),
       ((517*P*E+b*V*(1-r)*617*P-M)*A+a*(J-c)*(517*P*A-M),E*A)]
    for i,(u,U) in enumerate(Y):
        for j,(v,W) in enumerate(Z):
            verify("inactive-%d%d"%(i,j),100*U*W-V*(b*u*W+g*r*v*U))
    # only top remains, y=(1-e)/F3
    g,y,*_=map(var,indices)
    F=1-g
    f=100*(1-y)-g*y*(617*F*(1-y)-100*g*(1-F*y))
    verify("onlytop",f,order=(0,1))
if __name__=="__main__":
    ordered()
    omitted()
    inactive()
