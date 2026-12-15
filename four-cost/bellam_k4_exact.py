#!/usr/bin/env python3
"""Bellam Appendix B, k=4 named-support separation.
Standard library only. Python 3.9+. No numerical optimization.
"""
from collections import Counter
from fractions import Fraction as F
from math import comb
from itertools import product

if not __debug__:
    raise RuntimeError("Do not disable assertions.")

n=(5,4,3,4)
zero=(0,)*4
class P(dict):
    def __init__(self, value):
        super().__init__({zero:value} if isinstance(value,int) else value)
    def __add__(self,r):
        ans=P(self)
        for e,c in P(r).items():ans[e]=ans.get(e,0)+c
        return ans
    __radd__=__add__
    def __neg__(self):return P({e:-c for e,c in self.items()})
    def __sub__(self,r):return self+(-r)
    def __rsub__(self,r):return -self+r
    def __mul__(self,r):
        ans=P({})
        for e,c in self.items():
            for j,d in P(r).items():
                t=tuple(x+y for x,y in zip(e,j))
                ans[t]=ans.get(t,0)+c*d
        return ans
    __rmul__=__mul__

def target():
    a,b,g,x=[P({tuple(int(j==i) for j in range(4)):1}) for i in range(4)]
    p=(1-a)*(1-b)*(1-g)
    w=1-x
    C=w+a*x
    D=C+b*x
    s=a+b+g
    m=1-p-p*x*s
    return (81*(w*C*D+m*(a*x*C*(D+b*g*x)+b*x*w*D+g*x*w*C))
            -419*p*x*(s*D+a*b*g*x)*w*C)

def cert():
    # Homogenize: x_i=z_i/(1+z_i), clear denominators to fixed degrees n.
    # Then perform dyadic or Möbius restrictions by homogeneous transforms.
    def transform(poly, i, side):
        ans={}
        for key,v in poly.items():
            j=key[i]
            if side=="init":
                terms=((h,comb(n[i]-j,h-j)) for h in range(j,n[i]+1))
            elif side=="left":
                terms=((h,comb(n[i]-j,h-j)*2**(n[i]-h)) for h in range(j,n[i]+1))
            else:
                terms=((h,comb(j,h)*2**h) for h in range(j+1))
            for h,c in terms:
                k=key[:i]+(h,)+key[i+1:]
                ans[k]=ans.get(k,0)+v*c
        return ans
    poly={k:v for k,v in target().items() if v}
    assert all(type(v) is int and all(e<=h for e,h in zip(k,n))
               for k,v in poly.items())
    for i in range(4):poly=transform(poly,i,"init")
    cnt=Counter()
    def check(poly,level):
        if min(poly.values())>=0:
            cnt[level]+=1
            return
        assert level<20, "uncertified box"
        for direction in ("left","right"):
            check(transform(poly,level%4,direction),level+1)
    check(poly,0)
    assert sum(cnt.values())==127 and max(cnt)==20
    print("Certified 127 boxes at depth at most 20.")

def witness():
    # Original units, top cost normalized to one.
    w,c,d,H=F(1,4),F(12,25),F(3,4),F(20,9)
    C=[F(0),c,d,F(1)]
    cum=[(H-1)/(H-y) for y in (w,c,d,1)]
    f=[cum[0]]+[cum[i]-cum[i-1] for i in (1,2,3)]
    assert sum(f)==1 and min(f)>0
    t=d-(d-c)*cum[1]/cum[0]
    assert w<t<c<d<1<H and t==F(2787,6272)
    v=[w,t,c,d,H]
    m=sum(z*k for z,k in zip(C,f))
    E=[sum(max(x-z,0)*k for z,k in zip(C,f)) for x in v]
    U=[f[i]*(H-C[i]) for i in (1,2,3)]
    l=f[1]*(d-c)
    B=[U[0]/E[0],U[2]*l/E[3]/E[1],U[1]/E[2],U[2]/E[3],F(1)]
    assert B==[F(23,25),F(69134688,2021818931),F(15975,25088),
               F(2783200,6529017),F(1)]
    first=sum(b*(m+e) for b,e in zip(B,E))
    K=sum(U)+B[3]*l
    ratio=1-K/first
    assert ratio==F(4778825234814511301338273,5702914156402129919923873)
    assert ratio<F(419,500)
    # Independent enumeration of every constant-response interval.
    cuts=set(C+v)
    for x in v:
        for i in range(4):
            for j in range(i+1,4):
                R=x-(x-C[j])*cum[j]/cum[i]
                if C[i]<=R<=C[i+1]:cuts.add(R)
    edges=sorted(cuts)
    tests=edges+[(l+r)/2 for l,r in zip(edges,edges[1:])]+[H+1]
    def loss(x,E,R):
        offers=[(F(0),E)]  # profit, lost gains
        for price in [R]+[z for z in C if z>=R]:
            traded=sum(r for r,z in zip(f,C) if z<=price)
            profit=(x-price)*traded
            missed=sum(r*max(x-z,0) for r,z in zip(f,C) if z>price)
            offers.append((profit,missed))
        return max(offers)[1]
    losses=[sum(b*loss(x,e,R) for b,x,e in zip(B,v,E)) for R in tests]
    assert min(losses)==K
    print("Witness, all",len(tests),"endpoints/intervals:",ratio,"< 419/500")
    # Optional tie-independent strict perturbation, by the monotone slope lemma.
    eta=F(1,10**6)
    assert eta<w
    assert 1-(K-eta*sum(B))/first<F(419,500)
    print("Uniform strict perturbation margin for eta=1/1,000,000 verified.")
if __name__=="__main__":
    cert()
    witness()

