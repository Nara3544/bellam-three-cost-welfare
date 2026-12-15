#!/usr/bin/env python3
"""Independent outward Decimal audit of the Bellam family minimization."""
import sys
from functools import lru_cache
from hashlib import sha256
from decimal import Decimal as D, Context, ROUND_FLOOR, ROUND_CEILING, getcontext
from pathlib import Path

LC=Context(prec=100,rounding=ROUND_FLOOR)
UC=Context(prec=100,rounding=ROUND_CEILING)
getcontext().prec=100

class IV:
    def __init__(self,l,h=None):
        self.l=D(l);self.h=self.l if h is None else D(h)
        assert self.l<=self.h
    @staticmethod
    def cast(v):
        return v if isinstance(v,IV) else IV(v)
    def __add__(self,v):
        v=self.cast(v);return IV(LC.add(self.l,v.l),UC.add(self.h,v.h))
    __radd__=__add__
    def __neg__(self):
        return IV(self.h.copy_negate(),self.l.copy_negate())
    def __sub__(self,v):
        return self+(-self.cast(v))
    def __rsub__(self,v):
        return self.cast(v)+(-self)
    def __mul__(self,v):
        v=self.cast(v);p=[(x,y) for x in (self.l,self.h) for y in (v.l,v.h)]
        return IV(min(LC.multiply(x,y) for x,y in p),max(UC.multiply(x,y) for x,y in p))
    __rmul__=__mul__
    def inv(self):
        assert self.l>0
        return IV(LC.divide(D(1),self.h),UC.divide(D(1),self.l))
    def __truediv__(self,v):
        return self*self.cast(v).inv()
    def __rtruediv__(self,v):
        return self.cast(v)*self.inv()
    def square(self):
        return self*self

def log(p):
    assert p.l>0
    return IV(p.l.ln(context=LC).next_minus(context=LC),p.h.ln(context=UC).next_plus(context=UC))

def exp(p):
    return IV(p.l.exp(context=LC).next_minus(context=LC),p.h.exp(context=UC).next_plus(context=UC))

@lru_cache(None)
def altV(t):
    assert 0<=t<=8
    sm,term=IV(0),IV(1)
    for i in range(1,161):
        term=term*IV(t)/i
        sm=sm+term/i if i%2 else sm-term/i
    return IV(sm.l,(sm+term*IV(t)/(161*161)).h)

@lru_cache(None)
def wpoint(b,h):
    x=exp(IV(h)-b)
    diff=log(IV(h))-log(IV(b))-altV(h)+altV(b)
    return 1/x+(1+IV(h))*exp(IV(b))*diff

def terms(b,h):
    assert 0<b.l<=b.h<=h.l
    x=exp(h-b); s=1+h; m=(1+b)*x-s
    W=IV(wpoint(b.h,h.l).l,wpoint(b.l,h.h).h)
    return x,s,m,W

def algebra(b,h,A,need_value=True):
    x,s,m,W=terms(b,h)
    Z=s-b*W
    Wb=W-s/b
    Wh=(W+1/(h*x))/s
    if not need_value:
        return ((A-m/b)*Z-b*x*W)/s, ((m+h)*W+(m-A*(x*(h*h+1)+b-1))/(s*h*x))/s
    U=s*(log(h)-log(b))+1-h+(b-1)*W
    L=s+m*W-A*U
    # Differentiate the unnormalized F directly, not the divided formula.
    gb=-b*x*W+m*Wb+A*Z
    gh=1+(m+h)*W+m*Wh-A*(log(h)-log(b)+1/h+(b-1)*Wh)
    return L,gb,gh

def hess(b,h,A):
    x,s,m,W=terms(b,h)
    Wb=W-s/b; Wh=(W+1/(h*x))/s
    Wbb=Wb+s/(b*b); Wbh=Wh-1/b; Whh=-1/(h*h*x)
    Fbb=(b-1)*x*W-2*b*x*Wb+m*Wbb-A*(W+b*Wb)
    Fbh=-b*x*(W+Wh)+(m+h)*Wb+m*Wbh-A*(b*Wh-1)
    Fhh=(m+h+1)*W+2*(m+h)*Wh+m*Whh-A*(1/h-1/(h*h)+(b-1)*Whh)
    return Fbb,Fbh,Fhh

B=IV(D(69)/1024,D(70)/1024)
H=IV(D(655)/1024,D(656)/1024)
b0=IV("0.06787250521300975685506941520782467107697885971384721802843761648878266")
h0=IV("0.64036074021310112908599947271810195317464464868245689382282400732801116")
g0=IV("0.80150373513418632624438539988338877096144671240647")
g1=g0+IV("1e-50")
A0=g0/(1-g0);A1=g1/(1-g1)
LIMIT=IV("4.05")
assert 4<A0.l<=A0.h<A1.l<=A1.h<LIMIT.l

def local():
    Fbb,Fbh,Fhh=hess(B,H,IV(4,LIMIT.l))
    det=(Fbb-1)*(Fhh-1)-Fbh*Fbh
    assert Fbb.l>1 and det.l>0
    print("Independent Hessian certificate:",Fbb.l,det.l,flush=True)
    assert B.l<b0.l<B.h and H.l<h0.l<H.h
    for Ai in (A0,A1):
        L,gb,gh=algebra(b0,h0,Ai)
        support=L+gb*(B-b0)+gh*(H-h0)
        print("Independent center and supporting lower bound:",L.l,L.h,support.l,flush=True)
        if Ai is A0:assert support.l>0
        else:assert L.h<0 and support.l>D("-1e-47")
    delta=IV("-1e-23","1e-23")
    b,h=b0+delta,h0+delta
    _,_,m,W=terms(b,h)
    x=exp(h-b); q=(1+b)*x
    high=q/(q-1); edge=b*x/(q-1)
    assert D("2.119835738676199823830")<high.l<=high.h<D("2.119835738676199823831")
    assert D("0.134733839031959287030")<edge.l<=edge.h<D("0.134733839031959287031")

def grid(a,b,inner):
    return sorted({D(2)**k for k in range(a,b+1)}|{inner.l,inner.h})

def outer():
    bs=grid(-16,2,B);hs=grid(-2,3,H)
    stack=[(IV(l,u),IV(v,w),0) for l,u in zip(bs,bs[1:]) for v,w in zip(hs,hs[1:])]
    count=[0]*4; depth=0
    while stack:
        b,h,d=stack.pop()
        depth=max(depth,d)
        if B.l<=b.l<=b.h<=B.h and H.l<=h.l<=h.h<=H.h:
            count[0]+=1;continue
        k=h-b
        if k.h<D(".25") or k.l>4:
            count[1]+=1;continue
        p=IV((b.l+b.h)/2); q=IV((h.l+h.h)/2)
        if b.h<h.l:
            outrun=(1+IV(b.l))*exp(IV(k.l))
            Dk=IV(k.h)+IV(k.h).square()/2
            if outrun.l>(LIMIT*Dk).h:
                count[1]+=1;continue
            G=algebra(p,q,A1)[0]/(1+q)
            gb,gh=algebra(b,h,A1,False)
            z=G+gb*(b-p)+gh*(h-q)
            if z.l>0:
                count[2]+=1;continue
        assert d<60
        count[3]+=1
        if b.h-b.l > h.h-h.l:
            stack.extend(((IV(b.l,p.l),h,d+1),(IV(p.h,b.h),h,d+1)))
        else:
            stack.extend(((b,IV(h.l,q.l),d+1),(b,IV(q.h,h.h),d+1)))
    print("Independent outer cover:",count,depth,flush=True)

if __name__=="__main__":
    if not __debug__:raise RuntimeError("Run without -O.")
    local()
    outer()
    print("PASS, unique minimizer and strict ratio bracket",g0.l,g1.h)
