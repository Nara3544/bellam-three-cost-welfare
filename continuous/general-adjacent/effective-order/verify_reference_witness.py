#!/usr/bin/env python3
"""Closed-form exact check for the explicit finite staircase witness cap.

The fixed-scale arithmetic and Bellam family formula below are reproduced from
continuous/global/verify_family.py at 966b7b1ff457a50235b5e0ed1ea742105c612660;
only the selected rational point and the finite error check are used.
"""
from functools import lru_cache as cache

Q=10**90
def up(a,b):
    assert b>0
    return -(-a//b)

class I:
    """Closed fixed-point interval, with integer endpoints at common scale Q."""
    __slots__=("l","r")
    def __init__(self,l,r=None):
        self.l=l;self.r=l if r is None else r
        assert self.l<=self.r
    def __add__(self,v):
        if type(v) is int:v=I(v*Q)
        return I(self.l+v.l,self.r+v.r)
    __radd__=__add__
    def __neg__(self):
        return I(-self.r,-self.l)
    def __sub__(self,v):
        return self+(-v)
    def __rsub__(self,v):
        return -self+v
    def __mul__(self,v):
        if type(v) is int:v=I(v*Q)
        t=(self.l*v.l,self.l*v.r,self.r*v.l,self.r*v.r)
        return I(min(t)//Q,up(max(t),Q))
    __rmul__=__mul__
    def inv(self):
        assert self.l>0
        return I(Q*Q//self.r,up(Q*Q,self.l))
    def __truediv__(self,v):
        if type(v) is int:v=I(v*Q)
        return self*v.inv()
    def __rtruediv__(self,v):
        return self.inv()*v

def rat(a,b):
    return I(a*Q//b,up(a*Q,b))

def point(decimal):
    a,b=decimal.split(".")
    assert len(b)<=90
    return I(int(a+b.ljust(90,"0")))

def atanh2(a,b):
    # Bounds 2 atanh(a/b), 0<=a/b<=1/3; after 100 terms the omitted
    # tail is at most 3*(a/b)^201.
    assert 0<=3*a<=b
    l=r=0
    lo=a*Q//b; hi=up(a*Q,b)
    l2=lo*lo//Q; h2=up(hi*hi,Q)
    for n in range(1,200,2):
        l+=2*lo//n; r+=up(2*hi,n)
        lo=lo*l2//Q; hi=up(hi*h2,Q)
    return I(l,r+3*hi)
LOG2=atanh2(1,3)

@cache(None)
def logpt(t):
    # t represents t/Q in this and subsequent point functions.
    assert t>0
    a=t; b=Q; k=0
    while a<b:
        a*=2;k-=1
    while a>=2*b:
        b*=2;k+=1
    return k*LOG2+atanh2(a-b,a+b)

@cache(None)
def exppt(t):
    assert 0<=t<=8*Q
    # Sum 0..144, tail <= twice term 144.
    l=r=u=v=Q
    for n in range(1,145):
        u=u*t//(Q*n); v=up(v*t,Q*n)
        l+=u; r+=v
    return I(l,r+2*v)

@cache(None)
def Vpt(t):
    # Integral from 0 to t/Q of (1-exp(-z))/z dz. Stop after 144
    # alternating terms, allowing for the next (positive) term.
    assert 0<=t<=8*Q
    u=v=Q;l=r=0
    for n in range(1,145):
        u=u*t//(Q*n);v=up(v*t,Q*n)
        if n%2:
            l+=u//n;r+=up(v,n)
        else:
            l-=up(v,n);r-=u//n
    return I(l,r+up(v,144))

@cache(None)
def Wpt(b,h):
    assert 0<b<=h
    return 1/exppt(h-b)+(1+I(h))*exppt(b)*(logpt(h)-logpt(b)-Vpt(h)+Vpt(b))

def terms(b,h):
    assert 0<b.l<=b.r<=h.l
    s=1+h
    x=I(exppt(h.l-b.r).l,exppt(h.r-b.l).r)
    m=(1+b)*x-s
    W=I(Wpt(b.r,h.l).l,Wpt(b.l,h.r).r)
    Z=s-b*W
    return x,s,m,W,Z

def value(b,h,A):
    x,s,m,W,Z=terms(b,h)
    assert b.l==b.r and h.l==h.r
    U=s*(logpt(h.l)-logpt(b.l))+1-h+(b-1)*W
    return s+m*W-A*U

b0=point("0.06787250521300975685506941520782467107697885971384721802843761648878266")
h0=point("0.64036074021310112908599947271810195317464464868245689382282400732801116")

if not __debug__:
    raise RuntimeError("run without -O")
# Exact standard-library directed evaluation at the pinned rational b0,h0.
g_lo=rat(801503735,10**9)
g_hi=rat(801503736,10**9)
assert value(b0,h0,g_lo/(1-g_lo)).l>0
assert value(b0,h0,g_hi/(1-g_hi)).r<0
x,_,mn,_,_=terms(b0,h0)
den=(1+b0)*x-1
horizon=(1+b0)*x/den
a=b0*x/den
p=1/x
m=mn/den
def strict_between(z,lo,hi):
    assert z.l>lo.r and z.r<hi.l
strict_between(horizon,rat(2119835,10**6),rat(212,100))
strict_between(a,rat(1347338,10**7),rat(134734,10**6))
strict_between(p,rat(564119,10**6),rat(564121,10**6))
strict_between(m,rat(2829,10**4),rat(283,10**3))
print("PASS exact reference parameters")
# These are exact rational directed upper/lower endpoints, not rounded floats.
from fractions import Fraction as F
al,pl,ml,mh=F(1347338,10**7),F(564119,10**6),F(2829,10**4),F(283,10**3)
Hl=F(2119835,10**6)
gl,gh=F(801503735,10**9),F(801503736,10**9)
lam=1-gl
lambda_m_upper=lam*mh
lip=max(lambda_m_upper/(pl*al**2),gh/(2*(Hl-1)))
assert gl>lambda_m_upper/(pl*al)  # N(a)>0; real positive first activation slack
assert lip<F(11,2)
n=12500
h=(1-al)/n
cap=F(101,126)
error=(1-pl)*h*max(1/ml,lip*(1+h)**2)/2
assert gh+error<cap
assert cap-(gh+error)>F(7,10**7)
print("PASS finite equal-revenue witness", n+1, "cost values, all exact")
