#!/usr/bin/env python3
"""Interval proof of the two-parameter minimum using only Python 3 standard-library integers."""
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

def grad(b,h,A):
    # Derivatives of (N-AU)/(1+h), without logarithms.
    x,s,m,W,Z=terms(b,h)
    return ((A-m/b)*Z-b*x*W)/s, ((m+h)*W+(m-A*(x*(h*h+1)+b-1))/(s*h*x))/s

def hessian(b,h,A):
    # Hessian of N-AU (not divided by 1+h).
    x,s,m,W,Z=terms(b,h)
    Wb=W-s/b; Wh=(W+1/(h*x))/s
    Wbb=Wb+s/(b*b);Wbh=Wh-1/b;Whh=-1/(h*h*x)
    fb=(b-1)*x*W-2*b*x*Wb+m*Wbb-A*(W+b*Wb)
    fh=(m+h+1)*W+2*(m+h)*Wh+m*Whh-A*(1/h-1/(h*h)+(b-1)*Whh)
    fc=-b*x*(W+Wh)+(m+h)*Wb+m*Wbh-A*(b*Wh-1)
    return fb,fc,fh

B=I(69*Q//1024,70*Q//1024)
H=I(655*Q//1024,656*Q//1024)
b0=point("0.06787250521300975685506941520782467107697885971384721802843761648878266")
h0=point("0.64036074021310112908599947271810195317464464868245689382282400732801116")
g0=point("0.80150373513418632624438539988338877096144671240647")
g1=g0+rat(1,10**50)
A0=g0/(1-g0);A1=g1/(1-g1)
assert g0.l==g0.r and g1.l==g1.r and g1.r-g0.l==Q//10**50
assert A1.r<81*Q//20 and A0.l>4*Q
def inner():
    Fxx,Fxy,Fyy=hessian(B,H,I(4*Q,81*Q//20))
    det=(Fxx-1)*(Fyy-1)-Fxy*Fxy
    print("Local Hessian: lower bounds on Fbb and det(Hess F - Id):",Fxx.l//Q,det.l//Q)
    assert Fxx.l>Q and det.l>0
    assert B.l<b0.l<B.r and H.l<h0.l<H.r
    for A in [A0,A1]:
        F=value(b0,h0,A)
        gb,gh=grad(b0,h0,A)
        fb=gb*(1+h0);fh=gh*(1+h0)+F/(1+h0)
        support=F+fb*(B-b0)+fh*(H-h0)
        print("F and affine minorant at scale 10^52:", (F.l//10**38,up(F.r,10**38)), (support.l//10**38,up(support.r,10**38)))
        if A is A0:
            assert support.l>0
        else:
            assert F.r<0 and support.l>-(Q//10**47)
    r=Q//10**23
    inner_b=I(b0.l-r,b0.r+r);inner_h=I(h0.l-r,h0.r+r)
    x=terms(inner_b,inner_h)[0]; y=(1+inner_b)*x
    HH=y/(y-1); ww=x*inner_b/(y-1)
    assert point("2.119835738676199823830").l<HH.l<=HH.r<point("2.119835738676199823831").l
    assert point("0.134733839031959287030").l<ww.l<=ww.r<point("0.134733839031959287031").l


def grid(a,b,inner):
    return sorted({Q*(2**max(i,0))//(2**max(-i,0)) for i in range(a,b+1)}|{inner.l,inner.r})
def outer():
    bs=grid(-16,2,B);hs=grid(-2,3,H)
    stack=[(I(l,r),I(u,v),0) for l,r in zip(bs,bs[1:]) for u,v in zip(hs,hs[1:])]
    cnt=[0,0,0,0];dmax=0
    while stack:
        b,h,d=stack.pop()
        dmax=max(d,dmax)
        if B.l<=b.l and b.r<=B.r and H.l<=h.l and h.r<=H.r:
            cnt[0]+=1
            continue
        k=h-b
        if k.r<Q//4 or k.l>4*Q:
            cnt[1]+=1
            continue
        p=(b.l+b.r)//2; t=(h.l+h.r)//2
        if b.r<h.l:
            if 20*(Q+b.l)*exppt(k.l).l>81*(Q*k.r+up(k.r*k.r,2)):
                cnt[1]+=1
                continue
            f=value(I(p),I(t),A1)/(1+I(t))
            a,c=grad(b,h,A1)
            if (f+a*(b-I(p))+c*(h-I(t))).l>0:
                cnt[2]+=1
                continue
        assert d<60,(b,h)
        cnt[3]+=1
        if b.r-b.l>h.r-h.l:
            stack.extend([(I(b.l,p),h,d+1),(I(p,b.r),h,d+1)])
        else:
            stack.extend([(b,I(h.l,t),d+1),(b,I(t,h.r),d+1)])
    print("Counts inner, outside, positive, split; max depth",cnt,dmax)
if __name__=="__main__":
    if not __debug__:raise RuntimeError("Run without -O.")
    inner();outer()
    print("Original parameters: unique minimizer localized.")
    print("Strict value bounds, at scale 10^50:",g0.l//10**40,g1.l//10**40)
