#!/usr/bin/env python3
"""Two-parameter Bellam problem. Python integers with directed endpoints only."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations

S = 10**202
DEG = 134
LOG_N = 300

class I:
    __slots__ = ('l','h')
    def __init__(self,l,h):
        assert type(l) is type(h) is int and l <= h
        self.l,self.h = l,h
    def __add__(x,y):
        if isinstance(y,Jet): return NotImplemented
        y = at(y)
        return I(x.l+y.l,x.h+y.h)
    __radd__ = __add__
    def __neg__(x):
        return I(-x.h,-x.l)
    def __sub__(x,y):
        return x+(-y)
    def __rsub__(x,y):
        return (-x)+y
    def __mul__(x,y):
        if isinstance(y,Jet): return NotImplemented
        if type(y) is int:
            return I(x.l*y,x.h*y) if y>=0 else I(x.h*y,x.l*y)
        y = at(y)
        p = (x.l*y.l,x.l*y.h,x.h*y.l,x.h*y.h)
        return I(min(p)//S,-(-max(p)//S))
    __rmul__ = __mul__
    def __truediv__(x,y):
        if isinstance(y,Jet): return NotImplemented
        if type(y) is int and y>0:
            return I(x.l//y,-(-x.h//y))
        y = at(y)
        assert y.l > 0
        return x*I(S*S//y.h,-(-S*S//y.l))
    def __rtruediv__(x,y):
        return at(y)/x
    def absbound(x):
        return max(abs(x.l),abs(x.h))
    def center(x):
        return (x.l+x.h)//2

def at(x):
    if isinstance(x,I): return x
    if type(x) is int: return I(S*x,S*x)
    assert isinstance(x,F)
    return I((S*x)//1,-((-S*x)//1))

def hull(x,y):
    return I(at(x).l,at(y).h)

def arctanh2(z):
    assert z.l>=0 and 2*z.h<=S
    b=z*z
    s=at(0)
    for i in range(2*LOG_N-1,0,-2):
        s = at(2)/i+b*s
    # 2 z^(2N+1)/((2N+1)(1-z^2)) <= 2^(-2N) for N >= 1.
    return z*s+I(0,-(-S//(1<<(2*LOG_N))))


@lru_cache(None)
def logratio(r,a):
    x=(r+a)/r
    n=0
    while x>=2:
        n+=1
        x/=2
    return n*LOG2+arctanh2(at((x-1)/(x+1)))

@lru_cache(None)
def exponential(a):
    x=at(a)
    assert x.l>=0 and x.h<=4*S
    z=s=at(1)
    n=DEG if a.denominator>10**40 else 42
    for k in range(1,n+1):
        z=z*x/k
        s=s+z*(-1)**k
    em=hull(s-z*x/(n+1),s)
    return 1/em,em

@lru_cache(None)
def fields(r,a):
    # Return h, G-A, and 1+r+A-rh.  r,a are exact positive Fractions.
    assert type(a) is F and type(r) is F and r>0 and a>0
    x,y=at(r),at(a)
    log=logratio(r,a)
    z=at(1)
    b=log                                  # integral x^k / (k! (r+x))
    s=at(0)
    n=DEG if a.denominator>10**40 else 42
    for k in range(n+2):
        z=z*y/(k+1)
        u=(1+x+y)*b-z                      # extra factor 1+A-x
        s=s+u*(-1)**k
        if k==n: upper=s
        b=(z-x*b)/(k+1)
    h0=hull(s,upper)
    g=(x-1)*h0+(1+x+y)*log-2*y
    return 1+h0,g,1+y-x*h0

def price(r,a):
    return (1+at(r))*exponential(a)[0]

def excess(r,a):
    return price(r,a)-1-at(r)-at(a)

def vfun(r,a):
    return a+r-1+(1-at(r))*exponential(a)[1]

CAP=at(F(101,25))
R0,R1,A0,A1=map(F,('.0677','.0681','.5723','.5727'))
K0=F(4)
K1=F(101,25)

def exclude(r,s,a,b):
    C,D=price(r,a),excess(r,a)
    G0=at(b*(1+b/4))
    if (C-CAP*G0).l>0: return 'C'
    if r==0:
        if (C+D*logratio(s,a)-CAP*G0).l>0: return 'small'
        return
    if (excess(s,a)-CAP*at(s)).l>0: return 'active'
    h0,g0,j0=fields(s,a)
    h1,g1,j1=fields(r,b)
    km=(C+D*(h0-1))/(at(b)+g1)
    if km.l>CAP.h: return 'value'
    kp=(price(s,b)+excess(s,b)*(h1-1))/(at(a)+g0)
    k=hull(km,I(min(CAP.h,kp.h),min(CAP.h,kp.h)))
    J=hull(j0,j1)
    Delta=hull(excess(s,a)/at(s),excess(r,b)/at(r))
    hr=hull(h0,h1)
    X=J*(k-Delta)-hull(exponential(a)[0],exponential(b)[0])*hull(r,s)*hr
    if X.l>0 or X.h<0: return 'X'
    L=hull(r+a,s+b)
    P=hull(C,price(s,b))
    Y=hr*(P-1)+(hull(exponential(b)[1],exponential(a)[1])*hull(D,excess(s,b))
                 +k*hull(vfun(r,a),vfun(s,b)))/(L*(1+L))-k
    if Y.l>0 or Y.h<0: return 'Y'
    if R0<=r and s<=R1 and A0<=a and b<=A1 and k.l>=at(K0).h:
        return 'kept'

def cover():
    count=Counter()
    def walk(r,s,a,b,depth):
        reason=exclude(r,s,a,b)
        if reason:
            count[reason]+=1
            return depth
        assert depth<64
        if (s-r)*4>b-a:
            u=(r+s)/2
            layers=((r,u,a,b),(u,s,a,b))
        else:
            u=(a+b)/2
            layers=((r,s,a,u),(r,s,u,b))
        return max(walk(*child,depth+1) for child in layers)
    depth=walk(F(0),F(32),F(1,5),F(4),0)
    print('PASS stationary cover K<=101/25 depth',depth,'leaves',sum(count.values()),
          'reasons',sorted(count.items()))
    assert count['kept']>0
    print('PASS retained inside',R0,R1,A0,A1,K0,K1)

class Jet:
    __slots__=('v','d')
    def __init__(self,v,d=(0,0,0)):
        self.v=at(v)
        self.d=tuple(map(at,d))
        assert len(self.d)==3
    def __add__(x,y):
        y=jet(y)
        return Jet(x.v+y.v,[a+b for a,b in zip(x.d,y.d)])
    __radd__=__add__
    def __neg__(x):
        return Jet(-x.v,[-a for a in x.d])
    def __sub__(x,y):
        return x+(-y)
    def __rsub__(x,y):
        return (-x)+y
    def __mul__(x,y):
        y=jet(y)
        return Jet(x.v*y.v,[a*y.v+b*x.v for a,b in zip(x.d,y.d)])
    __rmul__=__mul__
    def __truediv__(x,y):
        y=jet(y)
        v=x.v/y.v
        return Jet(v,[(a-b*v)/y.v for a,b in zip(x.d,y.d)])
    def __rtruediv__(x,y):
        return jet(y)/x

def jet(x):
    return x if isinstance(x,Jet) else Jet(x)

def system(rl,rh,al,ah,kl,kh):
    r,A,K=hull(rl,rh),hull(al,ah),hull(kl,kh)
    h=hull(fields(rh,al)[0],fields(rl,ah)[0])
    ep=hull(exponential(al)[0],exponential(ah)[0])
    em=hull(exponential(ah)[1],exponential(al)[1])
    L=r+A
    hq=(h+em/L)/(1+L)
    h=Jet(h,(h-(1+L)/r+hq,hq,0))
    log=Jet(hull(logratio(rh,al),logratio(rl,ah)),(1/L-1/r,1/L,0))
    r=Jet(r,(1,0,0))
    A=Jet(A,(0,1,0))
    K=Jet(K,(0,0,1))
    ep=Jet(ep,(0,ep,0))
    em=Jet(em,(0,-em,0))
    L=r+A
    C=(1+r)*ep
    D=C-1-L
    G=(r-1)*(h-1)+(1+L)*log-A
    T=1+L+D*h-K*G
    X=(1+L-r*h)*(K-D/r)-r*h*ep
    Y=h*(C-1)+(em*D+K*(r*(1-em)+A-1+em))/(L*(1+L))-K
    return T,X,Y

def determinant(M):
    det=at(0)
    for p in permutations(range(3)):
        inversions=sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))
        det+=(-1)**inversions*M[0][p[0]]*M[1][p[1]]*M[2][p[2]]
    return det

LOG2=arctanh2(at(1)/3)

CENTER=tuple(map(F,(
    '.06787250521300975685506941520782467107697885971384721802843761648878266025845714024416636725388927805249199530354127924590812218058080630007227818492609515173581',
    '.5724882350000913722309300575102772820976657889686096757943863908392285050053877547704607842102792362849763299777445136304437535750717138384906780826434193200909',
    '4.0378781720452743227865528788460862531206852947737862830256843720010868805338101564665844537399902470866530794450312340855449047068237304609274575173193553469')))

def exact():
    r,a,k=CENTER
    assert R0<r<R1 and A0<a<A1 and K0<k<K1
    assert system(r,r,a,a,K1,K1)[0].v.h<0
    T,X,Y=system(R0,R1,A0,A1,K0,K1)
    J=[T.d,X.d,Y.d]
    det=determinant(J)
    print('Jacobian determinant interval outward to units',det.l//S,-(-det.h//S))
    assert det.h< -100*S
    assert max(z.absbound() for row in J for z in row)<500*S
    e=max(y.v.absbound() for y in system(r,r,a,a,k,k))
    assert e*10**154<S
    print('PASS trial K<101/25; interval determinant< -100, |entries|<500')
    print('PASS residual < 10^-154; coordinate errors < 10^-149')
    for name,x in zip(('r','A','K','gamma'),CENTER+(k/(1+k),)):
        low,high=(x-F(1,10**149)),(x+F(1,10**149))
        t=10**144
        n=(t*low)//1
        assert n+1>t*high and n<t*low
        print('PASS 144 decimals',name,str(n//t)+'.'+str(n%t).zfill(144))

if __name__=='__main__':
    if not __debug__: raise ValueError('enable assertion checks')
    exact()
    cover()
