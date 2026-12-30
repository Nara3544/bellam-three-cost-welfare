"""Rational intervals for (W1)-(W12). No third-party dependencies."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import re
root=Path(__file__).resolve().parents[1]
scale=1<<144
class I:
    def __init__(self,a,b=None):
        if b is None:b=a
        assert a<=b
        self.l=F((a*scale)//1,scale)
        self.h=-F((-b*scale)//1,scale)
    def __neg__(self):return I(-self.h,-self.l)
    def __add__(self,x):
        x=asI(x);return I(self.l+x.l,self.h+x.h)
    __radd__=__add__
    def __sub__(self,x):return self+-asI(x)
    def __rsub__(self,x):return -self+x
    def __mul__(self,x):
        x=asI(x)
        a=[u*v for u in [self.l,self.h] for v in [x.l,x.h]]
        return I(min(a),max(a))
    __rmul__=__mul__
    def __truediv__(self,x):
        x=asI(x);assert x.l>0
        return self*I(1/x.h,1/x.l)
    def __rtruediv__(self,x):return asI(x)/self
    def __pow__(self,n):
        assert n>=0 and self.l>=0
        return I(self.l**n,self.h**n)
    def signed(self):
        assert self.l<0<self.h
    def inside(self,a,b):
        assert F(a)<self.l<=self.h<F(b),(a,b,str(self))
    def __str__(self):
        def part(n):
            s=10**11
            m=abs(n)
            return ('-' if n<0 else '')+str(m//s)+'.'+str(m%s).zfill(11)
        return '['+part(self.l*10**11//1)+','+part(-(-self.h*10**11//1))+']'
def asI(x):
    if isinstance(x,I):return x
    assert type(x) in (int,F),type(x)
    return I(x)
def exp01(x):
    x.inside(0,1)
    return sum(x**j/factorial(j) for j in range(42))+I(0,F(2,factorial(42)))
def ln_positive(x):
    z=(x-1)/(x+1);z.inside(0,'.83')
    return 2*sum(z**(2*j+1)/(2*j+1) for j in range(180))+I(0,2*z.h**361/(361*(1-z.h*z.h)))
def profile():
    r=I(F('.0678725052129'),F('.0678725052132'))
    A=I(F('.5724882349997'),F('.5724882350005'))
    K=I(F('4.037878172043'),F('4.037878172047'))
    for folder in ['logs','logs/mp']:
        row=next(s for s in (root/folder/'limit.txt').read_text().splitlines() if 'continuum stationary' in s)
        for key,Y in [('r',r),('A',A),('K',K)]:
            pair=re.search(r'\b'+key+r'=\[([^\]]+)\]',row)[1]
            a,b=map(F,pair.split(','))
            assert Y.l<a<=b<Y.h
    Q=r+A
    E=exp01(A)
    C=(1+r)*E
    d=C-1-Q
    f=1/E
    s=r/(1+r)
    T=1-1/C
    lo=d/((1+r)*K)
    nr=K-d/r
    gr=d/r**2
    RQ=K*(Q-1)+(d+K*(1-r))*f
    gQ=RQ/Q**2
    nQ=1+K-RQ/(Q*(1+Q))
    ll=ln_positive(Q/r)
    # Integrate the power series for exp(-x)/x, leaving the log term intact.
    t=ll+sum((-1)**j*(Q**j-r**j)/(j*factorial(j)) for j in range(1,42))
    t+=I(-F(2,factorial(42)),F(2,factorial(42)))
    M=(1+Q)*exp01(r)*t+f
    H=M-1
    J=1+Q-r*M
    G=(r-1)*H+(1+Q)*ll-A
    for v,l,h in [(r,'.0678','.068'),(Q,'.640','.641'),(K,'4.037','4.039'),
                  (d,'.252','.254'),(nr,'.28','.34'),(nQ,'4.20','4.30'),(gQ,'0','2.1'),
                  (M,'3','4'),(J,'1','1.5'),(s-lo,'0','.01'),(K+nr-nQ,'0','1'),
                  (d*(1-F('.15')+r),'.23','.26')]:
        v.inside(l,h)
    assert (Q/r).l>9 and exp01(I(F(1,2))).h**4<9
    bQ=H+nQ-gQ
    ig=(K*ll-(nQ-nr)-(gQ-gr))/2
    br=bQ-2*(1+Q)*ig+2*K*H
    L0=br-nr*M+gr*J
    gap=L0*s-nr*(1-s)*J
    ib=A*bQ-2*(1+Q)*(nQ-nr-r*ig)+2*K*(G-r*H)
    rootval=1+Q+d*M-K*G
    cap=T+(1+K-nQ)*(1-T)/gQ
    for value in (gap,ib,rootval):
        value.signed()
        value.inside('-.000000003','.000000003')
    br.inside(-69,-68);bQ.inside(4,5);L0.inside(6,7)
    cap.inside('.65','.7')
    print('PASS exact rational bounds, local limit boxes from both replays')
    for k,v in [('n(s)',nr),('n(T)',nQ),('g(r)',gr),('g(Q)',gQ),('J(r)',J),
                ('b(r)',br),('b(Q)',bQ),('L0',L0),('cap_at_sigma_0',cap),
                ('root',rootval),('A(s)-A(0)',gap),('integral_b',ib)]:
        print(k,str(v))
    print('PASS W3, W7 endpoint signs, W10 slope and W12 margin; W6 consistency')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    profile()
