"""Direct exact enclosure of the limit of m*rho_m.
Only nine scalar endpoint series are read. Log and exp use rational series.
"""
import sys, math
from pathlib import Path
from fractions import Fraction as F
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
from small.refine import B,S,U,Z

def point(n):return B(n*S)
def interval(a,b):
    assert a<=b
    return B((a*S)//1,-((-b*S)//1))
def dec(n,ceil=False):
    s=F(n,S)*10**26
    k=-(-s//1) if ceil else s//1
    return str(k//10**26)+'.'+str(k%10**26).zfill(26)
def show(name,x):
    assert 0<x.l<=x.h and (x.h-x.l)*10**27<S
    print(name,'['+dec(x.l)+','+dec(x.h,True)+']')

def sqrt(x):
    assert 0<x.l<=x.h
    return B(math.isqrt(x.l*S),math.isqrt(x.h*S)+1)
def lognear(x):
    # ln x = 2 atanh((x-1)/(x+1)). Use |z|<=1/3.
    assert x.l>=S and x.h<=2*S
    z=(x-U)/(x+U)
    t=z;res=Z
    for i in range(64):
        res=res+t/point(2*i+1)
        t=t*z*z
    return point(2)*res+interval(0,F(3,3**129))
def expsum(x,weighted=False):
    # e^x, or sum_{n>=1} x^n/(n*n!)
    assert x.mag()<=2*S
    t=U;s=Z if weighted else U
    for n in range(1,81):
        t=t*x/point(n)
        s=s+(t/point(n) if weighted else t)
    pad=F(2**82,math.factorial(81))
    return s+interval(-pad,pad)

def run(log):
    a={}
    with (log/'curves.txt').open() as fp:
        assert tuple(map(int,next(fp).split())) in [(11,7,13,96,48,8,13),(11,7,14,128,54,8,13)]
        for k in ('r','Q','d','K','ell','C','mass','c','nu'):
            key,l,h,*other=next(fp).split()
            assert k==key and len(other)==22
            a[k]=interval(F(l),F(h))
    r,Q,d,K,M,c,nu=(a[k] for k in ['r','Q','d','K','mass','c','nu'])
    two=point(2)
    assert 0<r.l<=r.h<Q.l<=Q.h<S
    h2=lognear(Q/(point(8)*r))+point(3)*lognear(two)+expsum(-two*Q,True)-expsum(-two*r,True)
    e=expsum(r-Q)
    l1=U+Q-r*M
    l2=two*(U+Q)-two*(U+r)*M+e*e+two*(U+Q)*expsum(two*r)*h2
    z=(c+(K-d/r)*(M-l1))/two+d/(r*r)*(l2-l1/two)
    v=sqrt(z/nu)
    limit=(U-e)/(r*v)
    for name,x in [('lambda2',l2),('Z0',z),('v0',v),('limit',limit)]:
        show(name,x)
    assert interval(F('1.9015'),F('1.9016')).l<limit.l<=limit.h<interval(F('1.9015'),F('1.9016')).h
    print('PASS limit from scalar endpoints')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    run(Path(sys.argv[1]) if len(sys.argv)>1 else root/'logs')
