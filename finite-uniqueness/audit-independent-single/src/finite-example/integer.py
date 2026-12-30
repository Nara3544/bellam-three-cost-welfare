"""Stand-alone integer certificate for the seven finite Hessian witnesses.

No binary64 or special function is used. Rows have a scaled argument; the
dropped coefficients are bounded by the first dropped term. The depth-two
value is computed separately, with no projection at all.
"""
from pathlib import Path
from fractions import Fraction as F
import sys
here=Path(__file__).resolve().parent
S=1<<176
U=1024
R=F(3,2)

class I:
    __slots__='l','h'
    def __init__(self,l,h):
        assert l<=h
        self.l=l
        self.h=h
    def __neg__(self):return I(-self.h,-self.l)
    def __add__(self,b):return I(self.l+b.l,self.h+b.h)
    def __sub__(self,b):return I(self.l-b.h,self.h-b.l)
    def __mul__(self,b):
        a,c,d,e=self.l*b.l,self.l*b.h,self.h*b.l,self.h*b.h
        return I(min(a,c,d,e)//S,-(-max(a,c,d,e)//S))
    def inv(self):
        assert self.l>0
        return I((S*S)//self.h,-((-S*S)//self.l))
    def mag(self):return max(-self.l,self.h)
    def scale(self,n):return I(n*self.l,n*self.h)
    def bounds(self):return F(self.l,S),F(self.h,S)
def number(x):
    if isinstance(x,I):return x
    f=F(x)*S
    return I(f//1,-(-f//1))

class J:
    __slots__='a','b','c'
    def __init__(self,a,b=0,c=0):
        self.a=number(a);self.b=number(b);self.c=number(c)
    def __neg__(self):return J(-self.a,-self.b,-self.c)
    def __add__(self,t):return J(self.a+t.a,self.b+t.b,self.c+t.c)
    def __sub__(self,t):return J(self.a-t.a,self.b-t.b,self.c-t.c)
    def __mul__(self,t):
        return J(self.a*t.a,self.a*t.b+self.b*t.a,self.a*t.c+self.b*t.b+self.c*t.a)
    def inv(self):
        d=self.a.inv()
        e=-(d*self.b*d)
        return J(d,e,-d*(self.b*e+self.c*d))
    def __truediv__(self,t):return self*t.inv()
    def mag(self):return self.a.mag()+self.b.mag()+self.c.mag()

O=J(1);zero=J(0);rad=J(R);recip=J(1/R)
def width(a,v):
    d=F(v,U)
    return J(a,(1-a)*d,-(1-a)*d*d/2)
def prefix(r,Z,K,N):
    # Advance each of the zero-width rows, using t^0,t^1,t^2 only.
    # Higher powers vanish identically mod xi^3, with xi=U*direction.
    a=width(0,F(1,N))
    f,g,h,q=Z,zero,zero,r
    for _ in range(N):
        q=q+a
        d=a/q
        f,g,h=f+a*g,(O-a)*g+a*K+d*f,h+d*d*f
    assert not (g.a.mag() or h.a.mag() or h.b.mag())
    return (f,g,h),q

def major(q,b,p,Z,K):
    # Extend the root exactly. The previous z^1 coefficient needed at t=0
    # has only one right turn, at j, and its earlier input is just Z.
    f,g,h=p
    w=f+g+h
    for i,a in enumerate(b):
        t=z=zero
        for j in reversed(range(i)):
            at=b[j]*t
            z=z+at*(K+Z/(q[j+1]-at))
            t=b[j]+(O-b[j])*t
        lower=f+t*(g+t*h)+z
        w=w+a*(K+lower/q[i])
    return w

def true(q,b,p,K,D):
    # Coefficients of t=R*x. Norms of all Jets use the sum of absolute
    # coefficients in xi, and coefficientwise l1 for series in x.
    f,g,h=p
    c=[f,rad*g,rad*rad*h]+[zero]*(D-2)
    e=0
    for i,a in enumerate(b):
        u=a*recip
        v=O-a
        assert u.mag()+v.mag()<=S and u.mag()+a.mag()<=S
        d=rad*a/q[i+1]
        t=d.mag()
        assert t<S
        # Horner substitution to c(x+u)
        for j in reversed(range(D)):
            for k in range(j,D):
                c[k]=c[k]+u*c[k+1]
        z=zero
        l=r=O
        out=[c[0]]
        for j in range(D):
            z=d*(z+r*c[j])
            l,r=l*v,r*(-a)
            out.append(l*c[j+1]+z)
        out[1]=out[1]+rad*a*K
        # Entire neglected part is z1*x^(D+1)/(1-d*x).
        z1=d*(z+r*c[D])
        e=-((-(e+z1.mag())*S)//(S-t))
        c=out
    w=zero
    for x in reversed(c):w=recip*w+x
    return w.c+I(-e,e),e

def fmt(x):
    a,b=x.bounds()
    L=10**14
    def out(j):return str(j//L)+'.'+str(j%L).zfill(14)
    return '['+out(a*L//1)+','+out(-(-b*L//1))+']'

def process(m,n,k,r,a,goal,D,v):
    K=J(F(k,100))
    N=m-n
    C=(1+r)/(1-a)**n
    # All membership tests use exact fractions. -log(1-a)-a <= a^2/(2(1-a)).
    A=n*a
    assert F(9,500)<r<F(41,128) and 0<a<F(31,100)
    high=n*a*a/(2*(1-a))
    assert A+high<F(11,10) and high<F(37,500)
    assert A>max(F(7,20),F(63,200)+r/2,F(27,100)+F(73,100)*r)
    assert C-1-r-A<F(109,25)*r
    u=v[0]/U
    rr=J(r,(1+r)*u,(1+r)*u*u/2)
    b=[width(a,x) for x in v[1:]]
    q=[rr+J(0,F(1,U),-F(1,2*N*U*U))]
    for x in b:q.append(q[-1]+x)
    w=(sum(v)+1)/U
    Z=O+q[-1]-J(C,C*w,C*w*w/2)
    p,end=prefix(rr,Z,K,N)
    for t in 'abc':
        diff=getattr(q[0]-end,t)
        assert diff.l<=0<=diff.h
    h=major(q,b,p,Z,K)
    f,e=true(q,b,p,K,D+2)
    scale=2*U*U
    majorant=(q[-1].c-h.c).scale(scale)
    full=(q[-1].c-f).scale(scale)
    assert full.l>0 and majorant.l>0
    ratio=number(1)-full*majorant.inv()
    assert ratio.bounds()[0]>goal
    assert F(e*scale,S)<F(1,10**15)
    print('m',m,'T'+fmt(full),'That'+fmt(majorant),'ratio'+fmt(ratio),flush=True)
def run():
    if not __debug__:raise RuntimeError('requires assertions')
    data=iter(map(int,(here/'cases.txt').read_text().split()))
    for M,P in [(9,26000),(12,32480),(13,34280),(15,33336),(30,50980),(614,80001),(20000,80200)]:
        m,n,k,r,a,goal,D=(next(data) for _ in range(7))
        assert m==M and 1<=n<m and k==(436 if m in (15,20000) else 403) and P==goal
        v=[F(next(data),10**9) for _ in range(n+1)]
        process(m,n,k,F(r,10**11),F(a,10**11),F(goal,10**6),D,v)
    assert next(data,None)==None
    print('PASS seven finite bounds with integers, scaled rows and direct depth-two sums')
if __name__=='__main__':run()
