"""Independent differentiated forward polynomial and rational tests.

The program argument is a compiled copy of reference.cpp. No interval
exponentials or logarithms enter the exact computations on the Python side.
"""
import sys,subprocess
from fractions import Fraction as F
from math import prod
from itertools import combinations_with_replacement
from collect import transport,fields,H,G,N,D

class Jet:
    __slots__=('x','g','h')
    def __init__(self,x,g=0,h=0):self.x,self.g,self.h=x,g,h
    def __neg__(self):return Jet(-self.x,-self.g,-self.h)
    def __add__(self,b):
        if not isinstance(b,Jet):return Jet(self.x+b,self.g,self.h)
        return Jet(self.x+b.x,self.g+b.g,self.h+b.h)
    __radd__=__add__
    def __sub__(self,b):return self+-b
    def __rsub__(self,b):return b+-self
    def __mul__(self,b):
        if not isinstance(b,Jet):return Jet(self.x*b,self.g*b,self.h*b)
        return Jet(self.x*b.x,self.x*b.g+self.g*b.x,self.x*b.h+2*self.g*b.g+self.h*b.x)
    __rmul__=__mul__
    def __rtruediv__(self,b):
        x=F(1)/self.x
        return b*Jet(x,-x*x*self.g,x*x*(2*x*self.g*self.g-self.h))
    def __truediv__(self,b):return self*(F(1)/b)

def primal(r,a,K,w,degree):
    """Compute right after every projection by ordinary polynomial division."""
    n=len(a)
    q=Jet(r,w[0])
    widths=[Jet(b,v) for b,v in zip(a,w[1:])]
    C=(1+q)/prod(1-b for b in widths)
    start=1+q+sum(widths)-C
    poly=[start]
    root=start
    for i,b in enumerate(widths):
        root+=b*(K+poly[0]/q)
        if i+1==n:break
        q+=b
        def composite(step):
            # Horner at b + step*t.
            z=[poly[-1]]
            for c in reversed(poly[:-1]):
                z=[z[0]*b+c]+[z[j]*b+z[j-1]*step for j in range(1,len(z))]+[z[-1]*step]
            return z+[Jet(0)]*(degree+1-len(z))
        v=composite(1-b)
        y=composite(-b)
        x=Jet(0)
        h=b/q
        for j in range(1,degree+1):
            x=h*(x+y[j-1])
            v[j]+=x
        v[1]+=b*K
        poly=v
    return 1+q+widths[-1]-root

def ev(mats,q,a):
    Z=q+a
    t=a/Z
    pw={}
    def entry(p):
        y=0
        for key,c in p.d.items():
            if key not in pw:
                i,j,l=key
                pw[key]=Z**i*t**j*(1-t)**l
            y+=pw[key]*c
        return y
    return [[[entry(x) for x in row] for row in m] for m in mats]

def dot(u,v):return sum(x*y for x,y in zip(u,v) if x and y)
def act(A,y):return [dot(r,y) for r in A]
def row(l,A):return [dot(l,c) for c in zip(*A)]
def plus(*xs):return [sum(col) for col in zip(*xs)]
def scale(h,x):return [h*u for u in x]
def basis(i):return [int(j==i) for j in range(N)]

def variation(points,a,K,w,fixed):
    """All contractions in the expansion used in balance.hpp, before bounds."""
    r,Q=points[0],points[-1]
    rho=w[0]
    eps=sum(w)
    h=prod(1-b for b in a)
    C=(1+r)/h
    d=C-1-Q
    gamma=r/(1+r)
    dr=-gamma*C
    cr=dr+d-K*r
    ce=C-1
    y=plus(basis(0),scale(Q,basis(1)))
    W=plus(basis(1),scale(1/Q,basis(H)),basis(G))
    u=[0]*N
    ell=0
    parts=[]
    eta=eps
    for q,b,v,(A,R,S,E,B,J) in reversed(list(zip(points,a,w[1:],fixed))):
        eta-=v
        l=b*v/(1-b)
        t=b*eta/q
        ell+=l
        delta=plus(scale(v,act(R,y)),scale(t,act(S,y)))
        source=plus(scale(v*v,act(E,y)),scale(2*v*t,act(B,y)),scale(t*t,act(J,y)))
        def X(z):return plus(scale(v,act(R,z)),scale(t,act(S,z)))
        parts.append((A,b,v,l,delta,source,X(W),X(u)))
        u=plus(act(A,u),scale(b,delta))
        y=act(A,y)
        W=act(A,W)
    assert eta==rho
    h=1+y[H]
    b=W[H]
    L=(1+Q)/r-h
    rr=C*h*(gamma*gamma-1/(1+r)**2)+(d-K*r)*((1+Q)/r**2-L)+K*L-2*dr*L
    re=-C*h*gamma-(d-K*r)/r-ce*L+cr*b
    z=C*h*ell**2+2*C*ell*u[H]
    lam=plus(scale(d,basis(H)),scale(-K,basis(G)))
    mu=basis(H)
    check=0
    for A,v,x,l,delta,source,DW,Du in reversed(parts):
        m=dot(mu,delta)
        check+=v*m
        rm=(-C*h*gamma-C*L)*l+cr*v*m
        em=C*(h+b)*l+ce*v*m+v*dot(lam,DW)
        z+=C*h*(x/(1-v))**2+dot(lam,source)+2*(rm*rho+em*eps+v*dot(lam,Du))
        lam=row(lam,A)
        mu=row(mu,A)
    assert u[H]==check
    ee=C*h-lam[H]/Q**2+2*ce*b
    return 1+Q+d*h-K*y[G],z+rr*rho**2+2*re*rho*eps+ee*eps**2

def within(seq,x):
    lo,hi=[F(float.fromhex(z)) for z in seq]
    assert lo<=x<=hi,(float(lo),float(x),float(hi))
def cpp(exe,mats):
    lines=subprocess.check_output([exe],text=True).splitlines()
    local={}
    h={}
    for line in lines:
        typ,*vals=line.split()
        ii=tuple(map(int,vals[:-2]))
        v=vals[-2:]
        if typ=='m':
            i,j,k,r,c=ii
            if (i,j) not in local:local[i,j]=ev(mats,F(i,128),F(j,1024))
            within(v,local[i,j][k][r][c])
        else:
            assert typ in ('f','g','h')
            if typ=='f':degree,=ii
            h[(typ,*ii)]=v
    assert len(lines)==20*5*N*N+111 and len(local)==20 and len(h)==111
    print('PASS rational matrices vs two interval implementations',20*5*N*N,'entries, including a=0')
    p=F(9,128)
    a=[F(i,128) for i in range(5,13)]
    K=F(17,4)
    dirs=[]
    for i,j in combinations_with_replacement(range(9),2):
        if i!=j and (i+j)%3:continue
        w=[int(k==i or k==j) for k in range(9)]
        dirs.append(w)
    dirs.extend([[(-1)**i*(i+1) for i in range(9)],[8]+[-1]*8])
    for w in dirs:
        z=primal(p,a,K,w,degree)
        within(h['f',degree],z.x)
        u=[w[0],sum(w),*w[1:]]
        def signed(terms):
            x=y=F(0)
            for b,seq in terms:
                l,v=sorted(F(float.fromhex(t))*b for t in seq)
                x+=l;y+=v
            return x,y
        l,v=signed((b,h['g',i]) for i,b in enumerate(u))
        assert l<=z.g<=v
        l,v=signed((b*c,h['h',i,j]) for i,b in enumerate(u) for j,c in enumerate(u))
        assert l<=z.h<=v
    print('PASS projected polynomial vs integral tape D',degree,'directions',len(dirs))
def exact(mats):
    cases=0
    for n in (1,3,7):
        r=F(9,128)
        K=F(17,4)
        a=[F(i+5,128) for i in range(n)]
        points=[r]
        for b in a:points.append(points[-1]+b)
        fixed=[ev(mats,q,b) for q,b in zip(points,a)]
        for i,j in combinations_with_replacement(range(n+1),2):
            w=[F(int(k==i)+int(k==j)) for k in range(n+1)]
            z=primal(r,a,K,w,D)
            x,b=variation(points,a,K,w,fixed)
            assert z.x==x and z.h==b,(n,i,j,float(z.h),float(b))
            cases+=1
    print('PASS exact value and every Hessian polarization m=1,3,7 D',D,'cases',cases)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    m=fields()
    exact([transport(),*m])
    cpp(sys.argv[1],m)
