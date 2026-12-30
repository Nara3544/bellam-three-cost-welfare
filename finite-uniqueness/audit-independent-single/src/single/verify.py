"""Verify the uniform trial with exact bivariate polynomial arithmetic.
Coefficients are integers divided by one positive integer per polynomial.
Usage: python3 -B single/verify.py scratch/trial.json
"""
from fractions import Fraction as F
from math import comb,factorial,lcm
from pathlib import Path
import sys,json
if not __debug__:raise RuntimeError('assertions required')

class P:
    def __init__(self,b=0,d=1):
        if not isinstance(b,dict):
            x=F(b)
            b={(0,0):x.numerator};d*=x.denominator
        assert type(d) is int and d>0
        self.b={k:x for k,x in b.items() if x}
        assert all(type(x) is int and min(k)>=0 for k,x in self.b.items())
        self.d=d
    def __add__(self,q):
        if not isinstance(q,P):q=P(q)
        d=lcm(self.d,q.d);s=d//self.d;u=d//q.d
        c={k:v*s for k,v in self.b.items()}
        for k,v in q.b.items():c[k]=c.get(k,0)+v*u
        return P(c,d)
    __radd__=__add__
    def __neg__(self):return P({k:-v for k,v in self.b.items()},self.d)
    def __sub__(self,q):return self+(-q if isinstance(q,P) else -P(q))
    def __rsub__(self,q):return -self+q
    def __mul__(self,q):
        if not isinstance(q,P):q=P(q)
        c={}
        for (i,j),v in self.b.items():
            for (k,l),w in q.b.items():
                key=(i+k,j+l);c[key]=c.get(key,0)+v*w
        return P(c,self.d*q.d)
    __rmul__=__mul__
    def __truediv__(self,q):
        assert type(q) is int and q>0
        return P(self.b,self.d*q)
    def __pow__(self,n):
        assert type(n) is int and n>=0
        x=P(1)
        for _ in range(n):x=x*self
        return x
    def at(self,v):
        assert v in (0,1)
        c={}
        for (i,j),w in self.b.items():
            k=(0,j)
            c[k]=c.get(k,0)+w*(v**i)
        return P(c,self.d)
    def step(self): # (u(t+p,y)-u(t,y))/p, p=y/7
        n=max(i for i,j in self.b)
        c={}
        for (i,j),w in self.b.items():
            for a in range(1,i+1):
                k=(i-a,j+a-1)
                c[k]=c.get(k,0)+w*comb(i,a)*7**(n-a+1)
        return P(c,self.d*7**n)
    def box(self): # t=x*(1-p)=(1-y/7)*x
        n=max(i for i,j in self.b)
        c={}
        for (i,j),w in self.b.items():
            for a in range(i+1):
                k=(i,j+a)
                c[k]=c.get(k,0)+w*comb(i,a)*(-1)**a*7**(n-a)
        return P(c,self.d*7**n)

def convert(A):
    # For each row multiply all Bernstein coefficients by n!
    n=len(A[0])-1
    coeff=[[comb(k,i)*factorial(i)*factorial(n-i) for i in range(k+1)] for k in range(n+1)]
    return [[sum(t*x for t,x in zip(c,row)) for c in coeff] for row in A]
def bisect(row):
    # integer numerator at each half, common denominator multiplied by 2**n
    u=list(row);a=[];b=[]
    while u:
        a.append(u[0]<<(len(u)-1));b.append(u[-1]<<(len(u)-1))
        u=[x+y for x,y in zip(u,u[1:])]
    return a,b[::-1]
def transpose(A):return list(map(list,zip(*A)))
def certify(k,f,detail=False):
    t=f.box()
    n=max(i for i,j in t.b);m=max(j for i,j in t.b)
    w=[[0]*(m+1) for i in range(n+1)]
    for (i,j),v in t.b.items():w[i][j]=v
    A=transpose(convert(transpose(convert(w))))
    d=t.d*factorial(n)*factorial(m)
    cells=0;depth=0;best=None
    def visit(B,d,h,x,y):
        nonlocal cells,depth,best
        cells+=1;depth=max(depth,h)
        assert cells<=100000 and h<=40
        v=min(min(row) for row in B)
        if v>0:
            z=F(v,d)
            if best is None or best>z:best=z
            return True
        if min(B[i][j] for i in (0,-1) for j in (0,-1))<=0:
            if detail:print('failed',k,h,(x,y),'box lower',float(F(v,d)),'corners',[float(F(B[i][j],d)) for i in (0,-1) for j in (0,-1)])
            return False
        second=(n==0 or (m and h%2))
        W=B if second else transpose(B)
        L,R=map(list,zip(*(bisect(r) for r in W)))
        mul=m if second else n
        if second:return visit(L,d<<mul,h+1,x,2*y) and visit(R,d<<mul,h+1,x,2*y+1)
        return visit(transpose(L),d<<mul,h+1,2*x,y) and visit(transpose(R),d<<mul,h+1,2*x+1,y)
    ok=visit(A,d,0,0,0)
    if ok:print('PASS',k,'degree',n,m,'cells',cells,'depth',depth,'lower*10^15 floor',int(best*10**15))
    return ok
def conditions(data):
    def decode(key):
        A=data['coeff'][key]
        assert len(A)==data['n']+1 and all(len(row)==data['m']+1 for row in A)
        return P({(i,j):v for i,row in enumerate(A) for j,v in enumerate(row)},data['scale'])
    B,V,D,U,S=map(decode,"PVDUS")
    assert not (B.at(0)-1).b and not D.at(0).b and not S.at(0).b
    t=P({(1,0):1});p=P({(0,1):1})/7
    K=(101+89*p)/25
    A=(573-453*p)/1000;r=(68+151*p)/1000;Q=r+A
    q=r+A*t*(17+22*t-7*t*t)/32
    w=A*(17+22*(2*t+p)-7*(3*t*(t+p)+p*p))/32
    a=p*w;Z=q+a;Y=Q-Z;z=Z-a*Y
    E=P(data['eps'][0])
    yield 'eps',E
    yield 'positive-step',w
    yield 'step-below-one',1-a
    yield 'denominator',z
    yield 'P-low',E+B.step()+w*B
    yield 'P-high',E-B.step()-w*B
    yield 'positive-P',B.at(1)-E
    hi=V.at(0)+1+Q;lo=U.at(0)+1+Q
    yield 'C-low',1+r-lo*(B.at(1)+E)
    yield 'C-high',hi*(B.at(1)-E)-1-r
    yield 'V',V.step()+w*V-w*Z*K
    yield 'D',z**3*(D.step()+w*(2-a)*D)-w*a*a*Y*z*z*D-2*w*a*Z*V
    yield 'U',w*Z*K-w*U-(1-a)*w*(q+a/2)*D-U.step()
    yield 'R',U-a*(q+a/2)*D
    yield 'S',w*Y*(U-a*q*D/2)-q*Z*S.step()
    yield 'final',r*(A*K+S.at(1)-hi)-A*V.at(0)
def verify(data,detail=False):
    vals=[certify(k,v,detail) for k,v in conditions(data)]
    assert all(vals)
    print('PASS one staircase for all m>=7, K<(101+89/m)/25')
if __name__=='__main__':
    verify(json.loads(Path(sys.argv[1]).read_text()),True)
