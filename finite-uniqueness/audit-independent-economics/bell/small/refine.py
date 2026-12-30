"""Independent integer interval proof of one interior stationary point for each m=1..7.

The only numerical input is the table of coarse seeds at the end of this file.
Use the explicit sum over all eligible ranks, as in BASE (B1).
"""
from fractions import Fraction as F
from pathlib import Path
import csv,sys

P=252
S=1<<P
R=1<<(P-182)
class B:
    __slots__=('l','h')
    def __init__(self,l,h=None):
        self.l=l
        self.h=l if h is None else h
    @property
    def mid(self):return (self.l+self.h)//2
    def mag(self):return max(abs(self.l),abs(self.h))
    def __neg__(self):return B(-self.h,-self.l)
    def __add__(self,t):return B(self.l+t.l,self.h+t.h)
    def __sub__(self,t):return B(self.l-t.h,self.h-t.l)
    def __mul__(self,t):
        a,b,c,d=self.l*t.l,self.l*t.h,self.h*t.l,self.h*t.h
        return B(min(a,b,c,d)//S,-((-max(a,b,c,d))//S))
    def inv(self):
        assert self.h>=self.l>0
        return B((S*S)//self.h,-((-S*S)//self.l))
    def __truediv__(self,t):return self*t.inv()
Z=B(0)
U=B(S)
class Jet:
    __slots__=('v','g','h')
    def __init__(self,v,g,h):self.v,self.g,self.h=v,g,h
    def __add__(a,b):
        return Jet(a.v+b.v,[x+y for x,y in zip(a.g,b.g)],[x+y for x,y in zip(a.h,b.h)])
    def __sub__(a,b):
        return Jet(a.v-b.v,[x-y for x,y in zip(a.g,b.g)],[x-y for x,y in zip(a.h,b.h)])
    def __mul__(a,b):
        g=[x*b.v+a.v*y for x,y in zip(a.g,b.g)]
        h=[a.h[k]*b.v+a.v*b.h[k]+a.g[i]*b.g[j]+a.g[j]*b.g[i] for k,(i,j) in enumerate(ij)]
        return Jet(a.v*b.v,g,h)
    def __truediv__(a,b):
        w=b.v.inv()
        v=a.v*w
        g=[(x-v*y)*w for x,y in zip(a.g,b.g)]
        h=[(a.h[k]-v*b.h[k]-g[i]*b.g[j]-g[j]*b.g[i])*w for k,(i,j) in enumerate(ij)]
        return Jet(v,g,h)
def evaluate(box):
    global ij
    n=len(box);m=n-2
    ij=[(i,j) for i in range(n) for j in range(i+1)]
    def var(v,k):return Jet(v,[U if i==k else Z for i in range(n)],[Z]*len(ij))
    one=var(U,-1)
    z=[var(v,i) for i,v in enumerate(box)]
    r=z[0];a=z[1:-1];K=z[-1]
    q=[r];p=one
    widths=[]
    for i,x in enumerate(a):
        q.append(q[-1]+x)
        p=p*(one-x)
        widths.append(([y*(one-x) for y in widths[-1]] if i else [])+[x])
    minusd=one+q[-1]-(one+r)/p
    def row(i,t):
        f=minusd
        for j in range(i):
            y=widths[i-1][j]*(one-t)
            f=f+(a[j]-y)*(K+row(j,y)/(q[j]+y))
        return f
    T=one+q[-1]-row(m,one)
    D=[[None]*n for i in range(n)]
    for z,(i,j) in zip(T.h,ij):D[i][j]=D[j][i]=z
    D[-1]=T.g
    return T.g[:-1]+[T.v],D

def inverse(A):
    # Proposal only. The final contraction estimate tests the resulting point matrix.
    n=len(A)
    M=[[F(x.mid,S) for x in l]+[F(i==j) for j in range(n)] for i,l in enumerate(A)]
    for k in range(n):
        p=max(range(k,n),key=lambda i:abs(M[i][k]))
        M[k],M[p]=M[p],M[k]
        M[k]=[x/M[k][k] for x in M[k]]
        for i in range(n):
            if i!=k:M[i]=[x-M[i][k]*y for x,y in zip(M[i],M[k])]
    return [[B(round(x*S)) for x in l[n:]] for l in M]

def certify(seed):
    n=len(seed);m=n-2
    c=[B(round(F(x*S,1000000))) for x in seed]
    for it in range(10):
        f,J=evaluate(c)
        Y=inverse(J)
        gap=[sum((v*t for v,t in zip(l,f)),Z) for l in Y]
        if 4*max(x.mag() for x in gap)<R:break
        c=[B(v.mid-e.mid) for v,e in zip(c,gap)]
    else:raise ArithmeticError('no trial center')
    box=[B(x.mid-R,x.mid+R) for x in c]
    assert 0<box[0].l and box[-1].l>0 and all(0<x.l<=x.h<S for x in box[1:-1])
    _,D=evaluate(box)
    norm=max(sum(((U if i==j else Z)-sum((Y[i][k]*D[k][j] for k in range(n)),Z)).mag()
                 for j in range(n)) for i in range(n))
    assert 4*norm<S and 4*max(x.mag() for x in gap)<R
    print('PASS m',m,'updates',it,'inverse defect < 2^',norm.bit_length()-P,
          'residual step < 2^',max(x.mag() for x in gap).bit_length()-P,flush=True)
    return box+[box[-1]/(U+box[-1])]

seeds=[
 [185037,324718,6729032],
 [143966,176934,226116,5650409],
 [121580,118287,152130,174666,5169624],
 [108652,87341,112671,129073,141770,4905012],
 [100468,68650,88103,101393,110949,119018,4739053],
 [94899,56303,71574,82657,90608,96866,102417,4625730],
 [90893,47607,59843,69200,76062,81346,85765,89806,4543615],
]
def fmt(x):
    v=str(x).rjust(51,'0')
    return v[:-50]+'.'+v[-50:]
def run(filepath):
    if not __debug__:raise RuntimeError('requires assertions')
    with Path(filepath).open('w',newline='') as f:
        output=csv.writer(f,lineterminator='\n')
        output.writerow(['k','m','coordinate','lower','upper'])
        for m,seed in enumerate(seeds,1):
            assert len(seed)==m+2
            vals=certify(seed)
            for label,x in zip(['r']+['a'+str(i+1) for i in range(m)]+['K','gamma'],vals):
                l=x.l*10**50//S;h=-((-x.h*10**50)//S)
                assert l>0 and 0<h-l<=2
                output.writerow([m+1,m,label,fmt(l),fmt(h)])
    print('PASS interior solutions by contraction, m=1..7')
if __name__=='__main__':run(sys.argv[1])
