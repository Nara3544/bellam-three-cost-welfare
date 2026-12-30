"""Interval verification of transverse derivatives for k=3..8.
Exact rational regressions for the two-cost response and splitting formula."""
from fractions import Fraction as Q
import csv
from pathlib import Path
from small.refine import B,S,U,Z

class Dual:
    def __init__(self,x,g=Z):
        self.x,self.g=x,g
    def __add__(u,v):return Dual(u.x+v.x,u.g+v.g)
    def __sub__(u,v):return Dual(u.x-v.x,u.g-v.g)
    def __mul__(u,v):return Dual(u.x*v.x,u.g*v.x+u.x*v.g)
    def __truediv__(u,v):
        z=u.x/v.x
        return Dual(z,(u.g-z*v.g)/v.x)
one,zero=Dual(U),Dual(Z)

def check(v,m,l):
    a=[zero]+[v['a'+str(i)] for i in range(1,m+1)]
    r=v['r'];K=v['K'];x=one/(one+r)
    P=[one]
    for b in a[1:]:P.append(P[-1]*(one-b))
    y=[one if i<=l else Dual(U,-U) for i in range(m+1)]
    c=[zero]+[one-x*P[i]*y[i] for i in range(1,m+1)]
    F=[P[-1]/p for p in P]
    f=[P[-1]]+[z*b for z,b in zip(F[1:],a[1:])]
    M=sum((w*p for w,p in zip(f,c)),zero)
    def visit(i,t):
        den=sum((w*(t-p) for w,p in zip(f[:i],c[:i])),zero)
        assert den.x.l>0
        d=zero
        for j in range(1,i):
            gain=f[j]*(t-c[j])
            u=c[j]-gain/F[j-1]
            d=d+gain*visit(j,u)
        return K+(d-M)/den if i<=m else (one-d)/(f[0]*x)
    T=visit(m+1,one)
    assert T.x.l<=0<=T.x.h and T.g.l>0
    return T.g

def short():
    boxes={m:{} for m in range(1,8)}
    with Path('small/coordinates.csv').open() as f:
        for d in csv.DictReader(f):
            l=Q(d['lower'])*S;h=Q(d['upper'])*S
            boxes[int(d['m'])][d['coordinate']]=Dual(B(l//1,-((-h)//1)))
    for m in range(2,8):
        intervals=[check(boxes[m],m,l) for l in range(1,m)]
        print('PASS transverse m',m,'directions',len(intervals),'1e-6 units',
              min(x.l*10**6//S for x in intervals),max(-((-x.h*10**6)//S) for x in intervals))

def two():
    tests=0
    for z in [Q(1,4),Q(1,2),Q(2,3),Q(9,10)]:
        for scale in [Q(1,5),Q(1,2),Q(1)]:
            a=z*z*scale;f=1-a
            beta=(z*z-a)/(1-z*z)
            A=beta+a;B=beta+1
            assert A==B*z*z
            star=z/(1+z)
            K=1/a+B*(1+z)**2/f
            lam=1/(1+K)
            ell=A/(f*K)
            assert 0<ell<star<1
            for i in range(1,45):
                t=Q(i,45)
                v=(1-f*t)/a
                price=(1-a*v)/f
                assert price==t and 0<t<1<v
                D=beta+t*v+(1-t)*(a+f*t)
                loss=f*t*(1-t)
                val=1/a+A/(f*t)+B/(f*(1-t))
                assert D/loss-1==val
                assert val-K==B*(z*(1-t)-t)**2/(f*t*(1-t))
                if t>=ell:
                    N=lam*(K-A/(f*t))
                    assert lam*(v+beta)-f*(1-t)*N==lam*B*(z*(1-t)-t)**2/t
                tests+=1
    print('PASS two-cost benchmark, loss and high-value slack',tests,'rational examples')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    short();two()
