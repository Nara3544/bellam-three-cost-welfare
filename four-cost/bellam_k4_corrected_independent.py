#!/usr/bin/env python3
"""Independent k=4 verifier: rational slacks via fractions over integer
polynomials; no Möbius coordinates. All Bernstein coefficients are scaled
by a common positive integer; a midpoint split uses de Casteljau sums only.
Python 3.10+ and NumPy with object arrays; no floating point.
"""
from fractions import Fraction as Q
from math import factorial, comb
from itertools import product
from collections import Counter
import numpy as np

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")

class P(dict):
    def __init__(self,x):
        super().__init__({(0,)*6:x} if type(x) is int else x)
    def __neg__(self):
        return P({k:-v for k,v in self.items()})
    def __add__(self,other):
        out=P(self)
        for key,v in P(other).items():
            out[key]=out.get(key,0)+v
        return out
    __radd__=__add__
    def __sub__(self,y):return self+(-y)
    def __rsub__(self,y):return -self+y
    def __mul__(self,y):
        out=P({})
        for k,u in self.items():
            if not u:continue
            for j,v in P(y).items():
                if not v:continue
                l=tuple(r+s for r,s in zip(k,j))
                out[l]=out.get(l,0)+u*v
        return out
    __rmul__=__mul__
    def cleaned(self):return P({k:v for k,v in self.items() if v})

axes=range(6)
vars6=[P({tuple(int(i==j) for i in axes):1}) for j in axes]
def bernstein(poly,deg):
    # Monomial to scaled ordinary Bernstein coefficients directly.
    out=np.zeros([h+1 for h in deg],dtype=object)
    for key,v in poly.items():
        assert type(v) is int
        out[key]=v
    for k,n in enumerate(deg):
        table=np.array([[comb(i,j)*factorial(j)*factorial(n-j)
                          for j in range(n+1)] for i in range(n+1)],dtype=object)
        # All operands are Python ints. The contraction affects just axis k.
        out=np.moveaxis(np.tensordot(table,out,axes=(1,k)),0,k)
    return out
def bisect(A,k):
    # Repeated adjacent sums recover scaled left/right diagonal fibers.
    # At each node every coefficient receives the same 2**n extra multiplier.
    T=np.moveaxis(A,k,0)
    L,R=np.empty_like(T),np.empty_like(T)
    n=T.shape[0]-1
    for j in range(n+1):
        L[j]=T[0]*(1<<(n-j))
        R[n-j]=T[-1]*(1<<(n-j))
        T=T[:-1]+T[1:]
    return np.moveaxis(L,0,k),np.moveaxis(R,0,k)
def certify(name,major,minor=None,kind="direct",order=tuple(axes)):
    major=P(major).cleaned()
    minor=P(0 if minor is None else minor).cleaned()
    deg=tuple(max(e[j] for e in set(major)|set(minor)) for j in axes)
    A=bernstein(major,deg)
    B=bernstein(minor,deg) if minor else None
    leaves=Counter()
    # Retain exact upper endpoint in final 2 coordinates as booleans.
    todo=[(A,B,0,(True,True))]
    while todo:
        H,L,h,touch=todo.pop()
        if np.min(H)>=0:
            leaves[h,"direct"]+=1
            continue
        if kind=="either" and np.min(L)>=0:
            leaves[h,"alternative"]+=1
            continue
        if kind=="corner" and all(touch):
            if all(np.max(np.diff(Z,axis=j))<=0 for j in [4,5] for Z in (H,L)):
                leaves[h,"alternative"]+=1
                continue
        assert h<36
        k=order[h%len(order)]
        left,right=bisect(H,k)
        if L is not None and (kind=="either" or all(touch)):
            ll,rr=bisect(L,k)
        else:
            ll=rr=None
        todo.append((right,rr,h+1,touch))
        todo.append((left,ll,h+1,(touch[0] and k!=4,touch[1] and k!=5)))
    assert sum(Q(n,1<<h) for (h,_),n in leaves.items())==1
    print(name,sum(leaves.values()),max(h for h,_ in leaves),sum(
        n for (h,b),n in leaves.items() if b=="alternative"),flush=True)

# Return common-denominator numerator of the slack for each active branch.
# k denotes 100*K (0 or 517). Polynomial components are constructed as
# a list of (numerator, denominator factors), directly from the formulas.
def active(k,ordered,late):
    a,b,g,h,r,s=vars6
    p=(1-a)*(1-b)*(1-g)
    x,y=(h,h*r) if ordered else (h*(1-b+b*r),h)
    z=y*s if late else y
    c=1-(1-a)*x
    M=1-p*(1+a*x+b*y+g*z)
    U=1-h
    terms=[(100,[])]
    divisors={"X":U}
    low=k*p*U-100*M                    # 100 p X n(X)
    terms.append((-a*x*low,["X"]))
    if ordered:
        D=c+x-y
        divisors["D"]=D
        middle=k*p*D+k*p*a*(x-y)-100*M # 100 p D V
        terms.append((-b*y*middle,["D"]))
    else:
        terms.append((-b*y*low,["X"]))
    # t=(u-c)/(1-a). For ordered/early use only its value at d.
    t=x-(1-b)*z if ordered or late else b*y*r*s
    T=c-a*t
    E=c+t+b*(y-z)
    divisors["T"]=T
    divisors["E"]=E
    if ordered and not late:
        pTvalue=k*p*T
    else:
        pTvalue=k*p*T-100*M
    # 100 p E T Z
    upper=k*p*E*T+a*t*pTvalue+((k+100)*p*b*(y-z)-100*M)*T
    terms.append((-g*z*upper,["E","T"]))
    total=0
    for num,skip in terms:
        for j,val in divisors.items():
            if j not in skip:num=num*val
        total+=num
    return total,T-a*E

def inactive():
    a,b,g,s,r,t=vars6
    c=s*t
    A=(1-a)*c
    P2=(1-b)*(1-g)
    V=1-s
    d=1-(1-b)*V
    J=1-(1-b)*r*V
    e=1-P2*r*V
    M=a*P2*c+b*(1-g)*d+g*e
    def bounds(v,extra):
        # E(v)/P2 via f1 v + f2(v-c) + f3(v-d) when v>=d.
        B=v-a*c+extra
        z=517*P2*B-100*M+617*P2*extra
        return [(0,1),(z,B),(z*A+a*(v-c)*(517*P2*A-100*M),B*A)]
    yy=bounds(s,0)
    zz=bounds(J,b*(1-r)*V)
    for i,(yn,yd) in enumerate(yy):
        for j,(zn,zd) in enumerate(zz):
            certify("inactive-%d%d"%(i,j),
                100*yd*zd-b*V*yn*zd-g*r*V*zn*yd)
    g,v=vars6[:2]
    F=1-g
    X=1-v
    e=1-F*v
    certify("onlytop",100*X-g*v*(617*F*X-100*g*e),order=(0,1))
def witness():
    # Independent finite reserve enumeration, not the closed-form polynomial.
    w,c,d,H=map(Q,(".241",".475",".741","2.223"))
    costs=[Q(0),c,d,Q(1)]
    F=[(H-1)/(H-z) for z in [w,c,d,1]]
    masses=[F[0]]+[y-x for x,y in zip(F,F[1:])]
    t=d-(d-c)*F[1]/F[0]
    values=[w,t,c,d,H]
    assert 0<w<t<c<d<1<H
    E=[sum(p*max(0,v-C) for p,C in zip(masses,costs)) for v in values]
    b=[Q(0)]*4+[Q(1)]
    b[3]=masses[3]*(H-1)/E[3]
    b[2]=masses[2]*(H-d)/E[2]
    b[1]=b[3]*masses[1]*(d-c)/E[1]
    b[0]=masses[1]*(H-c)/E[0]
    assert min(b)>0
    cuts=set(values+costs)
    for v in values:
        for i in range(3):
            for j in range(i+1,4):
                r=v-(v-costs[j])*F[j]/F[i]
                if costs[i]<=r<=costs[i+1]:cuts.add(r)
    edges=sorted(cuts)
    tests=edges+[(u+v)/2 for u,v in zip(edges,edges[1:])]+[H+1]
    def actual(R,v):
        options=[(0,-sum(z*p for z,p in zip(costs,masses)))]
        for z in [R]+[k for k in costs if k>=R]:
            profit=(v-z)*sum(p for k,p in zip(costs,masses) if z>=k)
            welfare=sum((v if z>=k else k)*p for k,p in zip(costs,masses))
            options.append((profit,-welfare))
        return -max(options)[1]
    best=max(sum(bj*actual(R,v) for bj,v in zip(b,values)) for R in tests)
    opt=sum(bj*p*max(v,k) for bj,v in zip(b,values) for p,k in zip(masses,costs))
    assert best/opt==Q(57849175476121524397301323,69039381272262385703517073)<Q(517,617)
    print("rational-witness",best/opt, "tests",len(tests))
if __name__=="__main__":
    witness()
    for label,ordered in [("ordered",True),("omitted",False)]:
        certify(label+"-late",active(517,ordered,True)[0],
                active(0,ordered,True)[0],"corner")
        early,cond=active(517,ordered,False)
        if ordered:certify(label+"-early",early,cond,"either",tuple(range(5)))
        else:certify(label+"-early",early)
    inactive()
