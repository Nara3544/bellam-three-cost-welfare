#!/usr/bin/env python3
"""Integer replay for (1) of PROJECTED.md. Python standard library; no solver."""
from math import factorial
import sys, json

Q = 10**12
# Closed bands; (right endpoint, 100*mu0, 100*epsilon).
BANDS = [(24,60,3),(29,70,3),(30,80,1),(32,80,0),
         (36,90,0),(42,100,0),(48,115,0),(54,130,0)]

def up(a,b):
    assert b>0
    return -(-a//b)

N=16
FAC=factorial(N)
MULT=[FAC//factorial(i) for i in range(N+1)]
def root(L,t,p):
    # Positive certified floor via an order-16 Taylor polynomial in (L-t-p)/p.
    assert 0<p<=L-t
    num=L-t-p
    pol=0
    for i in range(N,-1,-1):
        pol=pol*num+MULT[i]*p**(N-i)
    assert 124*(t+p)*pol >= (124*L+501*Q)*FAC*p**N

def check(L,rec,cap,mu0,eps):
    U,mu,k,rows=rec
    assert all(type(v) is int for v in [U,mu,k])
    n=len(rows)
    assert L<U<=cap*Q and 0<=k<n and 100*mu*L>=mu0*U*Q
    t,X,p=map(list,zip(*rows,strict=True))
    assert all(type(v) is int for v in t+X+p)
    t.append(U); X.append(Q); p.append(0)
    assert t[0]==Q and t[k]<L
    M=Q*X[0]  # exact at Q^2
    Ylo=Yhi=0
    pieces=[]
    for i in range(n):
        h=t[i+1]-t[i]
        assert h>0 and X[i]>=X[i+1] and p[i]>=0
        if p[i]:
            root(L,t[i],p[i])
        num,den=Q*h*X[i],t[i]*t[i+1]
        a,b=num//den,up(num,den)
        Ylo+=a; Yhi+=b
        pieces.append((h,a,b))
    Blo=Bhi=0
    prev=up(-mu*M,Q**2)
    total=Q-U+up(mu*(124*U+501*Q),124*Q)
    env=[]
    for i,(h,a,b) in enumerate(pieces):
        # The first sum in K rounded upward and the cross-cell cost downward.
        total+=up(U*h,t[i+1])-U*Blo*a//Q**2
        Ylo-=a; Yhi-=b
        M+=h*X[i]
        Blo+=h*Q//X[i]; Bhi+=up(h*Q,X[i])
        lo=(U*Blo*Ylo-mu*M)//Q**2
        hi=up(U*Bhi*Yhi-mu*M,Q**2)
        # Reference correction, from the midpoint and trapezoid bounds for log.
        d,e=X[i],X[i+1]
        if lo>=0:
            total+=up(-lo*2*(d-e),d+e)
        else:
            total+=up(-lo*(d-e)*(d+e),2*d*e)
        delta=up(U*h*h,4*t[i]**2)
        env.append((h,max(0,prev+delta),max(0,hi+delta)))
        prev=hi
    assert Ylo==Yhi==0
    total-=mu*M//Q**2

    C2=0  # twice the remaining area at scale Q^2
    for i in reversed(range(n)):
        h,left,right=env[i]
        area2=h*(left+right)
        C2+=area2
        pn=p[i+1]
        if i<k:
            assert pn>0
            total+=up(area2,2*pn)
        elif C2:
            assert pn>0 and t[i+1]<L
            total+=up(h*max(0,C2-2*pn*min(left,right)),2*pn**2)
        if i==k:
            assert p[k]>0
            total+=up(C2,2*p[k])
    margin=(Q+eps*(Q//100)-total)*501+124*U
    assert margin>0,(L,U,margin)
    return U,margin//501,n

def verify(data):
    L=20*Q
    i=0
    count=0
    least=Q**3
    for cap,mu0,eps in BANDS:
        minimum=Q**3
        while L<cap*Q:
            L,margin,n=check(L,data[i],cap,mu0,eps)
            i+=1
            count+=n
            minimum=min(minimum,margin)
        assert L==cap*Q
        print("Band ending at",cap,": minimum scaled margin",minimum)
        least=min(least,minimum)
    assert i==len(data) and L==54*Q
    print("Verified",i,"intervals,",count,"mesh cells.")
    print("Least strict margin (units of 1/"+str(Q)+"):",least)

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Use Python without -O.")
    with open(sys.argv[1],encoding="ascii") as f:
        verify(json.load(f))
