"""Cross-check actual block gains against the sparse-polynomial construction.
This is a deterministic algebraic spot-check, NOT a replacement for the full certificate."""
from fractions import Fraction as Q
from random import Random
from itertools import product
from math import prod
import verify_bypass as v
rng=Random(976235)
def physical(m,point):
    r=len(m); X=[Q(z,17) for z in point]
    A=X[:r];Y=[1-X[r]]
    for t in X[r+1:]:Y.append(t*Y[-1])
    u=[];f=[];c=[];trip=[]
    start=0;rank=1
    for i,h in enumerate(m):
        u.append(1-rank*Y[i])
        for _ in range(h):
            rank*=1-A[i]; f.append(A[i]/rank);c.append(1-rank*Y[i])
        trip.append((start,len(f)));start=len(f)
    q=rank
    M=sum(a*b for a,b in zip(f,c))
    K=Q(462573,100000); score=0; den=1
    for i,(start,stop) in enumerate(trip):
        assert all(t<=u[i] for t in c[:start]) and min(c[start:])>u[i]
        gains=[t*(u[i]-z) for t,z in zip(f[:start],c[:start])]
        deni=sum(gains)+u[i]; den*=deni
        h=K+(sum(gi*(improved if r==5 and i>=3 and t<trip[1][1] else K+1) for t,gi in enumerate(gains))-M)/deni
        if i==2: improved=h
        score+=h*q*sum(f[j]*(1-c[j]) for j in range(start,stop))
    return (1-score)*100000*den
def evaluate(poly,z):
    degrees=[max(xs) for xs in zip(*poly.d)]
    row=[[pow(j,a)*pow(17,d-a) for a in range(d+1)] for j,d in zip(z,degrees)]
    return Q(sum(coeff*prod(table[i] for table,i in zip(row,idx)) for idx,coeff in poly.d.items()),17**sum(degrees))
for mask in range(31):
    b=[0]+[i+1 for i in range(5) if mask&(1<<i)]+[6]
    m=[y-x for x,y in zip(b,b[1:])]
    r=len(m)
    pl=v.build(m, 2 if r==5 else 0)
    for j in range(2):
        z=[rng.randint(1,16) for _ in range(2*r)]
        if not j:z[r+1:]=[17]*(r-1)
        assert evaluate(pl,z)==physical(m,z)
    print("PASS physical",m,flush=True)
