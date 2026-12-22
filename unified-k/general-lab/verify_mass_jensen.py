if not __debug__: raise SystemExit("Assertions required")
from fractions import Fraction as F
from math import isqrt
import heapq
T=F(448146,100000)
def down(x): return F(isqrt(int(x*10**20)),10**10)
def upper(lo,hi,m,convex=False):
    if hi<=1/T: return F(0)
    ep=min(hi,F(1)); x=(T+1)*ep-1
    f=x/(T*x-1); p=(T+1)*x/(T*(T*x-1))
    C=(1-lo/m)**(-m); D=C-1-lo; y=D/C
    h=hi/C*max(F(0),down(T-lo)+F(1,10**10)-down(D))**2
    if convex:
        Y=y/(1-lo/T)
        if Y>=1: return F(0)
        y=Y/(1-Y)
    b=1-y*p
    return F(0) if b<=0 else h*b/(1+y*f)
def margin(m,S,n,inactive,best):
    g=1-T/S
    return n*g-best*(F(n,n-1) if inactive>1 else F(1))
def uniform(m,S,n,inactive,N,convex=False):
    best=F(0)
    for i in range(N):
        lo=F(2*i,N); hi=lo+F(2,N)
        best=max(best,upper(lo,hi,m,convex))
    mar=margin(m,S,n,inactive,best)
    print('uniform',m,n,N,'best',float(best),'margin',float(mar),'PASS',mar>0)
    assert mar>0
def adaptive(m,S,n,inactive,initial,split):
    g=1-T/S; target=(n if inactive==1 else n-1)*g
    heap=[]; serial=0
    for i in range(initial):
        lo=F(2*i,initial); hi=lo+F(2,initial); u=upper(lo,hi,m)
        heapq.heappush(heap,(-u,serial,lo,hi,u)); serial+=1
    iterations=0
    while heap[0][4]>target and iterations<30000:
        _,_,lo,hi,_=heapq.heappop(heap)
        for j in range(split):
            l=lo+(hi-lo)*F(j,split); h=lo+(hi-lo)*F(j+1,split)
            u=upper(l,h,m)
            heapq.heappush(heap,(-u,serial,l,h,u)); serial+=1
        iterations+=1
    leaves=sorted((lo,hi,u) for _,_,lo,hi,u in heap)
    assert leaves[0][0]==0 and leaves[-1][1]==2
    assert all(a[1]==b[0] for a,b in zip(leaves,leaves[1:]))
    best=max(u for _,_,u in leaves); mar=margin(m,S,n,inactive,best)
    print('adaptive',m,n,initial,split,'iterations',iterations,'leaves',len(leaves),'best',float(best),'margin',float(mar),'cover PASS','PASS',mar>0)
    assert mar>0
uniform(7,F(45436,10000),53,1,4000)
r7=F(82224527686805553,10**17); S7=r7/(1-r7)
adaptive(6,S7,24,2,2000,16)
adaptive(6,S7,24,2,1000,8)
uniform(7,F(45436,10000),53,1,4000,True)
uniform(6,F(4625,1000),24,2,4000,True)
