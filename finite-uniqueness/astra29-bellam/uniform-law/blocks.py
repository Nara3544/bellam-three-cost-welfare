"""Exact tests of the self bound and the two contributions in (W21)-(W22).
The trial reserve is linear on the active interval. No smooth-limit
estimates or claims of economic optimality are used in this test.
"""
from fractions import Fraction as F
from itertools import product
from bisect import bisect_right
from random import Random
rng=Random(29)
a=F(1,25)
b=F(47,50)
def N(x):return min(1,max(0,(x-a)/(b-a)))
def bids(c,f,P,v):
    # On each open cell all optimal prices have the same acceptance probability.
    n=len(c)
    upper=[F(0)]*n
    def actual(R):
        candidates=[(F(0),0)]
        if R<v:
            i=bisect_right(c,R)
            if i:candidates.append(((v-R)*P[i-1],-i))
            candidates.extend(((v-c[j])*P[j],-j-1) for j in range(i,n) if c[j]<=v)
        return -max(candidates)[1]
    crit=set([F(0),v,a,b]+c)
    for i,p in enumerate(P):
        for j in range(i+1,n):
            if v<=c[j]:break
            r=v-(v-c[j])*P[j]/p
            if c[i]<=r<=c[i+1]:crit.add(r)
    X=sorted(crit)
    count=0
    for t in X:
        top=actual(t)
        if t>=v:assert top==0
        else:
            for j in range(top,bisect_right(c,v)):
                if c[j]<v:upper[j]=max(upper[j],t)
    total=F(0)
    for x,y in zip(X,X[1:]):
        R=(x+y)/2
        top=actual(R);count+=1
        if R<v:
            for j in range(top,len(c)):
                if c[j]<v:upper[j]=max(upper[j],y)
        total+=(N(y)-N(x))*sum(f[j]*max(0,v-c[j]) for j in range(top,len(c)))
    return sum(p*max(x,v) for p,x in zip(f,c))-5*total,upper,count
def one(m,word,v,trim=False):
    # Two base costs, followed by m positive costs in separate intervals.
    base=F(11,20)
    alpha=base*F(93,100)
    f=[base*F(3,4),base/4]
    tickets=[1+(i*5+m)%3 for i in range(m)]
    f+=[(1-base)*t/sum(tickets) for t in tickets]
    P=[sum(f[:j+1]) for j in range(m+2)]
    c=[F(0),F(1,80)]+[1-(alpha+F(x,500))/P[i+2] for i,x in enumerate(word)]
    assert all(u<w for u,w in zip(c,c[1:]))
    gap,h,vis=bids(c,f,P,v)
    bound=sum(x*y for x,y in zip(f,c))
    recovered=F(0);extra=F(0)
    for i,x in enumerate(c):
        gain=f[i]*max(0,v-x)
        t=0 if i<2 else x-gain/P[i-1]
        bound-=(4-5*N(v)+5*N(t))*gain
        if gain:
            assert N(t)>=N(h[i])
            extra+=5*gain*(N(t)-N(h[i]))
    assert gap==bound+extra and gap>=bound
    if v<c[-1]:return (1,vis,0,0,0)
    start=3 if trim and m>=4 else 2
    end=m+1-(1 if trim and m>=4 else 0)
    jumps=0
    count=0
    comp=F(0)
    while start<=end:
        A=max(P[i]*(v-c[i]) for i in range(start,end+1))
        j=next(i for i in range(start,end+1) if P[i]*(v-c[i])==A)
        L=F(0);U=F(0)
        for i in range(start,j+1):
            top=v-A/P[start-1]
            u=A-P[i]*(v-c[i])
            length=A*(1/P[start-1]-1/P[i-1])
            t=c[i]-f[i]*(v-c[i])/P[i-1]
            assert a<top<=t<b
            assert h[i]<=top and t-h[i]>=u/P[i-1]+length
            recovered+=5*f[i]*(v-c[i])*(u/P[i-1]+length)/(b-a)
            L+=f[i]*length
            U+=f[i]*u/P[i]
            count+=1
        assert L>=U
        if j>start:jumps+=1
        comp+=U
        start=j+1
    assert extra>=recovered>=0
    return (1,vis,count,jumps,int(comp>0))
def test():
    counts=[0]*5
    for m in range(2,9):
        words=list(product((-1,0,1),repeat=m)) if m<=5 else [
            tuple(rng.randrange(-1,2) for _ in range(m)) for _ in range(55)]
        for word in words:
            for v in (F(1),F(199,200),F(201,200),F(8,25)):
                data=one(m,word,v,trim=bool(counts[0]%5))
                counts=[x+y for x,y in zip(counts,data)]
    assert counts[3]>500 and counts[4]>500
    print('PASS exact averaged loss, cases=%d open_cells=%d ranks=%d jumps=%d strict=%d'%tuple(counts))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    test()
