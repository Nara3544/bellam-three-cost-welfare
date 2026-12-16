"""Independent exact price-grid check for the 33-value rational candidate."""
from fractions import Fraction as F
from decimal import Decimal, getcontext
from collections import deque
from itertools import accumulate
getcontext().prec=70

n=7
step=[0,5630307,7157420,8265670,9060784,9686575,10241737]
cdf=[F(1) for _ in step]
for i in reversed(range(1,n)): cdf[i-1]=cdf[i]*F(10**8-step[i],10**8)
p=[cdf[i]-(cdf[i-1] if i else 0) for i in range(n)]
profit=cdf[0]*F(91332648,10**8)
c=[F(0)]+[1-profit/cdf[i] for i in range(1,n)]
assert all(0<=x<y for x,y in zip(c,c[1:]+[1]))
assert sum(p)==1 and min(p)>0
M=sum(x*y for x,y in zip(c,p))
def fb(v): return sum(y*max(v,x) for x,y in zip(c,p))
def offer(v,b):
    accepted=[j for j,h in enumerate(c) if h<=b]
    prob=sum(p[j] for j in accepted)
    return ((v-b)*prob,-prob,M+sum(p[j]*(v-c[j]) for j in accepted))
queue=deque([(F(1),F(1))])
buyers={}
while queue:
    v,w=queue.popleft()
    assert w>0 and v>0 and v not in buyers
    buyers[v]=w
    for j in range(1,n):
        if c[j] >= v: break
        x=v-(v-c[j])*cdf[j]/cdf[j-1]
        assert c[j-1]<=x<c[j]
        assert all((v-c[k])*cdf[k]<=(v-c[j])*cdf[j] for k in range(j,n))
        queue.append((x,w*p[j]*(v-c[j])/(fb(x)-M)))
assert len(buyers)==33
breaks=set(c)
for v in buyers:
    for j in range(n):
        suffix=max([F(0)]+[(v-c[k])*cdf[k] for k in range(j+1,n)])
        cross=v-suffix/cdf[j]
        if c[j]<=cross and (j==n-1 or cross<=c[j+1]): breaks.add(cross)
B=sorted(breaks)
grid=B+[x*F(2,3)+y*F(1,3) for x,y in zip(B,B[1:])]+[F(2)]
def w(v,r):
    acts=[offer(v,b) for b in c if b>r]+[offer(v,r),(F(0),F(0),M)]
    return max(acts)[2]
D=sum(a*fb(v) for v,a in buyers.items())
ratios=[sum(a*w(v,r) for v,a in buyers.items())/D for r in grid]
best=max(ratios)
assert F(82224527686,10**11)<best<F(82224527687,10**11)<F(462573,562573)
print("PASS",len(buyers),len(B),len(grid),sum(v==best for v in ratios))
print(Decimal(best.numerator)/Decimal(best.denominator))
