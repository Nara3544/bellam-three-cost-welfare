"""Compare actual finite buyer trees against the moment recursion using rationals."""
from fractions import Fraction as F
import random
from math import comb
from itertools import accumulate

def test(r,a,d=7):
    m=len(a)-1
    P=list(accumulate([1-w for w in a],lambda x,y:x*y))
    p=[u/(1+r) for u in P];D=[1-x for x in p]
    c=[F(0)]+D[1:];cdf=[P[-1]/x for x in P];f=[cdf[0]]+[cdf[j]-cdf[j-1] for j in range(1,m+1)]
    q=list(accumulate([r]+a[1:]))
    assert sum(x*y for x,y in zip(f,c))==1-(1+q[m])*p[m]
    rows=[[] for _ in range(m+2)]
    def add(i,v,w):
        rows[i].append((v,w))
        for j in range(1,i):
            if c[j]>=v:continue
            e=f[j]*(v-c[j]);u=c[j]-e/cdf[j-1]
            assert D[j-1]<=u<D[j]
            if v==1:assert u==D[j-1]
            else:assert u>D[j-1]+(D[j]-D[j-1])*p[m]/p[j]
            add(j,u,w*e/sum(y*max(0,u-cost) for y,cost in zip(f,c)))
    add(m+1,F(1),F(1))
    # Use only the ranks and prices of the explicit nodes to form actual moments.
    current=rows[-1][:]
    def vals(i):
        return [((v-D[i])/p[i],w) for v,w in current]
    def moments(i):
        v=vals(i)
        z=[sum(t**j*w for t,w in v) for j in range(d+1)]
        assert q[i]*z[0]+z[1]==1+q[-1]
        return z
    h=moments(m)
    for i in range(m,0,-1):
        z=vals(i)
        x=[F(0)]*(d+1)
        x[d]=sum(t**(d+1)*a[i]*w/(q[i]-a[i]*t) for t,w in z)
        assert 0<=x[d]<=a[i]*h[d]/q[i-1]
        for j in reversed(range(d)):x[j]=a[i]*(h[j+1]+x[j+1])/q[i]
        current.extend(rows[i])
        g=moments(i-1)
        for j in range(d+1):
            calc=sum(comb(j,l)*a[i]**(j-l)*(1-a[i])**l*h[l] for l in range(j+1))
            calc+=a[i]**j*sum(comb(j,l)*(-1)**l*x[l] for l in range(j+1))
            assert calc==g[j]
        assert sum((D[i]-u)/(D[i]-D[i-1])*w for u,w in rows[i])==x[1]
        h=g
    assert len(current)==2**(m-1)+1
    assert sum(v*w for v,w in current)==(1+q[m])/(1+r)
    return len(current),m*(d+1)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    random.seed(1842)
    total=cols=trees=0
    for m in range(1,10):
        for _ in range(3):
            n,c=test(F(random.randint(1,24),35),[F(0)]+[F(random.randint(1,17),83) for i in range(m)])
            total+=n;cols+=c;trees+=1
    print('PASS direct rational trees',trees,'nodes',total,'moment comparisons',cols,'both means and all rank areas')
