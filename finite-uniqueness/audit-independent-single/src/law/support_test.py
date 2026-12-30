"""Enumerate rational finite paths and stress boundary cases in (H1)."""
from fractions import Fraction as F
from math import comb
from itertools import accumulate,combinations
from collections import Counter
def exercise(m):
    a=[F(0)]+[F(m+i,3*m*m) for i in range(1,m+1)]
    r=F(3,40)
    P=list(accumulate([1-z for z in a],lambda x,y:x*y))
    c=[1-z/(1+r) for z in P]
    b=[w/(1-w) for w in a]
    g=F(1,12*m)
    assert 1-c[-1]>=F(2,5)
    assert all(c[i]-c[i-1]>=g and b[i]>=g for i in range(1,m+1))
    L=[[] for _ in range(m+1)]
    def grow(v,path,product):
        k=len(path)
        L[k].append((v,path))
        assert product*max(k,1)**k<=1
        above=path[-1] if k else m+1
        for i in range(1,above):
            if v<=c[i]:continue
            assert (v-c[i])>=F(above-i,60*m)
            u=c[i]-b[i]*(v-c[i])
            assert c[i-1]<=u<c[i]
            grow(u,path+(i,),product*(v-c[i]))
    grow(F(1),(),F(1))
    assert len(L[0])==1 and len(L[1])==m and not L[-1]
    assert all(len(L[j])==comb(m-1,j) for j in range(2,m))
    reached=set();check=zero=0
    for j in range(m):
        for v,path in L[j]:
            if j>=2:
                assert path[0]>=path[1]+2
                for length in range(1,j,2):
                    w=F(1);prod=F(1)
                    for i in path[-length:]:
                        assert w>=c[i]
                        zero+=int(w==c[i]);prod*=b[i]
                        w=c[i]-b[i]*(w-c[i])
                    assert w in reached and w<=v<=w+prod
                    check+=1
            assert v not in reached
        reached.update(v for v,path in L[j])
        y=sorted(reached)
        assert all(y[i]-y[i-1]>=F(1,60*m)**j for i in range(1,len(y)))
    assert len(reached)==2**(m-1)+1
    return len(reached),check,zero
def binomial():
    tests=sizes=0
    for M in range(2,14):
        for j in range(2,M+1):
            ways=list(combinations(range(1,M+1),j))
            for k in range(1,j):
                c=Counter(z[k]-z[k-1] for z in ways)
                for h in range(1,M+1):
                    assert c[h]==comb(M-h,j-1);tests+=1
    for d in range(1,100):
        for m in [16*d,16*d+1,32*d,51*d,100*d,1000*d]:
            def S(n):
                return (2+sum(comb(m-1,t) for t in range(1,n+1))) if n else 1
            assert comb(m-1,d+1)>=5*(S(d)-1)
            if d>=3:
                assert 2*comb(m,d-2)<=S(d-1) and 2*S(d-3)<=S(d-1)
            sizes+=1
    return tests,sizes
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    t=list(map(sum,zip(*(exercise(m) for m in range(2,14)))))
    print('PASS nodes, odd suffix roundings, skipped zero gains',*t)
    print('PASS gap counts and support thresholds',*binomial())
