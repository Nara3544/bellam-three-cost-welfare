#!/usr/bin/env python3
"""Exact rational regression for the debit-retaining deletion screen."""
from fractions import Fraction as F
def seller(a,Y):
    q=F(1);P=[q]
    for i in a:q*=1-i;P.append(q)
    c=[F(0)]+[1-p*y for p,y in zip(P[1:],Y)]
    if not all(x<y for x,y in zip(c,c[1:])):return None
    FF=[q/p for p in P];f=[FF[0]]+[b-a for a,b in zip(FF,FF[1:])]
    return c,FF,f

def theta(o,v):
    c,ff,f=o
    p=[u*(v-a) for a,u in zip(c,ff)]
    res=[]
    for i in range(1,len(c)):
        if c[i]>=v:break
        M=max(p[i:])
        L=[j for j in range(i) if p[j]>=M]
        t=min(c[i],v-M/ff[L[-1]]) if L else F(0)
        res.append(t)
    return res

def eval_case(o,K,D,g,inspect=False):
    c,ff,f=o; n=len(c)
    B=sum(a*b for a,b in zip(c,f))
    def E(v):return sum(b*max(F(0),v-a) for a,b in zip(c,f))
    pi=[]
    for j in range(n):
        a=[F(0)]*n
        if j not in D:a[j]=F(1)
        else:a=[sum(f[i]*pi[i][l] for i in range(j))/ff[j-1] for l in range(n)]
        pi.append(a)
    T=theta(o,F(1)); A=[(i,t) for i,t in enumerate(T,1) if K*E(t)>B]
    if not A:return None
    V=max(t for i,t in A); den=K-B/E(V)
    assert den>0
    t=[(v,f[i]*(1-c[i])*(1+B/E(v))) for i,v in A]
    w=max(1+sum(w for v,w in t),(K+1)/den)
    def scan(v,keepdebit):
        z=[f[j]*max(v-c[j],0) for j in range(n)]
        peak=u=F(0)
        for i in range(n-1,0,-1):
            u=u+z[i] if i in D else u*ff[i-1]/ff[i]
            peak=max(peak,u)
        if keepdebit:
            peak-=(1-g)*sum(f[j]*(max(v,c[j])-sum(pi[j][l]*max(v,c[l]) for l in range(j))) for j in D)
        return peak/(B+E(v))
    def gate(keepdebit):
        qh=scan(V,keepdebit)
        q1=scan(1,keepdebit)
        delta=q1-qh-sum(w*(qh-scan(v,keepdebit)) for v,w in t)
        return qh+max(F(0),delta)/w
    info=(gate(False),gate(True),T,A)
    if inspect:
        return (*info,pi,scan,w)
    return info


def monotonic_regression():
    from random import Random
    rng=Random(180)
    count=0; negative=0
    for k in range(3,8):
        for _ in range(20):
            A=[F(rng.randrange(5,45),100) for j in range(k-1)]
            # Equal profits merely convenient for generating ordered costs.
            # Profit perturbations intentionally include bypasses.
            y=F(rng.randrange(75,93),100)
            Y=[y+F(rng.randrange(-4,5),1000) for j in A]
            s=seller(A,Y)
            if not s:continue
            D={j for j in range(1,k) if rng.randrange(3)==0} or {k-1}
            g=F(1) if len(D)==k-1 else F(4,5)
            t=eval_case(s,F(9,2),D,g,inspect=True)
            if t is None:
                continue
            o,n,T,active,pi,score,w=t
            assert n<=o
            V=sorted({F(j,20) for j in range(21)}|set(s[0])|{v for v in T})
            for b,c in zip(V,V[1:]):
                assert score(b,True)<=score(c,True)
                count+=1
                if score(b,True)<0:negative+=1
    assert count>1000 and negative>100
    print("PASS exact monotone/negative score controls",count,negative)


def exact_examples():
    g=F(67,77);K=F(113,20)
    s=seller((F(1,5),F(19,200)),(F(23,25),F(24,25)))
    old,new,t,_=eval_case(s,K,{2},g)
    gap=g-K/(1+K)
    assert t==[F(1,25)]*2
    assert old==F(162879,5468750) and new==F(1195044623,76217968750)
    assert new<gap<old
    print("PASS strict domination in a three-cost bypass seller")

    K=F(204903,45097);g=F(231,281)
    a=tuple(F(j,1000) for j in (78,78,89,29,69,85,51))
    Y=tuple(F(j,1000) for j in (936,936,931,927,929,936,937))
    s=seller(a,Y)
    gap=g-K/(1+K)
    scan=[eval_case(s,K,{j},g) for j in range(1,8)]
    assert all(t[0]>gap for t in scan)
    old,new,t,_=scan[3]
    assert t==[F(63,1000)]*7
    assert old==F(181099084515720266696431054435609,43750000000000000000000000000000000)
    assert new==F(3421795905096371465163728901431053777,35811693750000000000000000000000000000000)
    assert new<gap
    assert scan[-1][1]<F(0)
    print("PASS strict domination in an eight-cost bypass seller, deletion rank 4")
    

def bid(f, c, v, r):
    if r >= v:
        return -1
    return min((p for p in {r, *c} if p >= r),
               key=lambda p: (-(v-p)*sum(w for w,x in zip(f,c) if x<=p), p))


def missed(c, v, p):
    return [max(v-x, 0) if p<x else 0 for x in c]


from itertools import product
def direct_regression():
    exact=0
    for k in (3,4,5):
      s=seller((F(1,8),)*(k-1),tuple(F(4,5)+F(i,1000) for i in range(k-1)))
      c,Fc,fa=s
      for bits in product((0,1),repeat=k-1):
        D={j+1 for j,b in enumerate(bits) if b}
        if not D: continue
        g=F(4,5)
        if len(D)==k-1:g=F(1)
        data=eval_case(s,F(15),D,g,inspect=True)
        assert data is not None
        old,new,cutoffs,active,pi,score,Tlo=data
        merged=list(fa)
        for j in sorted(D,reverse=True):
            before=sum(merged[:j]); moved=merged[j]
            for i in range(j):merged[i]+=moved*merged[i]/before
            merged[j]=F(0)
        assert sum(merged)==1
        assert merged==[sum(fa[i]*pi[i][j] for i in range(k)) for j in range(k)]
        for v in (F(0),F(1,13),F(3,5),F(1),*c):
          W=sum(f*max(v,a) for f,a in zip(fa,c))
          mW=sum(f*max(v,a) for f,a in zip(merged,c))
          debit=sum(fa[j]*(max(v,c[j])-sum(pi[j][h]*max(v,c[h]) for h in range(j))) for j in D)
          assert W-mW == debit
          # Direct cutoff sums; no backward scan in this expression.
          acc=[sum(fa[j]*max(0,v-c[j])*sum(pi[j][:i+1])
                   for j in D if j>i)
               for i in range(k)]
          C = max(acc)
          assert C-(1-g)*debit == W*score(v,True)
          for rr in (F(0),F(1,7),F(1,2),F(1),v,*c):
            oldp=bid(fa,c,v,rr)
            newp=bid(merged,c,v,rr) if v>0 and rr<v else -1
            assert newp <= oldp
            raw=sum(x*y for x,y in zip(fa,missed(c,v,oldp)))
            newraw=sum(x*y for x,y in zip(merged,missed(c,v,newp)))
            assert raw-newraw <= C
            exact+=1
    assert exact == 2022, exact
    print("PASS",exact,"direct arbitrary-subset bid/debit controls")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    monotonic_regression()
    exact_examples()
    direct_regression()
