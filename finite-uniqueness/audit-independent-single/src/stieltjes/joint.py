"""Exact checks of the two-row inequalities, with arbitrary order of the widths."""
from check import Q,Jet,jetrow,actual,ratio,measure,prod,Random

def point(a,X,y):
    j=jetrow(a,X,y)
    f,g=j
    w=f.x+(1-y)*f.d
    p=g.x+(1-y)*g.d
    assert prod(1-b for b in a)<=w<=1/prod(1+b for b in a) and p>=0
    return w,p,f.e,g.e

def end(a,X):
    D=X-sum(a)
    assert D>0
    y=min(1,1/D)
    f,g,_,_=point(a,X,y)
    return g/f

def test(a,ordered_free):
    B=[];P=[];v=[]
    for i,z in enumerate(a):
        B.append((B[-1] if B else 1)*(1+z))
        P.append((P[-1] if P else 1)*(1-z))
        v.append((v[-1] if v else 0)+z)
    n=len(a)
    checkS17=all(sum((b/(1-b))**2 for b in a[j+1:-2])<=(1+a[j])**-3 for j in range(n-2))
    if ordered_free:assert checkS17
    for X in measure(a):
        val=ratio(a,X)
        assert sum(z*b*max(0,X-w) for z,b,w in zip(a,B,v))<=val
        assert val<=sum(z/b*max(0,X-w) for z,b,w in zip(a,P,v))
    count=derivs=curves=0
    for i in range(1,n):
        b=sum(a[:i])
        for dt in (Q(1,7),Q(1)):
            X=b+a[i]*dt
            F,G=actual(a[:i],X-b,-X)
            assert F>0 and G>0
            T=Q(0)
            for j in range(i):
                f,g=actual(a[j+1:i],X-b,v[j]-X)
                T+=a[j]*(X-v[j])*f
                assert F>=P[j]*f and B[j]*F<=f
            assert G==T
            count+=1
            if not checkS17:continue
            x=jetrow(a[:i],X,Q(1),True)
            R=x[1]/x[0]
            assert R.d>=sum(z*u for z,u in zip(a[:i],B))
            derivs+=1
            previous=Q(0)
            for j in range(1,i+1):
                c=end(a[:j],X)
                assert c>=previous+a[j-1]*B[j-1]*(X-v[j-1])
                previous=c
                if j==i:continue
                l=min((1+a[k])**-3-sum((b/(1-b))**2 for b in a[k+1:j]) for k in range(j))
                assert l>=0
                y=min(1,1/(X-v[j-1]))
                z=[point(a[:j],X,y*q) for q in (Q(0),Q(1,2),Q(1))]
                for kappa in (c,R.x,R.x+1):
                    vec=[kappa*u-h for _,_,u,h in z]
                    assert min(vec)>=l*max(vec)>=0
                    curves+=1
    return count,derivs,curves
def main():
    if not __debug__:raise ValueError("assertions required")
    g=Random(20974);totals=[0,0,0];systems=0
    for n in range(2,8):
        for case in range(9):
            if case<3:a=[Q(g.randrange(1,99),100) for i in range(n)]
            elif case<6:a=[Q(g.randrange(1,16),100) for i in range(n)]
            else:
                a=[Q(g.randrange(1,8),120) for i in range(n-2)]+[Q(9,10),Q(3,4)]
                if n>2:a[0]=Q(case-3,7)
            totals=list(map(sum,zip(totals,test(a,case>=3))))
            systems+=1
    print("PASS arbitrary orders, systems",systems,"exact suffix sums",totals[0],
          "slope bounds",totals[1],"sampled curvature triples",totals[2])
if __name__=='__main__':main()

