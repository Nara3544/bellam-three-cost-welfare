"""Exact tests of residual identities, including zero-width insertion."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from math import prod
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
from identity import J,rows
from cap import exp,root

def scalar():
    assert 6*F('1.321')*exp(F(1,4096))[1]/4096<F('.002')
    assert 6*F('1.321')*exp(F(1,10000))[1]/10000<F('.001')
    assert 63**2*exp(F(2,9))[1]<6000
    assert exp(F('1.1'))[1]*exp(F('.002'))[1]*F('1.321')<F('4.1')
    assert 10**5*720*4096**6<10**30
    assert 2*(root(F(41,128)+F('.35'))-root(F(41,128),True))>F(1,2)
    assert 14*63*exp(F(1,6)+F('.032'))[1]*4/root(F('.018'))<40000
    assert 40000*720*10000**6*300<10**34
    b=F('1.215')
    assert exp(F(1))[1]<F('2.72')
    assert (F(6,5))**7*(F('2.72')*b/12)**2<F(1,2)
    for j,k in [(21,2),(22,5),(23,8),(24,11),(26,18),(30,30)]:
        tail=2*10**34*j**7*(F('2.72')*b/(2*j))**(2*j)
        assert tail<F(1,10**k)
        if j==24:assert tail<F(2,10**12)
    print('PASS constants and uniform depth-24 Hessian remainder < 2e-12')

def eq(x,y):return (x.x,x.y,x.z)==(y.x,y.y,y.z)

def direct(r,a,k,v0,v):
    rr=J(r,(1+r)*v0,(1+r)*v0*v0)
    aa=[J(u,(1-u)*w,-(1-u)*w*w) for u,w in zip(a,v)]
    q=[rr]
    for h in aa:q.append(q[-1]+h)
    C=(1+rr)/prod(1-h for h in aa)
    d=C-1-q[-1]
    m=len(a)
    y=[J(0) for _ in range(m+1)]
    def recurse(i,t,j,b):
        if i==0:return
        u=aa[i-1]
        recurse(i-1,u+(1-u)*t,j,b)
        g=t*u;den=q[i]-g
        w=b*g/den
        y[j+1]+=w*(k*den-d)
        recurse(i-1,u*(1-t),j+1,w)
    recurse(m,J(1),0,J(1))
    return C,y

def transfer(r,a):
    # Coefficients of the second component of the two-by-two product.
    m=len(a)
    f=[F(1)]+[F(0)]*m;g=[F(0)]*(m+1)
    q=[r]
    for u in a:
        q.append(q[-1]+u)
        f=[x+u*y for x,y in zip(f,g)]
        g=[F(0)]+[v+u*w/q[-1] for v,w in zip(g[1:],f[:-1])]
    return q,g

def paths(r,a,k):
    m=len(a)
    q,g=transfer(r,a)
    d=(1+r)/prod(1-u for u in a)-1-q[-1]
    C,y=direct(r,a,k,F(1),[F(0)]*m)
    cp,aa=[F(0)]*(m+1),[F(0)]*(m+1)
    for j in range(1,m+1):
        for inc in combinations(range(m),j):
            ixs=list(reversed(inc))
            aa[j]+=prod(a[i]/q[i+1] for i in inc)*prod(q[h+1]-q[l+1] for h,l in zip(ixs,ixs[1:]))
            U=V=F(0);t=w=F(1)
            p=m
            for i in ixs:
                t=1-(1-t)*prod(1-u for u in a[i+1:p])
                b=q[i+1]-a[i]*t
                U+=1/b;V+=1/b**2
                w*=a[i]*t/b
                p=i;t=a[i]*(1-t)
            R=1+r;N=k*b-d;N1=k+1-1/prod(1-u for u in a)
            cp[j]+=w*(R**2*(N*(U**2+V)-2*N1*U)+R*(N1-N*U))
        assert g[j]==aa[j] and y[j].z==cp[j]
    return 2**m-1

def exercise(r,a,k):
    m=len(a)
    v0=F(1,3)
    v=[F((-1)**i*(i+2),7) for i in range(m)]
    C,y=direct(r,a,k,v0,v)
    rr=J(r,(1+r)*v0,(1+r)*v0*v0)
    aa=[J(u,(1-u)*w,-(1-u)*w*w) for u,w in zip(a,v)]
    q,C1,d,W,_=rows(rr,aa,k)
    assert eq(C,C1) and eq(C-sum(y),1+q[-1]-W(m,J(1))[0])
    A=sum(aa)
    H1=sum(u/q[i] for i,u in enumerate(aa))
    H2=J(0)
    for i,u in enumerate(aa):
        for j in range(i):
            b=aa[j]*prod(1-l for l in aa[j+1:i])
            H2+=u/q[i]*(aa[j]-b)/(q[j]+b)
    G=2*A-sum(u*(1+rr-prod(1-l for l in aa[:i]))/q[i] for i,u in enumerate(aa))
    assert eq(C-y[1]-y[2],C+d*(H1+H2)-k*G)
    for i in range(m+1):
        C0,f=direct(r,a[:i]+[F(0)]+a[i:],k,v0,v[:i]+[F(0)]+v[i:])
        assert eq(C0,C) and all(eq(h,e) for h,e in zip(y+[J(0)],f))
    return m+1

def nodes(r,a,k):
    m=len(a)
    def val(v0,v):
        C,y=direct(r,a,k,v0,v)
        return sum(x.z for x in y[3:])
    # Basis indices 0..m are knots. Index m+1 is log(1+r).
    def basis(i,j=-1):
        e=[int(t==i or t==j) for t in range(m+2)]
        return val(e[-1],[e[k+1]-e[k] for k in range(m)])
    diag=[basis(i) for i in range(m+2)]
    v=[F((-2)**i,13) for i in range(m)]
    V=[F(0)]
    for w in v:V.append(V[-1]+w)
    v0=F(4,7)
    s=v0*v0*diag[-1]
    for i in range(m+1):
        total=diag[i]
        for j in range(m+2):
            if i==j:continue
            h=(basis(i,j)-diag[i]-diag[j])/2
            total+=h
            if j==m+1:s+=2*v0*V[i]*h;total-=h
            elif i<j:s-=(V[j]-V[i])**2*h
        assert total==0
    assert s==val(v0,v)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    scalar()
    p=t=cases=0
    for m in (2,3,5,6,8):
        for a in ([F(1,2*m)]*m,[F(i,1+m*m) for i in range(m)]):
            r=F(1,5);k=F(109 if m%2 else 101,25)
            p+=paths(r,a,k)
            t+=exercise(r,a,k)
            if m<=6:nodes(r,a,k);cases+=1
    print('PASS depth coefficients, transfer product, log-endpoint Hessians',p,'paths')
    print('PASS prefix expression, two generations, insertion in',t,'slots and node Hessians',cases,'meshes')
