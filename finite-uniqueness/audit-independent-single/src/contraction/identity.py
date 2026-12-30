"""Rational regression tests for (P6), (P11), and the moment implementation.
The support is generated explicitly, without a polynomial projection.
"""
from fractions import Fraction as F
from math import comb,prod
from odds import box,S,moments,factor

def poly(f,t):
    v=F()
    for x in f[::-1]:v=v*t+x
    return v

def step(f,q,a,K,D):
    # Compose the two affine maps first, then expand 1/(Z-at).
    x=[F()]*(D+1);b=x.copy()
    for n,c in enumerate(f):
        for j in range(n+1):
            x[j]+=c*comb(n,j)*a**(n-j)*(1-a)**j
            b[j]+=c*comb(n,j)*a**n*(-1)**j
    delta=a/(q+a)
    x[1]+=a*K
    for j in range(1,D+1):
        x[j]+=sum(b[j-l]*delta**l for l in range(1,j+1))
    return x

def support(r,a):
    q=[r+sum(a[:i]) for i in range(len(a)+1)]
    nu=[None]*(len(a)+1)
    nu[-1]=[]
    for i in range(len(a)-1,-1,-1):
        u=a[i]
        nu[i]=[(F(0),u/q[i])]
        for t,w in nu[i+1]:
            nu[i].append((u+(1-u)*t,w))
            if t:nu[i].append((u*(1-t),w*u*t/(q[i+1]-u*t)))
        assert sum((t+q[i])*w for t,w in nu[i])==q[-1]-q[i]
    H=sum(w for t,w in nu[0])
    G=sum(u*(1+sum(t*w for t,w in nu[i+1])) for i,u in enumerate(a))
    return q,nu,G,H

def check(r,a):
    m=len(a)
    q,nu,G,H=support(r,a)
    d=(1+r)/prod(1-u for u in a)-1-q[-1]
    K=(1+q[-1]+d*(1+H))/G
    s=1-prod(1-u for u in a[1:-1])
    rho=s*a[0]/q[1]
    R=box(r,r);A=[box(u,u) for u in a]
    out=factor(R,A)
    assert out.l<=rho*S<=out.h
    assert d>0 and d<K*r
    if m>=3:
        assert max(t for t,w in nu[1])==s
        assert sum(w for t,w in nu[1] if t==s)==a[-1]/q[-2]
    prev=K
    count=0
    for D in range(1,11):
        def row(d0,k):
            nonlocal count
            f=[-d0];w=-d0;err=F()
            for i,u in enumerate(a):
                z=q[i+1];delta=u/z
                w+=u*(k+f[0]/q[i])
                ff=step(f,q[i],u,k,D)
                L=q[i]*(f[1] if len(f)>1 else 0)-f[0]
                loss=sum(-f[n]*u**(n-1)*(n*z-u) for n in range(2,len(f)))
                assert z*ff[1]-ff[0]==(1-u)*(L-loss)+u*z*k
                for j in range(2,len(ff)):
                    assert ff[j]<=0
                    y=L*delta**j
                    for n in range(2,len(f)):
                        b=(-q[i])**n*delta**j if j>n else (
                            comb(n,j)*u**(n-j)*(1-u)**j+
                            u**n*sum((-1)**l*comb(n,l)*delta**(j-l) for l in range(j)))
                        y-=f[n]*b
                    assert y==-ff[j]
                    count+=1
                c=-poly(f,-q[i]);assert c>=0
                for t,b in nu[i+1]:
                    h=t*delta
                    val=poly(f,u+(1-u)*t)+k*u*t+h/(1-h)*poly(f,u*(1-t))
                    diff=poly(ff,t)-val
                    assert diff==c*h**(D+1)/(1-h)
                    err+=b*diff
                f=ff
            assert w-(k*G-d0*(1+H))==err>=0
            return w
        h=-row(d,F(0))
        g=row(F(0),F(1))
        est=(1+q[-1]+h)/g
        direct=moments(R,A,D)
        assert direct.l<=est*S<=direct.h
        assert 0<=K-est<=prev
        if D>=2:assert K-est<=rho*prev
        if m<=2:assert est==K
        else:assert est<K
        prev=K-est
    return count

if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    total=0
    for m in (1,2,3,4,6,8):
        a=[F(2*m+i,6*m*m+2*m) for i in range(1,m+1)]
        total+=check(F(1,9),a)
    print('PASS exact coefficients',total,'m=1,2,3,4,6,8 and D=1..10')
    print('PASS local and global projection errors, upper atom and posterior odds bounds')
    print('PASS exact forward rational odds inside all 60 backward moment boxes')
