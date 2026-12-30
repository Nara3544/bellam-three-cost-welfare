"""Rational tests of HESSIAN.md (H1) for all Hessian entries.
The reference is the whole prefix sum (B1), evaluated with second-order
jets. The other side uses (1)-(3) of VARIATION.md via the two-branch cell,
two suffix measures, independent incoming row variations, and (H1).
No minimizer equations, interval library, or generated row files.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import prod
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from identity import J,field
if not __debug__:raise RuntimeError('assertions required')
cache=lru_cache(maxsize=None)
zero=F()
one=F(1)

def direct(r,a,K,v):
    m=len(a)
    R=J(r,v[0]);b=[J(t,d) for t,d in zip(a,v[1:])]
    q=[R]
    for x in b:q.append(q[-1]+x)
    d=(1+R)/prod(1-x for x in b)-1-q[-1]
    def prefix(j,t):
        ans=-d
        for i in range(j):
            y=b[i]*(1-t)*prod(1-z for z in b[i+1:j])
            ans+=(b[i]-y)*(K+prefix(i,y)/(q[i]+y))
        return ans
    return (1+q[-1]-prefix(m,one)).z

def weighted(q,a,terminal):
    vals=[[(terminal,one)]]
    for i in reversed(range(len(a))):
        b=[]
        for t,w in vals[-1]:
            x=a[i]*(1-t)
            b.append((x+t,w))
            if t:b.append((x,w*t*a[i]/(q[i]+x)))
        vals.append(b)
    return vals[::-1]

def base(q,a,K,d):
    @cache
    def W(j,t):
        if not j:return -d,zero,zero
        i=j-1;x=a[i]*(1-t)
        f,g,h=W(i,t+x)
        w,u,b=W(i,x)
        y=q[i]+x
        z=w/y;zp=(u-z)/y;zpp=(b-2*zp)/y
        return (f+a[i]*t*(K+z),
                (1-a[i])*g+a[i]*(K+z)-a[i]**2*t*zp,
                (1-a[i])**2*h-2*a[i]**2*zp+a[i]**3*t*zpp)
    return W

def force(W,q,a,i,K,eta,v,t,second=True):
    """One cell with theta_in=zeta_in=0. Return theta_out, its
    t-derivative and zeta_out by differentiating the update itself."""
    b=a[i];Z=q[i+1];speed=eta+v
    def data(j,t):
        f,g,h=W(j,t);d0,g0,_=W(j,zero)
        m0=K+d0/q[j]
        F1=(1-t)*g+t*m0
        Fp=(1-t)*h-g+m0
        F2=(1-t)*Fp+t*g0/q[j]-t*d0/q[j]**2
        return f,g,h,F1,Fp,F2
    def shifted(x,s):
        f,g,h,y,u,z=data(i,x)
        return J(f,s*g+eta*y,s*s*h+2*s*eta*u+eta*eta*z),J(g,s*h+eta*u)
    def step(t):
        x=b*(1-t);s=v*(1-t)
        f,g=shifted(t+x,s);w,u=shifted(x,s)
        den=J(q[i]+x,eta+s)
        m=K+w/den;mp=(u-w/den)/den
        A=J(b,v)
        return f+A*t*m,(1-A)*g+A*(m-A*t*mp)
    w,g=step(t)
    _,_,_,dr,dt,drr=data(i+1,t)
    th,thp=w.y-speed*dr,g.y-speed*dt
    if not second:return th,thp,zero
    th0=step(zero)[0].y-speed*data(i+1,zero)[3]
    zeta=w.z-2*speed*((1-t)*thp+t*th0/Z)-speed*speed*drr
    return th,thp,zeta

def test(r,a,K,all_entries=True):
    m=len(a)
    q=[r]
    for u in a:q.append(q[-1]+u)
    Q=q[-1];C=(1+r)/prod(1-u for u in a);d=C-1-Q
    A=weighted(q,a,one);B=weighted(q,a,zero)
    h=sum(w for t,w in A[0]);N=sum(t*w for t,w in A[0]);b=sum(w for t,w in B[0])/Q
    assert N==1+Q-r*h
    W=base(q,a,K,d);mu=base(q,a,zero,one)
    M=K-d/r;g=r/(1+r)
    dr=-C*g-r*M;de=C-1
    Tr=-C*h*g-N*C/r;Te=C*h+C*b
    Jrr=C*h*(g*g-1/(1+r)**2)+N*(d/r**2+2*C/(1+r))-(h-N)*M
    Jre=-C*h*g-N*(C-1)/r+M+b*dr
    R=Q*W(m,zero)[1]-W(m,zero)[0]
    Jee=C*h-R/Q**2+2*b*de
    calls=[0]
    @cache
    def block(i,t):
        # Local coordinates (1,0), (0,1), (1,1).
        P=force(W,q,a,i,K,zero,one,t)
        U=force(W,q,a,i,K,q[i]/a[i],one,t)
        V=force(W,q,a,i,K,q[i]/a[i],F(2),t)
        assert V[0]==P[0]+U[0] and V[1]==P[1]+U[1]
        val=lambda x:W(i,x)[:2]
        I,Y=field(val,q[i],a[i],K,t)
        assert -P[0]==a[i]*I and -U[0]==a[i]*(I-q[i]*Y)
        calls[0]+=1
        return P,U,(-P[2],(P[2]+U[2]-V[2])/2,-U[2])
    @cache
    def local(i):
        E=G=H=Y1=Y2=B1=B2=zero
        for t,w in A[i+1]:
            e,g,s=block(i,t)[2];E+=w*e;G+=w*g;H+=w*s
            b1=force(mu,q,a,i,zero,zero,one,t,False)[0]
            b2=force(mu,q,a,i,zero,q[i]/a[i],one,t,False)[0]
            B1-=w*b1/a[i];B2-=w*b2/a[i]
        for t,w in B[i+1]:
            P,U,_=block(i,t)
            Y1-=w*P[0]/(Q*a[i]);Y2-=w*U[0]/(Q*a[i])
        return E,G,H,B1,B2,Y1,Y2
    def formula(v):
        rho=v[0];eps=sum(v);D0=dr*rho+de*eps
        l=sum(a[i]*v[i+1]/(1-a[i]) for i in range(m))
        ans=Jrr*rho*rho+2*Jre*rho*eps+Jee*eps*eps+2*(Tr*rho+Te*eps)*l+C*h*l*l
        x=[];y=[]
        for i in range(m):
            y.append(a[i]*sum(v[:i+1])/q[i]);x.append(v[i+1]-y[i])
        @cache
        def past(j,t):
            if j==0:return zero,zero
            i=j-1;b=a[i];z=b*(1-t)
            u,up=past(i,t+z);f,fp=past(i,z)
            m=f/(q[i]+z);s=(fp-m)/(q[i]+z)
            P,U,_=block(i,t)
            return (u+b*t*m+P[0]*x[i]+U[0]*y[i],
                    (1-b)*up+b*(m-t*b*s)+P[1]*x[i]+U[1]*y[i])
        for i in range(m):
            E,G,H,B1,B2,Y1,Y2=local(i)
            ans+=C*h*(v[i+1]/(1-a[i]))**2+E*x[i]**2+2*G*x[i]*y[i]+H*y[i]**2
            c=(D0+C*l)*(B1*x[i]+B2*y[i])+eps*(Y1*x[i]+Y2*y[i])
            if i:
                for t,w in A[i+1]:
                    I,U=field(lambda z:past(i,z),q[i],a[i],zero,t)
                    c+=w*(I*x[i]+(I-q[i]*U)*y[i])
            ans+=2*a[i]*c
        past.cache_clear()
        return ans
    vecs=[]
    if all_entries:
        for j in range(m+1):
            for i in range(j+1):
                vecs.append([F((b==i) or (b==j)) for b in range(m+1)])
    vecs.append([F((3+i*i)*(1 if i%3 else -2),2+i) for i in range(m+1)])
    vecs.append([F(m)]+[-one]*m)
    for v in vecs:
        calc=formula(v);truth=direct(r,a,K,v)
        assert calc==truth,(m,v,float(calc-truth))
    print('PASS H1 exact',m,'directions',len(vecs),'local polarizations',calls[0],flush=True)
    for f in (local,block,mu,W):f.cache_clear()
    return len(vecs)
if __name__=='__main__':
    total=0
    total+=test(F(7,22),[F(2,3)],F(5,3))
    total+=test(F(5,13),[F(1,4),F(3,20),F(2,5)],F(-1,5))
    total+=test(F(3,16),[F(1,16)]*5,F(9,2))
    total+=test(F(7,80),[F(i,80) for i in range(3,10)],F(9,2))
    total+=test(F(1,13),[F(i,128) for i in (3,9,8,5,11,6,8,7,10)],F(13,3),False)
    print('PASS rational Hessian of T_K versus decomposed two-terminal identity, cases=5 directions='+str(total))
