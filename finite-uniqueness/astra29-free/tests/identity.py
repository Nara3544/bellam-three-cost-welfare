"""Exact independent checks of differentiated identities. Python standard library."""
from fractions import Fraction as F
import math, random, functools, sys
class Jet:
    def __init__(self,v,d=0,h=0):
        self.v=F(v);self.d=F(d);self.h=F(h)
    def __add__(self,b):
        b=jet(b)
        return Jet(self.v+b.v,self.d+b.d,self.h+b.h)
    __radd__=__add__
    def __neg__(self):return Jet(-self.v,-self.d,-self.h)
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return (-self)+b
    def __mul__(self,b):
        b=jet(b)
        return Jet(self.v*b.v,self.v*b.d+self.d*b.v,self.v*b.h+2*self.d*b.d+self.h*b.v)
    __rmul__=__mul__
    def inv(self):
        a=1/self.v
        return Jet(a,-a*a*self.d,a*a*(2*a*self.d**2-self.h))
    def __truediv__(self,b):return self*jet(b).inv()
    def __rtruediv__(self,b):return self.inv()*b
    def __pow__(self,b):return math.prod([self]*b)
def jet(x):return x if isinstance(x,Jet) else Jet(x)

def full(a,r,k):
    # Separate weighted tree, with a second-order jet on each argument.
    P=[F(1)];p=[F(0)]
    for b in a:P.append(P[-1]*(1-b));p.append(p[-1]+b)
    C=(1+r)/P[-1];d=C-1-r-p[-1]
    def subtree(i,t,x):
        w=x/(r+p[i]+t)
        v=w*d-k*x
        for j in range(i):
            u=a[j]*(1-t)*P[i]/P[j+1]
            v+=subtree(j,u,(a[j]-u)*w)
        return v
    return C+sum(subtree(i,F(0),x) for i,x in enumerate(a))

def log_bounds(z,x,n=52):
    # atanh series, z >= x. Both sides rigorously rational.
    t=(z-x)/(z+x)
    assert 0<=t<1
    b=t*t
    total=sum(t*b**j/(2*j+1) for j in range(n))
    tail=t*b**n/((2*n+1)*(1-b))
    return 2*total,2*(total+tail)

def exact_ratio(fr,b,z,x):
    y=[fr/(F(2.48)*b+F(.31)*l) for l in log_bounds(z,x)]
    return min(y),max(y)

def check(a,r,k,rho,w):
    m=len(a);p=[0]
    for b in a:p.append(p[-1]+b)
    q=[r+x for x in p];Q=q[-1];S=1+Q;C=(1+r)/math.prod(1-x for x in a);d=C-S
    Y=rho+sum(w);V=rho/(1+r)+sum(t/(1-x) for x,t in zip(a,w))
    D=C*V-Y;M0=k-d/r
    @functools.lru_cache(None)
    def mu(i):
        if i==m: return [(F(1),F(1))]
        x=a[i];out=[]
        for t,y in mu(i+1):
            v=x*(1-t)
            out.extend([(t+v,y),(v,y*x*t/(q[i]+v))])
        return out
    @functools.lru_cache(None)
    def U(i,t):
        if i==0:return -d
        x=a[i-1];v=x*(1-t)
        return U(i-1,t+v)+x*t*(k+U(i-1,v)/(q[i-1]+v))
    @functools.lru_cache(None)
    def raw(i,t):
        if i==0:return Jet(-d,-D)
        x=Jet(a[i-1],w[i-1]);v=x*(1-t)
        return raw(i-1,t+v)+x*t*(k+raw(i-1,v)/(Jet(q[i-1],rho+sum(w[:i-1]))+v))
    @functools.lru_cache(None)
    def Z(i,t):
        u=t.v if isinstance(t,Jet) else t
        eta=rho+sum(w[:i])
        def ev(x):
            y=jet(U(i,Jet(x,1)))
            return raw(i,x).d-eta*((1-x)*y.d+x*(k+U(i,F(0))/q[i]))
        z=ev(u)
        if not isinstance(t,Jet):return z
        f=jet(U(i,Jet(u,1)))
        rd=(raw(i,Jet(u,1)).h-raw(i,Jet(u,-1)).h)/4
        return Jet(z,t.d*(rd-eta*((1-u)*f.h-f.d+k+U(i,F(0))/q[i])))
    def kl(i,t,ad,qd,pert=False):
        # Direct functional formulas, taking the compensated directional derivatives
        # with operators F, not the curvature-averaged formulas.
        g,k0=(Z,0) if pert else (U,k)
        x=q[i];b=a[i];z=x+b;v=b*(1-t);s=1-t
        n=k0+g(i,0)/x
        def pair(u,du):
            y=jet(g(i,Jet(u,1)))
            return Jet(y.v,y.d*du+qd*((1-u)*y.d+u*n)),Jet(y.d,y.h*du+qd*((1-u)*y.h-y.d+n))
        t1=Jet(t,-(ad+qd)*s);s1=1-t1;b1=Jet(b,ad);x1=Jet(x,qd);z1=x1+b1;v1=b1*s1
        nv,up=pair(v,v1.d);yp=pair(v+t,v1.d+t1.d)[1]
        nn=k0+nv/(x1+v1);np=(up-(nn-k0))/(x1+v1)
        mm=k0+pair(b,ad)[0]/z1;oo=k0+pair(F(0),0)[0]/x1
        f=s1*(nn-yp)+t1*(mm-nn)/b1-(1+b1)*s1*t1*np
        l=s1*(nn-oo)/b1+t1*((mm-oo)/b1-np)/b1-s1*t1*(k0+oo-nn)/(x1+v1)
        if ad==qd==0:return f.v,l.v
        k0_,l0_=kl(i,0,0,0)
        return f.d-t*k0_/z,l.d-t*l0_/z
    T=full([Jet(b,t) for b,t in zip(a,w)],Jet(r,rho),k)
    h=[sum(y for t,y in mu(i)) for i in range(m+1)]
    assert T.v==S-U(m,1)==S+d*h[0]-k*sum(b*(S-q[i+1]*h[i+1]) for i,b in enumerate(a))
    d2=C*(V*V-(rho/(1+r))**2+sum((t/(1-b))**2 for t,b in zip(w,a)))
    L0=S-r*h[0]
    E=d2*h[0]+L0*(d*rho*rho/r**2-2*rho*D/r)-(h[0]-L0)*M0*rho**2
    f=jet(U(m,Jet(0,1)));Rm=Q*f.d-f.v
    E-=Y*Y*Rm/Q**2+2*Y*Z(m,0)/Q
    assert T.d==Y*(1-k-f.v/Q)-Z(m,1)
    grad=h[0]*D+L0*M0*rho+Y*(1-k-f.v/Q)
    details=[]
    delta=U(m,F(1))/S-U(m,F(0))/Q
    th=lambda x:F(.31)+F(2.48)*x
    F0=F(1,8);Fprefix=F0
    residuals=[0,T.v,F0-((k-d/r)*(S-r*h[0])-C*h[0]*r/(1+r))*r/th(r)]
    for i,b in enumerate(a):
        eta=rho+sum(w[:i])
        ec=C*h[0]/(1-b)**2;gc=hc=kc=lc=F(0)
        for t,y in mu(i+1):
            K,L=kl(i,t,0,0)
            ka=kl(i,t,1,0)[0];kq,lq=kl(i,t,0,1)
            kZ,lZ=kl(i,t,0,0,True)
            kc+=y*K;lc+=y*L
            ec+=y*(K+b*ka);gc+=y*q[i]*kq;hc+=y*q[i]**2*lq
            grad+=b*y*(K*w[i]+L*b*eta)
            E+=y*((K+b*ka)*w[i]**2+2*b*kq*w[i]*eta+b*b*lq*eta**2+2*b*(kZ*w[i]+b*lZ*eta))
        z=q[i+1];x=q[i]
        br=C*h[0]/(1-b)+kc;bl=br-b*lc
        fr=b*br*z/th(z);fl=b*bl*x/th(x)
        Fprefix+=fr-fl
        residuals.append(fr-Fprefix)
        pi=jet(U(i,Jet(0,1)))
        details.extend([h[i],Q-x*h[i],sum(u*t*t for t,u in mu(i))-1,x*pi.d-pi.v,
             ec,gc,hc,kc,lc,x*z*br,x*z*(br+x*lc),fl/fr,exact_ratio(fr,b,z,x)])
    residuals.append(Fprefix-(k-delta-(C-1)*h[0])*Q/th(Q))
    assert grad==T.d
    assert E==T.h,(float(E),float(T.h))
    G=sum(b*(S-q[i+1]*h[i+1]) for i,b in enumerate(a))
    return [T.v,T.h,(S+d*h[0])/G,delta,*details,*residuals]

def main(n=30):
    rng=random.Random(391)
    for _ in range(n):
        m=rng.randint(1,6)
        a=[F(rng.randint(1,7),80) for _ in range(m)]
        if rng.random()<.7:a.sort()
        r=F(rng.randint(4,11),97);k=F(rng.randint(39,48),10)
        w=[F(rng.randint(-9,9),11) for _ in range(m)]
        check(a,r,k,F(rng.randint(-7,7),8),w)
    print('PASS exact tree / transfer / gradient / compensated second variation:',n)
if __name__=='__main__':main(int(sys.argv[1]) if len(sys.argv)>1 else 30)
