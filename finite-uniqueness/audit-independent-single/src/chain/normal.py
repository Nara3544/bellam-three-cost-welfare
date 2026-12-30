"""Exact local formula for the generation-two Hessian. All arguments are rational.
The leading zero-length continuous segment may have arbitrary velocity.
"""
from fractions import Fraction as R


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def geom(q,a,t):
    """Two first derivatives and three second derivatives due to one new g."""
    Z=q+a
    k=a/Z
    y=1-t
    u=1/(1-k*t)
    w=t*(2*t-1-k*t*t)
    f=y*t*(2-k*t)
    X=(w-Z*y)*u**2/Z**2
    Y=-f*u**2/Z
    xt=(4*t-1-3*k*t*t+Z)*u**2/Z**2+2*k*u*X
    yt=-(2*(1-2*t)-k*t*(2-3*t))*u**2/Z+2*k*u*Y
    xk=-t**3*u**2/Z**2+2*t*u*X
    yk=y*t*t*u**2/Z+2*t*u*Y
    # a d_a at fixed q is k Z d_Z + k(1-k) d_k.
    E=X+k*(-2*X-y*u**2/Z+(1-k)*xk)-a*y*xt
    G=2*Y-X+k*(-Y+(1-k)*yk)-a*y*yt
    H=y-Z*y*yt
    return X,Y,E,G,H


def mat(h,e,f,x):
    return x[0]*(h*x[0]+e*x[1])+x[1]*(e*x[0]+f*x[1])


class Row:
    # v+e*t+sum c*t^2/(1-k*t)
    def __init__(self,v,e,poles=()):
        self.v,self.e,self.poles=v,e,list(poles)

    def energy(self,q,a,d):
        Z=q+a
        u=self.v-q*self.e
        E=(u+a*d)/Z**2-a*self.e/Z
        G=-u/(q*Z)-a*self.e/Z
        H=-self.e
        for c,k in self.poles:
            w=1/(1-k*a)
            f=w*(1+w)
            E+=c*a/Z*(a*w/Z-(1+a)*f)
            G+=c*(a*w/Z-(1+a*a/Z)*f)
            H+=c*(w-(1-q+a)*f-q*k*w*(w+2))
        return E,G,H

    def deriv(self,t):
        y=1-t
        p=self.e
        h=0
        for c,k in self.poles:
            u=1/(1-k*t)
            p+=c*t*u*(1+u)
            h+=2*c*u**3
        return y*p,y*(y*h-p)

    def first(self,q,a):
        Z=q+a
        x=(self.v-q*self.e)/(q*Z)
        y=0
        for c,k in self.poles:
            f=c/(1-k*a)
            x-=a*f/Z
            y-=f
        return x,y


def basis(q,a,P,i):
    v=R(1)
    e=R(0)
    poles=[]
    for j in range(i):
        z=a[j]*P[i]/P[j+1]
        f=q[j+1]/(q[j]+z)
        k=z/(q[j]+z)
        v+=f-1
        e+=k*f
        poles.append((k*k*f,k))
    return Row(v,e,poles)


def residual(q,a,t):
    """Values and ordinary t derivatives for the two g inputs."""
    Z=q+a
    k=a/Z
    y=1-t
    w=1/(1-k*t)
    x,z=geom(q,a,t)[:2]
    dx=(4*t-1-3*k*t*t+Z)*w**2/Z**2+2*k*w*x
    dz=-(2*(1-2*t)-k*t*(2-3*t))*w**2/Z+2*k*w*z
    return (x,dx),(z,dz)


def sym(n):
    return [[R(0) for _ in range(n)] for i in range(n)]


def assemble(r,a,K,with_cross=True):
    n=len(a)
    if n==0 or min(a)<=0 or max(a)>=1:raise ValueError('requires positive widths below 1')
    q=[r]
    P=[R(1)]
    for u in a:
        q.append(q[-1]+u)
        P.append(P[-1]*(1-u))
    Q=q[-1]
    C=(1+r)/P[-1]
    d=C-1-Q
    k=K-d/r
    h=[a[i]/q[i] for i in range(n)]
    J=sum(h[i]*(1-P[i]) for i in range(n))
    B=[basis(q,a,P,i) for i in range(n+1)]
    H=sum(h[i]*B[i].v for i in range(n))
    last=B[n]
    He=(K*(1+r-P[n])+d*last.v)/Q
    u=last.v/Q
    dr=-C*r/(1+r)
    de=C-1
    Tr=(1+H)*dr-C*(1+J)/r
    Te=C*(1+H+u)
    L=He
    stages=[None]*n
    for i in range(n-1,-1,-1):
        z=q[i];v=a[i];Z=q[i+1];b=1-v
        R0=B[i]
        V=Row(K*(1+r-P[i])+d*R0.v,K*P[i]+d*R0.e,[(d*c,l) for c,l in R0.poles])
        E,G,F=V.energy(z,v,d)
        bx,by=R0.first(z,v)
        jx,jy=Row(1-P[i],P[i]).first(z,v)
        for j in range(i+1,n):
            y=P[j]/P[i+1]
            x1,x2,ev,gv,fv=geom(z,v,1-y)
            w=h[j]
            y1,y2=V.deriv(1-b*y)
            p=(y1+v*v*y2)/b**2
            E+=w*(p+d*ev)
            G+=w*(p+d*gv)
            F+=w*(p+d*fv)
            t1=R0.deriv(1-b*y)[0]/b
            bx+=w*(t1+x1)
            by+=w*(t1+x2)
            jx+=w*P[i]*y
            jy+=w*P[i]*y
        lx=K*(r/(z*Z)+jx)+d*bx
        ly=K*jy+d*by
        delta=(2*K+H-L-v*lx)/b
        L+=v*v*(ly-lx)/z
        D=(E+delta,G+delta,F+delta)
        y=P[n]/P[i+1]
        x1,x2=geom(z,v,1-y)[:2]
        p=V.deriv(1-b*y)[0]/b
        Y=((p+d*x1)/Q,(p+d*x2)/Q)
        Rr=(Tr/b+dr*bx+k*jx,Tr/b+dr*by+k*jy)
        Re=(Te/b+de*bx+Y[0],Te/b+de*by+Y[1])
        Rk=(1/(z*Z)-jx,-jy)
        stages[i]=(D,Rr,Re,(bx,by),Rk)
    rr=(d*(1+J)/r**2-k*(sum(h)-J)+
        (-K-d/r+k*J+L-H)/(1+r)+(1+H)*dr*dr/C-2*dr*(1+J)/r)
    re=k*(1-P[n])/Q+dr*(1+H+u)-de*(1+J)/r
    ee=(K*P[n]+d*last.e-He)/Q+C*(1+H)+2*de*u
    # The remaining, purely d-dependent cross term.
    U=sym(2*n) if with_cross else []
    for i in range(n if with_cross else 0):
        def theta(Y):
            f,fx=B[i].deriv(1-(1-a[i])*Y)
            g=residual(q[i],a[i],1-Y)
            return [(f/(1-a[i])+s,fx/((1-a[i])*Y)+w) for s,w in g]
        for j in range(i+1,n):
            c=P[j]/P[i+1]
            b=1-a[j]
            x0=theta(c)
            x1=theta(c*b)
            for z in range(2):
                v=x0[z][0]
                w=x0[z][1]*c
                p=(v/q[j]-x1[z][0]/q[j+1])/a[j]
                g=p+(q[j]*p+w-v/q[j])/a[j]
                t=sum(h[l]*P[l]/P[i+1]*theta(P[l]/P[i+1])[z][1]/b for l in range(j+1,n))
                U[2*i+z][2*j]=p+t
                U[2*i+z][2*j+1]=g+t
    return dict(q=q,a=a,r=r,K=K,H=H,C=C,d=d,stages=stages,U=U,A=(rr,re,ee))


def quad(N,rho,xi,v):
    eps=rho+xi
    z=[]
    u=[]
    for i,a in enumerate(N['a']):
        w=(1-a)*v[i]
        y=a*eps/N['q'][i]
        z.append((w-y,y))
        u.extend([a*(w-y),a*y])
        eps+=w
    out=mat(*N['A'],(rho,eps))
    l=s=0
    for i,a in enumerate(N['a']):
        D,Rr,Re,B,P=N['stages'][i]
        x=z[i]
        out+=mat(*D,x)+2*a*(rho*dot(Rr,x)+eps*dot(Re,x)+N['K']*l*dot(P,x))
        s+=a*dot(B,x)
        l+=a*v[i]
    out+=N['C']*((1+N['H'])*l*l+2*l*s)
    out+=2*N['d']*sum(dot(row,u)*t for row,t in zip(N['U'],u))
    return out

