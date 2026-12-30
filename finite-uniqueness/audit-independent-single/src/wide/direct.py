"""Exact second order jets for the generation-two objective with a leading block of zero widths.
At infinity this block is allowed any total velocity with no sum of squares cost.
"""
from fractions import Fraction as R

class J:
    def __init__(self,c=0,x=0,y=0):
        self.c,self.x,self.y=R(c),R(x),R(y)
    def __add__(self,w):
        if not isinstance(w,J):w=J(w)
        return J(self.c+w.c,self.x+w.x,self.y+w.y)
    __radd__=__add__
    def __neg__(self):
        return J(-self.c,-self.x,-self.y)
    def __sub__(self,b):
        return self+-b
    def __rsub__(self,b):
        return b+-self
    def __mul__(self,w):
        if not isinstance(w,J):w=J(w)
        return J(self.c*w.c,self.x*w.c+self.c*w.x,
                 self.y*w.c+2*self.x*w.x+self.c*w.y)
    __rmul__=__mul__
    def inv(self):
        return J(1/self.c,-self.x/self.c**2,
                  (2*self.x**2/self.c-self.y)/self.c**2)
    def __truediv__(self,b):
        if not isinstance(b,J):b=J(b)
        return self*b.inv()
    def __rtruediv__(self,b):
        return self.inv()*b

def direct(r,a,K,rho,xi,v):
    """Original double sum with either a finite zero prefix, or an infinitesimal extra interval xi."""
    R0=J(r,rho,rho*rho/(1+r))
    X=J(0,xi)
    q=[R0+X]
    P=[J(1)]
    steps=[]
    for h,u in zip(a,v):
        e=J(h,(1-h)*u,-(1-h)*u*u)
        steps.append(e)
        P.append(P[-1]*(1-e))
        q.append(q[-1]+e)
    C=(1+R0)*(1+X+X*X/2)/P[-1]
    d=C-1-q[-1]
    H=X/R0-X*X/(2*R0*R0)
    G=X
    for i,u in enumerate(steps):
        h=u/q[i]
        G+=u+h*(X*(1-P[i])+X*X*P[i]/2)
        H+=h*(1+X*(1-P[i])/R0+X*X/(2*R0)*(P[i]-(1-P[i])/R0))
        for j in range(i-1):
            g=steps[j]*(1-P[i]/P[j+1])
            G+=h*g
            H+=h*g/(q[j+1]-g)
    return (C+d*H-K*G).y

def kernel(q,a,y):
    Z=q+a
    p=q+a*y
    g=Z/p-1
    gq=-a*(1-y)/p**2
    ga=q*(1-y)/p**2
    gt=Z*a*y/p**2
    gtt=gt*(2*a*y/p-1)
    gqt=a*y/p**2-2*gt/p
    gat=(Z+a)*y/p**2-2*gt*y/p
    gqa=(1-y)*(p-2*q)/p**3
    gaa=-2*ga*y/p
    gqq=-2*gq/p
    A=ga-gt-(1-y)/Z
    B=(1-(1-a)*y)/q+gq-gt-(1-y)/Z
    At=gat-gtt-y/Z
    Bt=(1-a)*y/q+gqt-gtt-y/Z
    E=gaa-gat+(1-y)/Z**2-At
    F=y/q+gqa-gat+(1-y)/Z**2-Bt
    L=-(1-(1-a)*y)/q**2+gqq-gqt+(1-y)/Z**2-Bt
    return g,gt,gtt,A,B,At,Bt,E,F,L

def chart(r,a,K):
    """Coefficients of the endpoint and local second variations, created with rational arithmetic."""
    n=len(a)
    q,p,h=[r],[R(1)],[]
    for b in a:
        h.append(b/q[-1])
        q.append(q[-1]+b)
        p.append(p[-1]*(1-b))
    C=(1+r)/p[-1]
    Q=q[-1]
    d=C-1-Q
    j=sum(v*(1-u) for v,u in zip(h,p))
    M=K-d/r
    hr=-K-d/r+M*j
    hdr=-(1+j)/r
    hrr=d*(1+j)/r**2-M*(sum(h)-j)
    def V(i,y=R(1)):
        args=[kernel(q[t],a[t],y*p[i]/p[t+1]) for t in range(i)]
        u=1+sum(z[0] for z in args)
        u1=sum(z[1] for z in args)
        u2=sum(z[2] for z in args)
        return K*(1+r-p[i]*y)+d*u,K*p[i]*y+d*u1,-K*p[i]*y+d*u2,u,u1,u2
    def first(i,y):
        _,_,_,A,B,At,Bt,E,F,L=kernel(q[i],a[i],y)
        b=1-a[i];v=V(i,b*y)
        return (a[i]/b*v[1]+d*A,d*B,a[i]/b*v[2]+d*At,d*Bt,
                (v[1]+a[i]**2*v[2])/b**2+d*E,d*F,d*L,
                a[i]/b*v[4]+A,B)
    last=V(n)
    he=last[0]/Q
    hde=last[3]/Q
    hee=(last[1]-he)/Q
    HD=sum(h[i]*V(i)[3] for i in range(n))
    uu=0
    row=[None]*n
    for i in range(n-1,-1,-1):
        s,e,z=q[i],a[i],q[i+1]
        b=1-e
        v,v1,v2,u,u1,u2=V(i)
        y,y1,y2,uy,uy1,uy2=V(i,b)
        P=v/s-y/z
        U=P+h[i]*(v1-v/s)
        Pd=u/s-uy/z
        Ud=Pd+h[i]*(u1-u/s)
        A0,B0=first(i,R(1))[:2]
        E=y/z**2-y1/(b*z)-A0/z
        F=y/z**2-y1/(b*z)+(v1-v/s)/s-B0/z
        L=(1-2*h[i])*(v1-v/s)/s+h[i]*(v2+d/s)+y/z**2-(y1+d*h[i])/z-B0/z
        for t in range(i+1,n):
            g=h[t]
            A,B,_,_,ev,fv,lv,ad,bd=first(i,p[t]/p[i+1])
            P+=g*A
            U+=g*B
            Pd+=g*ad
            Ud+=g*bd
            E+=g*ev
            F+=g*fv
            L+=g*lv
        E+=(2*K+HD-he-P-uu)/b
        uu+=U
        row[i]=E,F,L,Pd,Ud
    data={}
    def coeff(i,y):
        if (i,y) not in data:
            data[i,y]=[first(t,y*p[i]/p[t+1])[:4] for t in range(i)]
        return data[i,y]
    def quadratic(rho,xi,v):
        w=[(1-b)*u for b,u in zip(a,v)]
        eta=[rho+xi]
        for x in w:eta.append(eta[-1]+x)
        ee=eta[-1]
        c=rho/(1+r)+xi+sum(v)
        cache={}
        def theta(i,y=R(1)):
            if (i,y) not in cache:
                b0=M*(1-p[i]*y)*rho
                b1=M*p[i]*y*rho
                for t,(A,B,At,Bt) in enumerate(coeff(i,y)):
                    b0+=A*w[t]+B*eta[t]
                    b1+=At*w[t]+Bt*eta[t]
                cache[i,y]=b0,b1
            return cache[i,y]
        t=hrr*rho**2+hee*ee**2+2*ee*theta(n)[0]/Q
        g=hdr*rho+hde*ee
        for i in range(n):
            E,F,L,Pd,Ud=row[i]
            b=1-a[i]
            z0,z1=theta(i)
            P=z0/q[i]-theta(i,b)[0]/q[i+1]
            U=P+h[i]*(z1-z0/q[i])
            P+=a[i]/b*sum(h[j]*theta(i,p[j]/p[i])[1] for j in range(i+1,n))
            t+=E*w[i]**2+2*F*w[i]*eta[i]+L*eta[i]**2+2*(P*w[i]+U*eta[i])
            g+=Pd*w[i]+Ud*eta[i]
        t+=(hr+he-HD+uu)*rho**2/(1+r)
        return t+C*(1+HD)*c**2+2*g*(C*c-ee)
    return quadratic

def main():
    count=0
    for n in range(1,9):
        for K in (R(403,100),R(109,25)):
            r=R(n+1,32)
            a=[R(2*i+1,2*n*(n+2)) for i in range(n)]
            if n%2==0:a[0]=R(0)
            if n%3==0:a.reverse()
            fun=chart(r,a,K)
            for i in range(n+2):
                for j in range(i+1):
                    x=[R(int(k in (i,j))) for k in range(n+2)]
                    z=fun(x[0],x[1],x[2:])
                    assert z==direct(r,a,K,x[0],x[1],x[2:])
                    count+=1
    print('PASS exact polarizations vs original double sum n=1..8',count)
if __name__=='__main__':
    if not __debug__:raise ValueError('requires assertions')
    main()

