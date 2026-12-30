"""Exact rational regressions of the variational and adjacent-cell identities.
No interval/kernel code or numerical differentiation used here."""
from fractions import Fraction as Q
import random
from math import prod

class J:
    def __init__(self,x,y=0,z=0):
        self.x,self.y,self.z=map(Q,(x,y,z))
    def __neg__(self):
        return J(-self.x,-self.y,-self.z)
    def __add__(self,b):
        if not isinstance(b,J): b=J(b)
        return J(self.x+b.x,self.y+b.y,self.z+b.z)
    __radd__=__add__
    def __sub__(self,b): return self+(-b)
    def __rsub__(self,b): return (-self)+b
    def __mul__(self,b):
        if not isinstance(b,J): b=J(b)
        return J(self.x*b.x,self.x*b.y+self.y*b.x,
                 self.x*b.z+2*self.y*b.y+self.z*b.x)
    __rmul__=__mul__
    def inv(self):
        r=1/self.x
        return J(r,-self.y*r*r,(2*self.y*self.y*r-self.z)*r*r)
    def __truediv__(self,b):
        return self*(b.inv() if isinstance(b,J) else 1/Q(b))
    def __rtruediv__(self,b): return b*self.inv()
    def __pow__(self,k):
        if k<0:return self.inv()**(-k)
        return prod([self]*k)

def rows(r,a,K,fixed_d=None):
    C=(1+r)/prod(1-x for x in a)
    d=C-1-r-sum(a) if fixed_d is None else fixed_d
    # independent sum over the entire prefix rather than the single-cell update
    q=[r]
    for x in a:q.append(q[-1]+x)
    def W(i,t):
        f,g,h=-d,0,0
        for j in range(i):
            v=a[j]*prod(1-x for x in a[j+1:i])
            y=v*(1-t)
            M,M1,M2=Mrow(j,y)
            f=f+(a[j]-y)*M
            g=g+v*(M-(a[j]-y)*M1)
            h=h+v*v*((a[j]-y)*M2-2*M1)
        return f,g,h
    def Mrow(i,t):
        w,w1,w2=W(i,t)
        z=q[i]+t
        v=w/z
        g=(w1-v)/z
        return K+v,g,(w2-2*g)/z
    return q,C,d,W,Mrow

def measures(q,a):
    cur=[(Q(1),Q(1))]
    allm=[cur]
    for i in reversed(range(len(a))):
        b=a[i]
        temp=[]
        for t,w in cur:
            x=b*(1-t)
            temp.append((t+x,w))
            if t:temp.append((x,w*b*t/(q[i]+x)))
        cur=temp
        allm.append(cur)
        assert sum(w*(q[i]+t) for t,w in cur)==1+q[-1]
    return list(reversed(allm))

def field(W,q,a,K,t):
    def M(x):
        f,g=W(x)
        return K+f/(q+x),(g-f/(q+x))/(q+x)
    s=1-t
    x=a*s
    m,mp=M(x)
    m0=M(Q(0))[0]
    ma=M(a)[0]
    u=W(t+x)[1]
    I=s*(m-u)-(1+a)*t*s*mp+t*(ma-m)/a
    H=s*(m0-u)-t*(m-m0)/a+t*t*mp+a*t*s*(m0-W(x)[1])/(q+x)
    return I,(H-I)/a

def run(r,a,K,rho,w):
    n=len(a)
    q,C,d,W,M=rows(r,a,K)
    mu=measures(q,a)
    end=q[-1]
    h=sum(p for t,p in mu[0])
    ell=sum(t*p for t,p in mu[0])
    m0=M(0,0)[0]
    qp,Cp,dp,Wp,Mp=rows(J(r,rho),[J(x,y) for x,y in zip(a,w)],K)
    Phi=1-Wp(n,1)[0]/(1+qp[-1])
    eps=rho+sum(w)
    assert Phi.x==(C+d*(h-1)-K*sum(a[i]*sum(t*p for t,p in mu[i+1]) for i in range(n)))/(1+end)
    def theta(i,t):
        b=Wp(i,t)
        f=W(i,t)
        v=M(i,0)[0]
        u=qp[i].y
        return (b[0].y-u*((1-t)*f[1]+t*v),
                (b[1].y if isinstance(b[1],J) else 0)-u*((1-t)*f[2]-f[1]+v))
    def Z(i,F):return F(i,1)[0]/(1+q[i])-F(i,0)[0]/q[i]
    value=ell*m0*rho + (h*(C-1)-K+Z(n,W))*eps-h*C*r*rho/(1+r)
    T=h*dp.z+ell*(d*rho**2/r**2-2*rho*dp.y/r)-(h-ell)*m0*rho**2
    R=q[-1]*W(n,0)[1]-W(n,0)[0]
    T+=eps**2*(2*(K-Z(n,W))/(1+end)-R/end**2)+2*eps*Z(n,theta)
    for i,b in enumerate(a):
        Q0=q[i]
        eta=qp[i].y
        def f(t):
            if isinstance(t,J):
                v,g,g2=W(i,t.x)
                return J(v,t.y*g),J(g,t.y*g2)
            return W(i,t)[:2]
        def moving(t):
            v,g,g2=W(i,t)
            return (J(v,(1-t)*g+t*M(i,0)[0]),J(g,(1-t)*g2-g+M(i,0)[0]))
        I0,U0=field(f,Q0,b,K,Q(0))
        for t,p in mu[i+1]:
            I,U=field(f,Q0,b,K,t)
            Y=field(f,Q0,J(b,1),K,t)
            A=field(f,Q0,b,K,J(t,1))
            B=field(moving,J(Q0,1),b,K,t)
            Bi=(1-t)*A[0].y+t*I0/(Q0+b)
            Bu=(1-t)*A[1].y+t*U0/(Q0+b)
            E=I+b*(Y[0].y-Bi)
            G=-2*U-b*(Y[1].y-Bu)
            H=Bu-B[1].y
            assert G==B[0].y-Bi
            it,ut=field(lambda t:theta(i,t),Q0,b,Q(0),t)
            assert theta(i+1,t)[0]==theta(i,t+b*(1-t))[0]+b*t*theta(i,b*(1-t))[0]/(Q0+b*(1-t))-b*w[i]*I+b*b*eta*U
            value+=p*(b*w[i]*I-b*b*eta*U)
            T+=p*(w[i]**2*E+2*b*w[i]*eta*G+b*b*eta**2*H+2*b*(w[i]*it-b*eta*ut))
        value+=h*C*b*w[i]/(1-b)
    assert value==(1+end)*Phi.y
    assert T==(1+end)*Phi.z
    for i in range(n-1):
        z=list(a)
        z[i]=J(a[i],1)
        z[i+1]=J(a[i+1],-1)
        _,_,_,W1,_=rows(r,z,K)
        _,_,_,Wfixed,_=rows(r,z,K,d)
        u,v=a[i:i+2]
        Z0=q[i+1]
        B=h*C*(v-u)/((1-u)*(1-v))
        for t,prob in mu[i+2]:
            s=1-t
            x=u*(1-v)*s
            y=u*(1-v*s)
            z=y+v*s
            X=M(i,x)[1]
            Y=M(i,y)[1]
            N=M(i,z)[1]
            gap=z-x
            L=(M(i,z)[0]-M(i,x)[0])/gap
            cx,cz=(X-L)/gap,(L-N)/gap
            J0=K+M(i,y)[0]-M(i,z)[0]
            V=Z0+v*s
            T0=t+(u+v-u*v)*s
            f=t*t*cz-s*(t+v*s)*cx-s*s*L+t*s/V*((1+v*t/V)*J0-v*(Y-t*N))
            D=u*(t+v*s)
            g=t*(t-s)*L+s*(M(i,x)[0]-W(i,T0)[1]-D*X-v*t*N+v*t/V*(J0-u*v*s*(Y-N))-t*(D*cx+v*t*cz))
            form=(v-u)*g-u*v*f
            assert Wfixed(i+2,t)[0].y==form
            B+=prob*form
        assert W1(n,1)[0].y==B

if __name__=="__main__":
    if not __debug__:raise RuntimeError("requires assertions")
    rng=random.Random(339299)
    for n in range(1,6):
        for k in range(5):
            r=Q(rng.randrange(1,12),35)
            a=[Q(x,79) for x in rng.sample(range(1,19),n)]
            if k==4 and n>1:a[1]=a[0]
            w=[Q(rng.randrange(-10,11),13) for i in a]
            run(r,a,Q(rng.randrange(30,50),10),Q(rng.randrange(-10,11),9),w)
        print("PASS m",n,"5 rational tests")
