"""Exact scaled increments from raw divided differences for two consecutive pairs."""
from fractions import Fraction as F
import random
import check

def truth(data):
    n,q,u,v,w,K,U,Ch,c0,c1,c2,*values=data
    def W(t):
        return (-U-t**2*(c0/2+t*(c1/6+t*c2/12)), -t*(c0+t*(c1/2+t*c2/3)))
    def marginal(A,Q,t):
        a,b=A(t)
        return K+a/(Q+t),(b-a/(Q+t))/(Q+t)
    def W1(t):
        x=u*(1-t)
        a,b=W(t+x)
        e,f=marginal(W,q,x)
        return a+u*t*e,(1-u)*b+u*e-u*u*t*f
    def coefficients(A,Q,a,b,mu):
        N=F(0);D=Ch/((1-a)*(1-b))
        for t,prob in mu:
            s=1-t
            x=a*(1-b)*s;y=a*(1-b*s);z=y+b*s
            Mx,X=marginal(A,Q,x);My,Y=marginal(A,Q,y);Mz,J=marginal(A,Q,z)
            L=(Mz-Mx)/(z-x);cx=(X-L)/(z-x);cz=(L-J)/(z-x)
            V=Q+a+b*s
            m=K+My-Mz
            B=a*(t+b*s)
            tau=t+(a+b-a*b)*s
            f=t*t*cz-s*(t+b*s)*cx-s*s*L+t*s/V*((1+b*t/V)*m-b*(Y-t*J))
            g=t*(t-s)*L+s*(Mx-A(tau)[1]-B*X-b*t*J+b*t/V*(m-a*b*s*(Y-J))-t*(B*cx+b*t*cz))
            N+=prob*(Q+a)*f
            D+=prob*g
        a0,b0=A(0)
        scale=Q*(Q+a)/(Q*b0-a0)
        return N*scale,(D-N)*scale
    mu=[(F(1),F(1))]+list(zip(values[::2],values[1::2]))
    left=[]
    for t,p in mu:
        s=w*(1-t)
        left.extend([(t+s,p),(s,p*w*t/(q+u+v+s))])
    f,g=coefficients(W,q,u,v,left)
    h,j=coefficients(W1,q+u,v,w,mu)
    x,y=1/u-1/v,1/v-1/w
    z=q+u;e=z+v;P=z*x;H=e*y
    gap=(u-2*(1-u)*v+(1-u)*(1-v)*w)/(u*v*w)
    assert gap==(y-x)/u+(x+y)*(x-1)-(y-1)
    assert gap*z*e==(z+u*(P-2*z))*(H-P)/u+2*P*P-(1+3*z)*P+z*z+v*(z-P)
    return [f,g,h,j,(h-f)/u,(j-g)/u]

def main():
    assert __debug__
    R=random.Random(2912)
    cases=[]
    for i in range(180):
        n=i%6
        q=F(R.randint(4,42),64)
        u=F(R.randint(7,37),1<<(9+i%10))
        v=u*(1+F(R.randint(-4,25),1024))
        w=v*(1+F(R.randint(-4,25),1024))
        c0=F(R.randint(0,20),256) if i%4 else F(0)
        c1=F(R.randint(-10,18),512) if c0 else F(0)
        c2=F(R.randint(0,20),512) if c0 else F(0)
        vals=[]
        for _ in range(n):
            vals.extend((F(R.randint(0,27),64),F(R.randint(1,16),16)))
        cases.append((n,q,u,v,w,F(65,16),F(R.randint(15,55),64),F(7),c0,c1,c2,*vals))
    actual=list(check.batches(cases))
    assert len(actual)==len(cases)
    for i,(z,b) in enumerate(zip(cases,actual)):
        check.row(b,truth(z),("adjacent differences",i))
    print("PASS exact adjacent differences",len(cases),"cases",check.checks,"enclosures")

if __name__=="__main__":
    main()
