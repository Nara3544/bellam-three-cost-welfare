"""Independent local derivatives with polynomial incoming rows and exact rationals."""
import sys
from fractions import Fraction as F
from pathlib import Path
from random import Random
from subprocess import run
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from identity import J,field

def generate(seed,n):
    rng=Random(seed)
    pick=lambda low=-32,high=32,d=32:F(rng.randint(low,high),d)
    for i in range(n):
        q=pick(3,196,256)
        a=pick(1,45,256) if i%3 else F(1,2**(1+i%45))
        b,c,d=(pick()/4 for _ in range(3))
        t=(F(0),pick(1,87,128),F(1,2),F(1,2**18))[i%4]
        v=pick(0,55,128)
        yield q,a,6*pick(),pick(),b,c,d,t,v,pick(0,64)

def exact(case):
    q,a,K,R,b,c,d,t,v,m=case
    Z=q+a
    def poly(r,b,c,d):
        return lambda x:(-r-b*x**2/2-c*x**3/6-d*x**4/12,-b*x-c*x**2/2-d*x**3/3)
    W=poly(R,b,c,d)
    def mov(x):
        f,u=W(x);k=K-R/q
        return J(f,(1-x)*u+x*k),J(u,-(1-x)*(b+x*(c+d*x))-u+k)
    def pair(x,y):
        return (x,y)
    def value(s,k=K,w=W):
        i,u=field(w,q,a,k,s)
        return pair(i,i-q*u)
    def total(w):
        i,j=value(F(1),0,w);f,g=value(t,0,w)
        return i+m*f,j+m*g
    zero=field(W,q,a,K,F(0))
    def local(s):
        i,u=field(W,q,a,K,J(s,1))
        ia,ua=field(W,q,J(a,1),K,s)
        iq,uq=field(mov,J(q,1),a,K,s)
        Bi=(1-s)*i.y+s*zero[0]/Z
        Bu=(1-s)*u.y+s*zero[1]/Z
        E=i.x+a*(ia.y-Bi)
        G=iq.y-Bi;H=Bu-uq.y
        assert G==-2*u.x-a*(ua.y-Bu)
        return E,E+q*G,E+2*q*G+q*q*H
    out=[x+m*y for x,y in zip(local(F(1)),local(t))]
    out.extend(Z*f.y-f.x for f in value(J(0,1)))
    out.extend(-f.z for f in value(J(t,1)))
    out.extend(f/(Z+v) for f in value(v))
    out.extend(total(W))
    out.extend(total(poly(F(1),F(0),F(0),F(0))))
    assert abs(b)+abs(c)+abs(d)<=1
    out.extend(total(poly(F(0),b,c,d)))
    return out

if __name__=="__main__":
    if not __debug__:raise RuntimeError("use assertions")
    cases=list(generate(2903,360))
    data=str(len(cases))+"\n"+"".join(" ".join(float(x).hex() for x in a)+"\n" for a in cases)
    args=run(sys.argv[1:],text=True,input=data,capture_output=True,check=True)
    rows=args.stdout.splitlines()
    assert len(rows)==len(cases)
    checks=0
    for i,(a,b) in enumerate(zip(cases,rows)):
        vals=[F(float.fromhex(x)) for x in b.split()]
        truth=exact(a)
        assert len(vals)==2*len(truth)==30
        for k,(u,v,x) in enumerate(zip(vals[::2],vals[1::2],truth)):
            assert u<=x<=v,(i,k,tuple(map(float,(u,x,v))))
            checks+=1
    print("PASS local rows with variable D, exact rational derivatives",len(rows),"cases",checks,"enclosures")
