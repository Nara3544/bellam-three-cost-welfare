"""Independent exact tests for the C++ enclosure code. Python 3.9+, standard library only."""
from fractions import Fraction as F
from math import factorial, prod
from pathlib import Path
import random
import subprocess
import sys
from identity import J, field, rows, measures

def batches(cases):
    payload="".join(str(int(case[0]))+" "+" ".join(float(x).hex() for x in case[1:])+"\n" for case in cases)
    exe=Path(sys.argv[1] if len(sys.argv)>1 else "scratch/crosscheck").resolve()
    ans=subprocess.run([str(exe)],input=payload,text=True,stdout=subprocess.PIPE,check=True)
    for line in ans.stdout.splitlines():
        v=[F(float.fromhex(x)) for x in line.split()]
        assert len(v)%2==0
        yield list(zip(v[::2],v[1::2]))

checks=0
def encloses(v,x,note):
    global checks
    checks+=1
    low,high=x if isinstance(x,tuple) else (x,x)
    if not v[0]<=low<=high<=v[1]:
        raise AssertionError((note,"given",tuple(map(float,v)),"required",float(low),float(high),v,x))
def row(v,w,note):
    assert len(v)==len(w)
    for j,(value,ref) in enumerate(zip(v,w)):
        encloses(value,ref,(note,j))

def ex(x):
    if x<0:
        a,b=ex(-x)
        return 1/b,1/a
    v=s=F(1)
    for j in range(1,161):
        v*=x/j
        s+=v
    return s,s+v*x/161/(1-x/162)

def logpart(x):
    assert 1<=x<=2
    y=(x-1)/(x+1)
    v=2*y
    z=F(0)
    for k in range(50):
        z+=v/(2*k+1)
        v*=y*y
    return z,z+v/(101*(1-y*y))

ln2=logpart(F(2))
def log(x):
    k=x.numerator.bit_length()-x.denominator.bit_length()
    while x<F(2)**k:k-=1
    a,b=logpart(x/(F(2)**k))
    c,d=sorted(v*k for v in ln2)
    return a+c,b+d

def series(x,op):
    """Alternating integration of the ordinary exponential series."""
    v=F(1);s=F(0)
    for j in range(1,42):
        v*=-x/j
        if op=="eis":add=v/j
        elif op=="w0":add=-v/(x*(j+1))
        if j==41:return tuple(sorted((s,s+add)))
        s+=add

def coeffs(a,d):
    # Independently sum the powers of d with inner beta integrals evaluated by factorials.
    omega=F(0);lo=F(0);hi=F(0)
    for j in range(33):
        s=d**j*factorial(j)
        omega+=s/factorial(j+2)
        v=F(0)
        for k in range(1,14):v+=(-a)**k*s/factorial(j+k+2)
        lo+=v;hi+=v+a**14*s/factorial(j+16)
    return ((omega,omega+d**33/(34*35*(1-d))),series(a,"w0"),
            (lo-a*d**33/(34*35*36*(1-d)),hi))

def arithmetic(rng):
    global checks
    encloses((F(.6931471805599452),F(.6931471805599454)),ln2,"log 2")
    cases=[]
    for j in range(100):
        a=F(rng.randrange(-1000,1001),256)
        b=F(rng.randrange(128,256),128)*F(2)**rng.randrange(-120,121)
        x=F(rng.randrange(-4096,4097),128)
        s=F(rng.randrange(1,512),1024)
        y=F(rng.randrange(1,686),512)
        d=F(rng.randrange(1,385),512)
        if j<3:x=(-F(32),F(0),F(32))[j]
        if 3<=j<7:s=(F(1,2**45),F(.1),F(.10000000000000002),F(511,1024))[j-3]
        cases.append((1,a,b,x,s,y,d))
    for case,v in zip(cases,strict_rows(batches(cases),len(cases))):
        _,a,b,x,s,y,d=case
        row(v[:6],[a+b,a-b,a*b,a/b,a*a,b**3],"operations")
        assert v[6][0]>0 and v[6][0]**2<=b<=v[6][1]**2
        checks+=1
        low,high=log(1-s)
        chi=(-high-s,-low-s)
        row(v[7:],[ex(x),log(b),chi,series(y,"eis"),*coeffs(s,d)],"transcendentals")
    print("PASS rational brackets and arithmetic",len(cases),flush=True)

def strict_rows(it,n):
    a=list(it)
    assert len(a)==n
    return a

def fields(rng):
    cases=[]
    for i in range(120):
        q=F(rng.randrange(4,257),256)
        a=F(1,2**(1+i%33)) if i%2==0 else F(rng.randrange(1,90),256)
        t=[F(0),F(1),F(1,2),F(rng.randrange(1,512),512)][i%4]
        K,U,d0,d1,d2=[F(rng.randrange(-64,65),32) for _ in range(5)]
        if i%5==0:d1=d2=F(0)
        cases.append((2,q,a,K,U,d0,d1,d2,t))
    for case,out in zip(cases,strict_rows(batches(cases),len(cases))):
        _,q,a,K,U,d0,d1,d2,t=case
        def raw(x):
            w=-U-d0*x**2/2-d1*x**3/6-d2*x**4/12
            wp=-d0*x-d1*x**2/2-d2*x**3/3
            return w,wp
        def mov(x):
            w,wp=raw(x)
            return (J(w,(1-x)*wp+x*(K-U/q)),J(wp,-(1-x)*(d0+d1*x+d2*x*x)-wp+K-U/q))
        ft=field(raw,q,a,K,J(t,1))
        fa=field(raw,q,J(a,1),K,t)
        fq=field(mov,J(q,1),a,K,t)
        zero=field(raw,q,a,K,F(0))
        B=[(1-t)*f.y+t*x/(q+a) for f,x in zip(ft,zero)]
        assert fq[0].y-B[0]==-2*ft[1].x-a*(fa[1].y-B[1])
        values=[]
        for j in range(2):
            f=ft[j]
            values.extend((f.x,f.y,f.z,fa[j].y,fq[j].y))
        values.extend((ft[0].x+a*(fa[0].y-B[0]),fq[0].y-B[0],B[1]-fq[1].y))
        row(out,values+values,("jets and cubic enclosures",case))
    print("PASS interval jets and cubic enclosures",len(cases),flush=True)

def pairratio(i,q,a,K,C,mu,W,M):
    u,v=a[i:i+2];Z=q[i+1]
    num=F(0)
    den=C*sum(w for t,w in mu[0])/((1-u)*(1-v))
    for t,prob in mu[i+2]:
        s=1-t
        x=u*(1-v)*s;y=u*(1-v*s);z=y+v*s
        X=M(i,x)[1];Y=M(i,y)[1];N=M(i,z)[1]
        gap=z-x
        L=(M(i,z)[0]-M(i,x)[0])/gap
        cx,cz=(X-L)/gap,(L-N)/gap
        J0=K+M(i,y)[0]-M(i,z)[0]
        V=Z+v*s
        T0=t+(u+v-u*v)*s
        f=t*t*cz-s*(t+v*s)*cx-s*s*L+t*s/V*((1+v*t/V)*J0-v*(Y-t*N))
        D=u*(t+v*s)
        g=t*(t-s)*L+s*(M(i,x)[0]-W(i,T0)[1]-D*X-v*t*N+v*t/V*(J0-u*v*s*(Y-N))-t*(D*cx+v*t*cz))
        num+=prob*Z*f
        den+=prob*g
    assert den>0
    return num/den

def staircases():
    cases=[]
    for n in range(2,7):
        cases.append((3,n,F(3,32),F(9,2),*([F(1,16)]*n)))
        cases.append((3,n,F(5,32),F(17,4),*[F(13+2*i,256) for i in range(n)]))
    cases.append((3,7,F(3,32),F(9,2),*[F(6+i,128) for i in range(7)]))
    it=batches(cases)
    pairs=0;entries=0
    for case in cases:
        _,n,r,K,*a=case
        q,C,d,W,M=rows(r,a,K)
        Q=q[-1];mu=measures(q,a)
        for i in range(n+1):
            m=mu[i]
            moments=[sum(t**j*p for t,p in m)-1 for j in range(4)]
            w,v,h=W(i,F(0));U=q[i]*v-w
            avg=U/q[i]-(W(i,1)[0]-(1+q[i])*w/q[i])
            b=[q[i],q[i]-r,Q-q[i],prod(1-u for u in a[:i]),*moments,U,avg,-h,-h]
            if i<n:b.extend([a[i],q[i]/a[i]])
            if i<n-1:
                dif=1/a[i]-1/a[i+1]
                b.extend([dif,q[i+1]*dif])
            result=next(it)
            row(result,b,("shape and moments",case,i))
            tau=1-prod(1-u for u in a[i:])
            for t in (F(1,4),F(1,2),F(3,4),F(1)):
                encloses(result[10],-W(i,t*tau)[2],("reachable D",case,i,t))
                encloses(result[11],-W(i,t)[2],("global D",case,i,t))
        for i in range(n-1):
            cp=pairratio(i,q,a,K,C,mu,W,M)
            ans=next(it)
            if 0<=cp<=1:
                row(ans,[1,cp,1,cp],("adjacent ratio",i,case))
                pairs+=1
        # No transformation or adjoint identities enter these derivatives.
        def direction(b):
            u,_,_,wp,_=rows(J(r,b[0]),[J(x,y) for x,y in zip(a,b[1:])],K)
            T=1+u[-1]-wp(n,1)[0]
            P=T/(1+u[-1])
            return T.y,P.y*(1+Q),P.z*(1+Q)
        base=[[int(i==j) for i in range(n+1)] for j in range(n+1)]
        vals=[direction(t) for t in base]
        for i in range(n+1):
            want=[]
            for j in range(i):
                x=direction([c+e for c,e in zip(base[i],base[j])])[2]
                want.append((x-vals[i][2]-vals[j][2])/2)
            want.append(vals[i][2])
            row(next(it),want,("full Hessian",case,i))
            entries+=len(want)
        row(next(it),[vals[1][0]-vals[0][0],vals[-1][1],1+Q-W(n,1)[0]],("endpoint residuals",case))
    assert next(it,None) is None and pairs==sum(case[1]-1 for case in cases)
    print("PASS small staircases",len(cases),"adjacent ratios",pairs,"projected Hessian entries",entries,flush=True)

if __name__=="__main__":
    if not __debug__:raise RuntimeError("requires assertions")
    rng=random.Random(608199)
    arithmetic(rng)
    fields(rng)
    staircases()
    print("PASS enclosures",checks)
