"""Independent integer enclosures for the actual C++ control matrices.
The integrals are expanded in the unshifted integration variable. No third-party library.
"""
import sys,math
from functools import lru_cache
from fractions import Fraction as R
U=1<<244

def cv(x):
    if isinstance(x,I):return x
    x=R(x)*U
    return I(math.floor(x),math.ceil(x))

class I:
    __slots__=('l','h')
    def __init__(self,l,h):
        assert l<=h
        self.l=l
        self.h=h
    def __neg__(self):return I(-self.h,-self.l)
    def __add__(self,b):
        b=cv(b)
        return I(self.l+b.l,self.h+b.h)
    __radd__=__add__
    def __sub__(self,b):return self+-cv(b)
    def __rsub__(self,b):return cv(b)+-self
    def __mul__(self,b):
        b=cv(b)
        u=[x*y for x in (self.l,self.h) for y in (b.l,b.h)]
        return I(min(u)//U,-(-max(u)//U))
    __rmul__=__mul__
    def inv(self):
        assert self.l>0
        return I(U*U//self.h,-((-U*U)//self.l))
    def __truediv__(self,b):return self*cv(b).inv()
    def __rtruediv__(self,b):return cv(b)*self.inv()
    def __pow__(self,n):
        assert n>=0
        r=cv(1)
        for i in range(n):r*=self
        return r
def ball(v):
    y=cv(v).h
    return I(-y,y)

def expo(x):
    assert max(abs(x.l),abs(x.h))*10<=11*U
    t=cv(1)+ball(5)
    for i in range(57,0,-1):t=1+x*t/i
    return t
def nearlog(z):
    # |z|<=1/3, 2*atanh(z)
    assert max(abs(z.l),abs(z.h))*3<=U+4
    t=ball(1)
    for j in range(80,-1,-1):t=cv(1)/(2*j+1)+z*z*t
    return 2*z*t
def log(x):
    i=0
    while x.l<U:
        x=x*2
        i-=1
    while x.l>=2*U:
        x=x/2
        i+=1
    return nearlog((x-1)/(x+1))+i*nearlog(cv(1)/3)

@lru_cache(None)
def moments(r0,a0):
    r,A=cv(r0),cv(a0)
    Q=r+A
    # Integral of t^n/(r+t)^k, k=0..3
    table={}
    for n in range(54):
        table[n,0]=A**(n+1)/(n+1)
    for k in range(1,4):
        table[0,k]=log(Q/r) if k==1 else (1/r**(k-1)-1/Q**(k-1))/(k-1)
        for n in range(1,54):table[n,k]=table[n-1,k-1]-r*table[n-1,k]
    def plain(k,t=0):return (1+A)*table[t,k]-table[t+1,k]
    def integrate(f):
        err=cv(R(11,10)**51/math.factorial(51))*cv(1000000)
        return sum((-1)**n*f(n)/math.factorial(n) for n in range(51))+I(-err.h,err.h)
    # All additional factors on [0,A] integrate in absolute value to < 10^6.
    h,w,u=[integrate(lambda n:plain(k,n)) for k in range(1,4)]
    v3=plain(3)-integrate(lambda n:plain(3,n)+plain(3,n+1))
    mu=table[1,1]-table[0,1]+integrate(lambda n:table[n,1])
    return h,w,u,v3,mu

def formula(r0,A0,x0,k0,major,s0,f0):
    r,A,x,K,s,f=map(cv,(r0,A0,x0,R(k0,100),s0,f0))
    div=cv(1) if major else cv(4)/3
    eta=cv(1) if major else -cv(1)/3
    Q=r+A
    g=expo(A+x)
    al=g-1
    de=al-A
    d=de+r*al
    k=K-d/r
    chi=expo(-A)-1/g
    H,W,U0,V,mu=moments(r0,A0)
    z=A/r-(A-1+1/g)/(r*Q)-H-chi/Q**2
    def matrix(h,w,u,gv,y,yp,zz):
        j=(g+al*h-d*w)/(1+r)
        return ((r-1)*g*(1+h)+(2*g+d/r**2)*y-k*zz+j,
                -g*(1+h-r*w)+k*yp+de*y/r**2+j,
                2*d*u-2*al*w-2*K*div*gv+j)
    def base(h,w,u,gv):
        return matrix(h,w,u,gv,1+A-r*h,-h+r*w,(1+r)*h-A)
    def kernel(t,n):
        # Take analytic derivatives of the simple poles at t.
        def pole(j,m):
            return (-1)**m*math.prod(range(j,j+m))/(r+t)**(j+m)
        gain=0
        for i in range(n+1):
            value=expo(t)-(1+t if i==0 else 1 if i==1 else 0)
            gain+=math.comb(n,i)*value*pole(3,n-i)
        M=base(pole(1,n),pole(2,n),pole(3,n),gain)
        return [r*r*(i-j) for i,j in zip(M,base(0,0,0,0))]
    D0=base(H,W,U0,V)
    D=[r*r*i-chi*j-div*r*r*(t+1/(1+r)**2)/4 for i,j,t in zip(D0,kernel(A,1),(1,0,0))]
    Schur=D[2]-D[1]**2/D[0]
    B=[R(5,32)*i for i in D];B[2]+=R(47,64)*Schur
    out=[z,*D,*B]
    out.extend(r**3*h/2 for h in kernel(cv(0),2))
    out.extend(((r**5*h/2)+A/4*(5*r**4*h+r**5*j))/(r*Q)
               for h,j in zip(kernel(cv(0),2),kernel(cv(0),3)))
    out.extend(Q**3*h/2 for h in kernel(A,2))
    y=r/s-r;q=r+y
    L=log(q/r)
    hmax=f*(q*L-y)
    wmax=f*(y/r-L)
    umax=f*y*y/(2*r*r*q)
    for p in (1/Q,1/q):
        for h,w in ((0,0),(hmax,0),(0,wmax),(hmax,wmax)):
            u=umax if major else cv(0)
            dh=h/q
            dw=(w+(p+1/q)*h)/q
            du=(u+(p+1/q)*w+((p*p if major else 0)+p/q+1/q**2)*h)/q
            Y=(y-r*h)/q
            Yp=-(p+1/q)*Y+(-h+r*w)/q
            Z=(1-y+(1+r)*h)/q
            off=matrix(dh,dw,du,0,Y,Yp,Z)
            zero=matrix(0,0,0,0,0,0,0)
            out.extend(b-eta*mu*r*r*(i-j) for i,j,b in zip(off,zero,B))
    return out

def main():
    seen=set();count=0
    for row in sys.stdin:
        fields=row.split()
        r,A,x=map(float,fields[:3]);k,m,i=map(int,fields[3:6]);s,f=map(float,fields[6:8])
        key=(r,A,x,k,m,i)
        assert key not in seen;seen.add(key)
        answer=formula(r,A,x,k,m,s,f)
        assert len(answer)==40 and len(fields)==8+2*len(answer)
        data=list(map(R.from_float,map(float,fields[8:])))
        for j,v in enumerate(answer):
            l,h=data[2*j:2*j+2]
            assert l*U<=v.l<=v.h<=h*U,(key,j,float(l),v.l/U,v.h/U,float(h))
            assert (h-l)/(1+abs(l))<R(1,10**8)
            count+=1
    assert len(seen)==128
    print('PASS independent integration and derivatives in actual matrices',len(seen),'records',count,'enclosures')
if __name__=='__main__':
    if not __debug__:raise ValueError('requires assertions')
    main()

