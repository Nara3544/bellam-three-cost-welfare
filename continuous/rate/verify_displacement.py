"""Interval gradient and parameter-displacement certificate for SECOND-ORDER.md. Python 3.10+, standard library only."""
from math import isqrt
if not __debug__:
    raise RuntimeError("Run without -O")
B = 192
D = 1 << B
STEPS, ORDER = 160, 16

# Signed dyadic endpoints, as in verify_physical.py.
class Box:
    __slots__ = 'lo','hi'
    def __init__(self, lo, hi):
        assert isinstance(lo,int) and isinstance(hi,int) and lo<=hi
        self.lo,self.hi = lo,hi
    def __add__(x,y):
        y = asbox(y)
        return Box(x.lo+y.lo,x.hi+y.hi)
    __radd__ = __add__
    def __neg__(x):
        return Box(-x.hi,-x.lo)
    def __sub__(x,y):
        return x+(-asbox(y))
    def __rsub__(x,y):
        return asbox(y)+(-x)
    def __mul__(x,y):
        if isinstance(y,int):
            return Box(x.lo*y,x.hi*y) if y>=0 else Box(x.hi*y,x.lo*y)
        p=(x.lo*y.lo,x.lo*y.hi,x.hi*y.lo,x.hi*y.hi)
        return Box(min(p)>>B, (max(p)+D-1)>>B)
    __rmul__ = __mul__
    def __truediv__(x,y):
        y=asbox(y)
        assert y.lo>0
        e=[(a<<B,b) for a in (x.lo,x.hi) for b in (y.lo,y.hi)]
        return Box(min(a//b for a,b in e),max((a+b-1)//b for a,b in e))
    def __rtruediv__(x,y):
        return asbox(y)/x
    def root(x):
        assert x.lo>0
        return Box(isqrt(x.lo<<B),1+isqrt(x.hi<<B))
    def show(x):
        k=10**26
        return f"[{x.lo*k//D},{(x.hi*k+D-1)//D}]/10^26"

def asbox(x):
    return x if isinstance(x,Box) else Box(x*D,x*D)

def cell(num,n):
    return Box(num*D,(num+1)*D)/10**n

# For 1<x<2, use log(x)=sum_{i>=1} ((x-1)/x)^i/i; tail <2^-210.
def log(x):
    assert x.lo>D and x.hi<2*D
    y=(x-1)/x
    s=Box(0,1)
    for j in range(210,0,-1):
        s=y*(s+asbox(1)/j)
    return s+Box(0,1)



class Jet:
    """Value, H derivative and a derivative. One full box per component."""
    __slots__ = 'v','h','a'
    def __init__(self,v,h=0,a=0):
        self.v,self.h,self.a = asbox(v),asbox(h),asbox(a)
    def __iter__(self):
        return iter((self.v,self.h,self.a))
    def __add__(x,y):
        if not isinstance(y,Jet): return Jet(x.v+y,x.h,x.a)
        return Jet(x.v+y.v,x.h+y.h,x.a+y.a)
    __radd__=__add__
    def __neg__(x):
        return Jet(-x.v,-x.h,-x.a)
    def __sub__(x,y):
        return x+(-y)
    def __rsub__(x,y):
        return -x+y
    def __mul__(x,y):
        if not isinstance(y,Jet): return Jet(x.v*y,x.h*y,x.a*y)
        return Jet(x.v*y.v,x.h*y.v+x.v*y.h,x.a*y.v+x.v*y.a)
    __rmul__=__mul__
    def __truediv__(x,y):
        if not isinstance(y,Jet): return Jet(x.v/y,x.h/y,x.a/y)
        z=x.v/y.v
        return Jet(z,(x.h-z*y.h)/y.v,(x.a-z*y.a)/y.v)
    def __rtruediv__(x,y):
        return Jet(y)/x
    def root(x):
        z=x.v.root()
        return Jet(z,x.h/(2*z),x.a/(2*z))
    def log(x):
        return Jet(log(x.v),x.h/x.v,x.a/x.v)

# Endpoints from ../global/FAMILY.md. The derivative of g vanishes at theta_*.
H=Jet(cell(2119835738676199823830,21),1,0)
a=Jet(cell(134733839031959287030,21),0,1)
g=Jet(cell(80150373513418632624438539988338877096144671240647,50))
L=H-1
p=L/(H-a)
Ea=a*p
E1=Ea+L*((H-a)/L).log()
m=1-E1
M1=(1-g)*m*p+g*(E1-Ea*p-L*(1-p))
N1=1-M1*(1/E1-1/(E1+L))
width=1-a
step=asbox(1)/STEPS
sweep=Box(0,step.hi)
assert m.v.lo>0 and M1.v.lo>0 and N1.v.lo>0 and width.v.lo>0
assert (g*Ea-(1-g)*m).v.lo>0

def dot(X,Y,n):
    return sum((X[i]*Y[n-i] for i in range(n+1)),Jet(0))

# y=(1-r)/(1-a). Price derivatives denoted nder; series evolve in y.
def jets(y,X,q):
    u=width*y
    arrays=[[x] for x in X]
    E,w,W=arrays[:3]
    if len(X)>3:
        Z,M,N,d,bm,J=arrays[3:]
    invd=[];f=[];invE=[];wf=[];density=[];F=[]
    E2inv=[];nder=[];arg=[];roots=[];tmp=[]
    for n in range(q):
        invd.append(1/(L+u) if n==0 else -width*invd[-1]/(L+u))
        F.append(L*invd[n])
        f.append(L*dot(invd,invd,n))
        # inverse series of E by coefficient matching
        invE.append((int(n==0)-sum((E[j]*invE[n-j] for j in range(1,n+1)),Jet(0)))/E[0])
        wf.append(dot(w,f,n))
        density.append(dot(wf,invE,n))
        E.append(-F[n]*width/(n+1))
        w.append(W[n]*width/(n+1))
        W.append(density[n]*width/(n+1))
        if len(X)==3: continue
        E2inv.append(dot(invE,invE,n))
        nder.append(dot(M,E2inv,n))
        tmp.append(2*dot(Z,invd,n)-w[n])
        arg.append(dot(W,N,n)+d[n]+dot(nder,tmp,n))
        rad=dot(f,arg,n)
        if n==0:
            roots.append(rad.root())
        else:
            cross=sum((roots[j]*roots[n-j] for j in range(1,n)),Jet(0))
            roots.append((rad-cross)/(2*roots[0]))
        Z.append(2*w[n]*width/(n+1))
        M.append(-g*dot(E,f,n)*width/(n+1))
        N.append(-nder[n]*width/(n+1))
        d.append((g*density[n]-dot(N,density,n))*width/(n+1))
        bm.append((m*density[n]+dot(E,density,n))*width/(n+1))
        J.append(roots[n]*width/(n+1))
    return arrays



def inflate(x,dx):
    rad=2*(step.hi*max(abs(dx.lo),abs(dx.hi))//D+1)+D//5000
    return Box(x.lo-rad,x.hi+rad)

def solve(X):
    for j in range(STEPS):
        y=step*j
        t=jets(y,X,ORDER-1)
        # Strict Picard tube inclusion for all value and sensitivity equations.
        tube=[Jet(*(inflate(x,d) for x,d in zip(v,C[1]))) for v,C in zip(X,t)]
        for _ in range(20):
            rhs=jets(y+sweep,tube,1)
            ok=True
            new=[]
            for v,region,der in zip(X,tube,rhs):
                row=[]
                for x,r,d in zip(v,region,der[1]):
                    test=x+sweep*d
                    if r.lo<test.lo and test.hi<r.hi:
                        row.append(r)
                    else:
                        rad=2*max(abs(test.lo-x.lo),abs(test.hi-x.hi))+1
                        row.append(Box(x.lo-rad,x.hi+rad))
                        ok=False
                new.append(Jet(*row))
            if ok: break
            tube=new
        else:raise AssertionError("tube inclusion failed")
        rem=jets(y+sweep,tube,ORDER)
        X=[]
        for start,wide in zip(t,rem):
            value=wide[ORDER]
            for term in reversed(start): value=term+value*step
            X.append(value)
    return X

def zeros(*diffs):
    for diff in diffs:
        for z in diff:
            assert z.lo<=0<=z.hi

_,_,mass=solve([E1,L,Jet(1)])
E,w,W,Z,M,N,d,bm,J=solve([E1,L,Jet(1),L*L,M1,N1,(1-g)*(mass-1),H,Jet(0)])
zeros(E-Ea,W-mass,M-(1-g)*m*p,N-(g-(1-g)*m/Ea))
C=J*J/(2*bm)
print("C, C_H, C_a:",*(z.show() for z in C))


# Closed gradient of F_A=N-AU in b,h coordinates, differentiating once.
b=a/(H-a)
x=(H-a)/L
h=b+x.log()
s=1+h
mm=(1+b)*x-s
A=g/(1-g)
Wb=W-s/b
Wh=(W+1/(h*x))/s
zeros(Jet(0,W.h-Wb.v*b.h-Wh.v*h.h,W.a-Wb.v*b.a-Wh.v*h.a))
log2=Jet(asbox(3)/2).log()+Jet(asbox(4)/3).log()
ln=(h/(8*b)).log()+3*log2
U=s*ln+1-h+(b-1)*W
Nm=s+mm*W
zeros(Nm-A*U, bm-L*(Nm+U))
Fb=-b*x*W+mm*Wb-A*(b*W-s)
Fh=1+(mm+h)*W+mm*Wh-A*(ln+1/h+(b-1)*Wh)
zeros(Jet(Fb.v),Jet(Fh.v))
c=(1-g.v)/(Nm.v+U.v)
m11=c*(b.h*Fb.h+h.h*Fh.h)
m12=c*(b.h*Fb.a+h.h*Fh.a)
m21=c*(b.a*Fb.h+h.a*Fh.h)
m22=c*(b.a*Fb.a+h.a*Fh.a)
assert max(m12.lo,m21.lo)<=min(m12.hi,m21.hi)
m12=Box(max(m12.lo,m21.lo),min(m12.hi,m21.hi))
det=m11*m22-m12*m12
assert det.lo>0 and m11.lo>0
print("M_HH, M_Ha, M_aa:",*(z.show() for z in (m11,m12,m22)))
zH=(m12*C.a-m22*C.h)/det
za=(m12*C.h-m11*C.a)/det
gain=-(zH*C.h+za*C.a)/2
print("Displacement H,a:",zH.show(),za.show())
print("Half b^T M^-1 b:",gain.show())


def check(z,j,k,count=1):
    assert z.lo*10**k>j*D and z.hi*10**k<(j+count)*D

check(C.v,14064679549108666,17)
check(C.h,-8690175753391817,17,2)
check(C.a,-460461094866558,15)
check(m11,81403733183285270,18)
check(m12,173659337592472545,18)
check(m22,1296356574074847432,18)
check(zH,43375338602458349,17,44)
check(za,29709092148962990,17,17)
check(gain,8724637128292689,17,8)
