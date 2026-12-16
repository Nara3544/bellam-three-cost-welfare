"""Direct physical-price verification of C. Python 3.10+, standard library only."""
from math import isqrt
if not __debug__:
    raise RuntimeError("Run without -O")
B = 192
D = 1 << B
STEPS, ORDER = 320, 17

# Signed dyadic endpoints; no normalized seller coordinates or mass formula.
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

H=cell(2119835738676199823830,21)
a=cell(134733839031959287030,21)
g=cell(80150373513418632624438539988338877096144671240647,50)
L=H-1
p=L/(H-a)
Ea=a*p
E1=Ea+L*log((H-a)/L)
m=1-E1
M1=(1-g)*m*p+g*(E1-Ea*p-L*(1-p))
N1=1-M1*(1/E1-1/(E1+L))
step=(1-a)/STEPS
sweep=Box(0,step.hi)
assert m.lo>0 and M1.lo>0 and N1.lo>0 and step.lo>0
assert (g*Ea-(1-g)*m).lo>0

def dot(X,Y,n):
    return sum((X[i]*Y[n-i] for i in range(n+1)),asbox(0))

# u=1-r. Price derivatives denoted nder; all series evolve toward larger u.
def jets(u,X,q):
    arrays=[[x] for x in X]
    E,w,W=arrays[:3]
    if len(X)>3:
        Z,M,N,d,bm,J=arrays[3:]
    invd=[];f=[];invE=[];wf=[];density=[];F=[]
    E2inv=[];nder=[];arg=[];roots=[];tmp=[]
    for n in range(q):
        invd.append(1/(L+u) if n==0 else -invd[-1]/(L+u))
        F.append(L*invd[n])
        f.append(L*dot(invd,invd,n))
        # inverse series of E by coefficient matching
        invE.append((int(n==0)-sum((E[j]*invE[n-j] for j in range(1,n+1)),asbox(0)))/E[0])
        wf.append(dot(w,f,n))
        density.append(dot(wf,invE,n))
        E.append(-F[n]/(n+1))
        w.append(W[n]/(n+1))
        W.append(density[n]/(n+1))
        if len(X)==3: continue
        E2inv.append(dot(invE,invE,n))
        nder.append(dot(M,E2inv,n))
        tmp.append(2*dot(Z,invd,n)-w[n])
        arg.append(dot(W,N,n)+d[n]+dot(nder,tmp,n))
        rad=dot(f,arg,n)
        if n==0:
            roots.append(rad.root())
        else:
            cross=sum((roots[j]*roots[n-j] for j in range(1,n)),asbox(0))
            roots.append((rad-cross)/(2*roots[0]))
        Z.append(2*w[n]/(n+1))
        M.append(-g*dot(E,f,n)/(n+1))
        N.append(-nder[n]/(n+1))
        d.append((g*density[n]-dot(N,density,n))/(n+1))
        bm.append((m*density[n]+dot(E,density,n))/(n+1))
        J.append(roots[n]/(n+1))
    return arrays

def solve(X):
    for j in range(STEPS):
        u=step*j
        t=jets(u,X,ORDER-1)
        # Independently check a strict Picard tube inclusion for the step.
        tube=[]
        for x,C in zip(X,t):
            rad=2*(step.hi*max(abs(C[1].lo),abs(C[1].hi))//D+1)+D//5000
            tube.append(Box(x.lo-rad,x.hi+rad))
        for _ in range(12):
            rhs=jets(u+sweep,tube,1)
            new=[]
            for x,y,der in zip(X,tube,rhs):
                test=x+sweep*der[1]
                if y.lo<test.lo and test.hi<y.hi:
                    new.append(y)
                else:
                    rad=2*max(abs(test.lo-x.lo),abs(test.hi-x.hi))+1
                    new.append(Box(x.lo-rad,x.hi+rad))
            if all(x is y for x,y in zip(new,tube)):break
            tube=new
        else:raise AssertionError("tube inclusion failed")
        rem=jets(u+sweep,tube,ORDER)
        X=[]
        for start,wide in zip(t,rem):
            value=wide[ORDER]
            for term in reversed(start): value=term+step*value
            X.append(value)
    return X

_,_,mass=solve([E1,L,asbox(1)])
E,w,W,Z,M,N,d,bm,J=solve([E1,L,asbox(1),L*L,M1,N1,(1-g)*(mass-1),H,asbox(0)])
for diff in (E-Ea,W-mass,M-(1-g)*m*p,N-(g-(1-g)*m/Ea)):
    assert diff.lo<=0<=diff.hi
C=J*J/(2*bm)
print("Mass:",mass.show())
print("Benchmark:",bm.show())
print("Physical integral:",J.show())
print("Coefficient:",C.show())
assert C.lo*10**17>14064679549108666*D and C.hi*10**17<14064679549108667*D
