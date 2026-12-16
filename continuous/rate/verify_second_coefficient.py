"""Second-order fixed-parameter coefficient in SECOND-ORDER.md. Python 3.10+, standard library only."""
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



# Step variable t>=0, r=r0+sgn*t with sgn=-1 in passes 1,2 and +1 in pass 3.
def jets(r0,X,q,sgn):
    arr=[[x] for x in X]
    E,w,T=arr[:3]
    if len(X)>3:
        Z,Z3,R,N,d0=arr[3:8]
        if sgn<0:
            bm,Jtot,V=arr[8:]
        else:
            xi,Y,S,A1,A2,A3,top,B1,U2,K2,Kxi=arr[8:]
    invd=[];f=[];invE=[];wf=[];Q=[];F=[];wNp=[];tmp=[]
    invE2=[];Np=[];Npp=[];Epp=[];J=[];rad=[];qroot=[];qinv=[]
    invd2=[];Zr=[];Z3r2=[];Zr2=[];P=[];d=[];omega=[]
    Yp=[];Jp=[];C2=[];Pd=[];osc=[];Yf=[];PNp=[];xiY=[]
    for n in range(q):
        u=1 if not n else 0
        gap=H-r0
        invd.append(1/gap if not n else sgn*invd[-1]/gap)
        invd2.append(dot(invd,invd,n))
        F.append(L*invd[n])
        f.append(L*invd2[n])
        invE.append((u-sum((E[j]*invE[n-j] for j in range(1,n+1)),asbox(0)))/E[0])
        wf.append(dot(w,f,n))
        Q.append(dot(wf,invE,n))
        E.append(sgn*F[n]/(n+1))
        w.append(-sgn*T[n]/(n+1))
        T.append(-sgn*Q[n]/(n+1))
        if len(X)==3: continue
        invE2.append(dot(invE,invE,n))
        Np.append(dot(R,invE2,n))
        J.append(dot(T,N,n)+d0[n]-dot(w,Np,n))
        Zr.append(dot(Z,invd,n))
        tmp.append(2*Zr[n]-w[n])
        rad.append(dot(T,N,n)+d0[n]+dot(Np,tmp,n))
        aa=dot(f,rad,n)
        if n==0: qroot.append(aa.root())
        else:
            rest=sum((qroot[j]*qroot[n-j] for j in range(1,n)),asbox(0))
            qroot.append((aa-rest)/(2*qroot[0]))
        qinv.append((u-sum((qroot[j]*qinv[n-j] for j in range(1,n+1)),asbox(0)))/qroot[0])
        Z.append(-sgn*2*w[n]/(n+1))
        Z3.append(-sgn*3*Z[n]/(n+1))
        R.append(sgn*g*dot(E,f,n)/(n+1))
        N.append(sgn*Np[n]/(n+1))
        d0.append(sgn*(dot(N,Q,n)-g*Q[n])/(n+1))
        if sgn<0:
            bm.append((m*Q[n]+dot(E,Q,n))/(n+1))
            Jtot.append(qroot[n]/(n+1))
            V.append(dot(f,qinv,n)/(n+1))
            continue

        # All derivatives below are physical price derivatives.
        Epp.append(g*f[n]-2*dot(F,Np,n))
        Npp.append(dot(Epp,invE,n))
        Jp.append(2*dot(T,Np,n)-g*Q[n]-dot(w,Npp,n))
        Z3r2.append(dot(Z3,invd2,n))
        Zr2.append(dot(Z,invd2,n))
        d.append(I*qinv[n])
        P.append(dot(f,d,n))
        Pd.append(dot(P,d,n))
        omega.append(g*dot(P,invE,n))
        PNp.append(dot(P,Np,n))
        Yf.append(dot(Y,f,n))
        xiY.append(dot(xi,Y,n))
        xi.append(-P[n]/(2*(n+1)))
        S.append(Yf[n]/(n+1))
        A1.append(PNp[n]/(n+1))
        A2.append(dot(PNp,invd,n)/(n+1))
        A3.append(A2[n]/(n+1))
        yy=-dot(Np,xi,n)-g*P[n]/2+A1[n]/2-2*A3[n]+C*F[n]+S[n]-dot(F,Y,n)
        Yp.append((yy-sum((E[j]*Yp[n-j] for j in range(1,n+1)),asbox(0)))/E[0])
        Y.append(Yp[n]/(n+1))
        # top accumulates E(H)*Y(H), starting at C*H.
        top.append((gap*Yf[n]-(Yf[n-1] if n else 0)
                    -(gap*PNp[n]-(PNp[n-1] if n else 0)+dot(P,N,n))/2)/(n+1))
        B1.append((dot(xi,Q,n)+mu*Q[n])/(n+1))
        Kxi.append(dot(xiY,Q,n)/(n+1))
        # Formula (5), factoring out d^2 f = P*d:
        # J/(6g0)-J'/12-N' Z2/(2g0^2)+N'w/g0+N''(Z3/g0^2-Z2/g0)/2
        # where g0=H-r.
        nqw=dot(w,Np,n)
        wNp.append(nqw)
        C2.append(dot(J,invd,n)/6-Jp[n]/12-dot(Np,Zr2,n)/2
                  +dot(wNp,invd,n)+(dot(Npp,Z3r2,n)-dot(Npp,Zr,n))/2)
        U2.append(dot(Pd,C2,n)/(n+1))
        osc.append((dot(w,Yp,n)-dot(T,Y,n))/2-dot(Yp,Zr,n)
                   +(dot(omega,Zr,n)-dot(omega,Z3r2,n)-dot(omega,w,n)/6)/2)
        K2.append(dot(P,osc,n)/(n+1))
    return arr

def solve(origin,X,sgn):
    for j in range(STEPS):
        u=origin+sgn*step*j
        t=jets(u,X,ORDER-1,sgn)
        # Independently check a strict Picard tube inclusion for the step.
        tube=[]
        for x,C in zip(X,t):
            rad=2*(step.hi*max(abs(C[1].lo),abs(C[1].hi))//D+1)+D//5000
            tube.append(Box(x.lo-rad,x.hi+rad))
        for _ in range(12):
            rhs=jets(u+sgn*sweep,tube,1,sgn)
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
        rem=jets(u+sgn*sweep,tube,ORDER,sgn)
        X=[]
        for start,wide in zip(t,rem):
            value=wide[ORDER]
            for term in reversed(start): value=term+step*value
            X.append(value)
    return X



def checkzero(*diffs):
    for t in diffs:assert t.lo<=0<=t.hi

zero=asbox(0)
one=asbox(1)
_,_,mass=solve(one,[E1,L,one],-1)
X1=[E1,L,one,L*L,L*L*L,M1,N1,(1-g)*(mass-1)]
X=solve(one,X1+[H,zero,zero],-1)
E,w,T,Z,Z3,R,N,d0,bm,I,V=X
checkzero(E-Ea,T-mass,R-(1-g)*m*p,N-(g-(1-g)*m/Ea))
C=I*I/(2*bm)
mu=I*V/2
print("C,mu:",C.show(),mu.show(),flush=True)
Ya=(C*(Ea+m)-(1-g)*mu)/Ea
X0=[Ea,w,mass,Z,Z3,(1-g)*m*p,g-(1-g)*m/Ea,d0]
out=solve(a,X0+[zero,Ya,zero,zero,zero,zero,C*H,zero,zero,zero,zero],1)
checkzero(*(u-v for u,v in zip(X1,out[:8])))
xi,Y,S,A1,A2,A3,top,B1,U2,K2,Kxi=out[8:]
checkzero(xi+mu,top)
L2=Kxi-K2
D0=(-U2+L2-C*B1)/bm
print("U2, L2, C*B1:",U2.show(),L2.show(),(C*B1).show())
print("Frozen coefficient:",D0.show())


def bracket(z,j,k,count=1):
    assert z.lo*10**k>j*D and z.hi*10**k<(j+count)*D

bracket(C,14064679549108666,17)
bracket(D0,-679682025686730,17,2)
# Gain enclosure certified independently by verify_displacement.py.
gain=Box(8724637128292689*D,8724637128292697*D)/10**17
Dn=D0-gain
Dk=C+Dn
print("n=k-1 and k second coefficients:",Dn.show(),Dk.show())
bracket(Dn,-940431915397943,16,2)
bracket(Dk,466036039512924,16,2)
