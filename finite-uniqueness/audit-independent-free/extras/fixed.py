"""Certified value and gradient of the actual finite threshold tree.

Only integer operations after reading the dyadic inputs. Work is O(m N^2).
No recurrence from the Hessian or minimizer cover is used.
"""
from math import comb, isqrt
from itertools import accumulate
from fractions import Fraction

BITS = 224
ONE = 1 << BITS

def req(test, message):
    if not test:
        raise ArithmeticError(message)

class I:
    __slots__ = ('lo','hi')
    def __init__(self, lo=0, hi=None):
        self.lo = lo
        self.hi = lo if hi is None else hi
        if self.lo > self.hi:
            raise ArithmeticError("negative interval width")
    @classmethod
    def rational(cls, f):
        q = Fraction(f)
        t = q.numerator * ONE
        return cls(t//q.denominator, -((-t)//q.denominator))
    @classmethod
    def hex(cls, s):
        f = float.fromhex(s)
        return cls.rational(f)
    def __repr__(self):
        return "[%.12g, %.12g]" % (self.lo/ONE, self.hi/ONE)
    def __neg__(self):
        return I(-self.hi,-self.lo)
    def __add__(self,y):
        if isinstance(y,int):
            y *= ONE
            return I(self.lo+y, self.hi+y)
        return I(self.lo+y.lo, self.hi+y.hi)
    __radd__ = __add__
    def __sub__(self,y):
        if isinstance(y,int):
            y *= ONE
            return I(self.lo-y,self.hi-y)
        return I(self.lo-y.hi, self.hi-y.lo)
    def __rsub__(self,y):
        return I(y*ONE-self.hi,y*ONE-self.lo)
    def __mul__(self,y):
        if isinstance(y,int):
            return I(y*self.lo,y*self.hi) if y>=0 else I(y*self.hi,y*self.lo)
        x0,x1 = self.lo,self.hi
        y0,y1 = y.lo,y.hi
        p0=x0*y0
        p1=x0*y1
        p2=x1*y0
        p3=x1*y1
        return I(min(p0,p1,p2,p3)>>BITS, -((-max(p0,p1,p2,p3))>>BITS))
    __rmul__ = __mul__
    def inverse(self):
        if self.lo<=0<=self.hi:
            raise ZeroDivisionError
        return I((ONE**2)//self.hi, -((-ONE**2)//self.lo))
    def __truediv__(self,y):
        if isinstance(y,int):
            req(y>0,"positive divisor")
            return I(self.lo//y, -((-self.hi)//y))
        return self*y.inverse()
    def __rtruediv__(self,y):
        return self.inverse()*y
    def __pow__(self,p):
        req(isinstance(p,int) and p>=0, "natural power")
        x,y=self,I(ONE)
        while p:
            if p&1:
                y=y*x
            p>>=1
            if p:
                x=x*x
        return y
    def mag(self):
        return max(abs(self.lo),abs(self.hi))
    def pos(self):
        return I(max(self.lo,0),max(self.hi,0))
    def contains(self,y):
        yy = Fraction(y)*ONE
        return self.lo<=yy<=self.hi

def powers(x,n):
    v = [I(ONE)]
    for i in range(n):
        v.append(v[-1]*x)
    return v

def compute(r,a,N):
    m=len(a)
    req(r.lo>0 and N>=2 and m>0 and all(x.lo>0 and x.hi<ONE for x in a),"domain")
    q=[r]+list(accumulate(a,initial=r))[1:]
    Q=q[m]
    S=1+Q
    C=1+r
    for x in a:
        C=C/(1-x)
    d=C-S
    # tcap[i] is the exact support bound T_i, by the first branch.
    # Each partial derivative wrt an independent r, a_1, ..., a_m satisfies
    # sum |d mu_i(atom)| <= A[i] and |dt|<=1 at each atom.
    tcap=[I()]*(m+1)
    A=[I()]*(m+1)
    tab=[[comb(n,j) for j in range(n+1)] for n in range(N+1)]
    v=[[I()]*(N+1) for _ in range(m+1)]
    memory=[None]*m
    G=I()
    for i in range(m-1,-1,-1):
        x,t,z=q[i],a[i],q[i+1]
        alpha=t/z
        prev=v[i+1]
        G+=t*(1+prev[1])
        T=tcap[i+1]
        tcap[i]=t+(1-t)*T
        A[i]=(1+t/x)*A[i+1]+(1+prev[0])*(t*z+x+t)/(x*x)
        req((1-alpha*T).lo>0,"residual denominator")
        J=[I()]*(N+1)
        J[N]=I(0,(prev[0]*(T**(N+1))/(1-alpha*T)).hi)
        for j in range(N-1,-1,-1):
            J[j]=prev[j+1]+alpha*J[j+1]
        ax=powers(t,N)
        bx=powers(1-t,N)
        bu=[b*u for b,u in zip(bx,prev)]
        base=[]
        H=[]
        for n,row in enumerate(tab):
            main=I()
            residual=I()
            for j,c in enumerate(row):
                main+=ax[n-j]*bu[j]*c
                residual+=J[j]*(-c if (j&1) else c)
            base.append(main)
            H.append(residual)
            val=main+alpha*ax[n]*residual
            if n==0:
                val+=t/x
            req(val.hi>=0,"nonnegative moment")
            v[i][n]=val.pos()
        memory[i]=(J,ax,bx,base,H)
    h=1+v[0][0]
    K=(S+d*h)/G
    # Reverse mode for T_k at fixed k=K(r,a). The leftover J_N is treated
    # as an independent variable. Its *total* derivative is enclosed below.
    lam=[d]+[I()]*N
    da=[I()]*m
    dq=[I()]*m
    err=0
    for i in range(m):
        x,t,z=q[i],a[i],q[i+1]
        alpha=t/z
        J,ax,bx,base,H=memory[i]
        dy=[I()]*(N+1)
        g=[I()]*(N+1)
        p=lam[0]/x
        c=-lam[0]*t/(x*x)
        dalpha=I()
        for n,row in enumerate(tab):
            v0=lam[n]
            if n:
                p+=v0*n*((base[n-1]-base[n])/(1-t)+alpha*ax[n-1]*H[n])
            h0=v0*ax[n]
            dalpha+=h0*H[n]
            for j,k in enumerate(row):
                dy[j]+=v0*ax[n-j]*k
                g[j]+=h0*(-k if (j&1) else k)
        for j in range(N+1):
            dy[j]*=bx[j]
            g[j]*=alpha
        for j in range(N):
            dy[j+1]+=g[j]
            dalpha+=g[j]*J[j+1]
            g[j+1]+=alpha*g[j]
        T=tcap[i+1]
        U=1-alpha*T
        # |d alpha| <= 1/z, both x and t can move by at most one.
        rest=A[i+1]*(T**(N+1))/U+v[i+1][0]*(T**N)*(N+1+T*T/z)/(U*U)
        err+=(I(g[N].mag())*rest).hi
        c-=dalpha*alpha/z
        p+=dalpha*(1-alpha)/z
        dy[1]-=K*t
        lam=dy
        da[i]=p-K*(1+v[i+1][1])
        dq[i]=c
    gr=[I()]*(m+1)
    acc=I()
    for i in range(m-1,-1,-1):
        gr[i+1]=1-h+C*h/(1-a[i])+da[i]+acc+I(-err,err)
        acc+=dq[i]
    gr[0]=1-h+C*h/(1+r)+acc+I(-err,err)
    return K,gr,G,err

def enclosure(r,a,N,kmin,kmax,Amin,curv):
    k,g,G,err=compute(r,a,N)
    req(kmin.hi<=k.lo<=k.hi<=kmax.lo,("K target",kmin,k,kmax))
    req(Amin.lo>0 and curv.lo>0,"positive metric bounds")
    # k is the exact odds at the candidate. Since T_k(x*) <= T_k(x0) = 0,
    # strong convexity bounds both the objective gap and the parameter error.
    norm2=sum(x.mag()**2 for x in g)
    gap=I(0,-((-norm2)>>BITS))/(2*curv*Amin)
    rad=I(0,2*(isqrt(norm2)+1))/curv
    odds=I(k.lo-gap.hi,k.hi)
    gamma=1-1/(1+odds)
    return odds,gamma,rad,k,g,G,err

