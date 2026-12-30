"""Dyadic Taylor models on 0 <= t <= 1.

The coefficient of t^N is a bounded FUNCTION on the whole interval, of
absolute value <= rad / ONE.  Terms of lower degree are constant intervals.
All error propagation uses integers. Only the order is a user choice.
"""
from limit import I, ONE, UNIT, ZERO, sqrt, req
from rarity import logpos

N=16

def widen(x,r):
    return I(x.lo-r,x.hi+r)

def updiv(n,d):
    req(n>=0 and d>0,'positive quotient')
    return (n+d-1)//d

def make(x):
    if isinstance(x,TM):return x
    return TM([x if isinstance(x,I) else x*UNIT]+[ZERO]*(N-1),0)

def normal(a):
    return sum(x.mag() for x in a)

def base(t):
    x=make(t)
    return x.a[0]

def count(a):
    i=len(a)
    while i and not a[i-1].mag():i-=1
    return i

def dot(a,b,k):
    return sum((a[j]*b[k-j] for j in range(max(0,k+1-len(b)),min(k+1,len(a)))),ZERO)

def convolution(left,right,n):
    # Independent interval products in each coefficient. Accumulate signed
    # integer numerators first, round once per coefficient.
    lo=[0]*n
    hi=[0]*n
    for i in range(min(n,len(left))):
        a,b=left[i].lo,left[i].hi
        if not (a or b):continue
        for j in range(min(n-i,len(right))):
            c,d=right[j].lo,right[j].hi
            k=i+j
            if a>=0:
                if c>=0:lo[k]+=a*c;hi[k]+=b*d
                elif d<=0:lo[k]+=b*c;hi[k]+=a*d
                else:lo[k]+=b*c;hi[k]+=b*d
            elif b<=0:
                if c>=0:lo[k]+=a*d;hi[k]+=b*c
                elif d<=0:lo[k]+=b*d;hi[k]+=a*c
                else:lo[k]+=a*d;hi[k]+=a*c
            elif c>=0:lo[k]+=a*d;hi[k]+=b*d
            elif d<=0:lo[k]+=b*c;hi[k]+=a*c
            else:lo[k]+=min(a*d,b*c);hi[k]+=max(a*c,b*d)
    return [I(l//ONE,-((-u)//ONE)) for l,u in zip(lo,hi)]


class TM:
    __slots__=('a','rad')
    def __init__(self,a,rad=0):
        req(len(a)==N and rad>=0,'model dimension')
        self.a=a
        self.rad=rad
    @staticmethod
    def coordinate(a,d):
        return TM([a,d]+[ZERO]*(N-2))
    def __neg__(self):
        return TM([-x for x in self.a],self.rad)
    def __add__(self,y):
        if not isinstance(y,TM):return TM([self.a[0]+y]+self.a[1:],self.rad)
        return TM([x+z for x,z in zip(self.a,y.a)],self.rad+y.rad)
    __radd__=__add__
    def __sub__(self,y):return self+(-y)
    def __rsub__(self,y):return (-self)+y
    def __mul__(self,y):
        if not isinstance(y,TM):
            n=abs(y)*self.rad if isinstance(y,int) else updiv(y.mag()*self.rad,ONE)
            return TM([x*y for x in self.a],n)
        na,nb=count(self.a),count(y.a)
        z=convolution(self.a[:na],y.a[:nb],N)
        # Bound all products of total degree >= N without relying on
        # cancellations in the high coefficients.
        total=y.rad
        r=self.rad*(normal(y.a)+y.rad)
        for i,x in enumerate(self.a):
            if i:total+=y.a[N-i].mag()
            if i>=na:break
            r+=x.mag()*total
        return TM(z,updiv(r,ONE))
    __rmul__=__mul__
    def mag(self):return normal(self.a)+self.rad
    def enclosure(self):
        return widen(I(self.a[0].lo+sum(min(0,x.lo) for x in self.a[1:]),
                       self.a[0].hi+sum(max(0,x.hi) for x in self.a[1:])),self.rad)
    def inverse(self):
        r=self.enclosure()
        req(r.lo>0,'TM reciprocal domain')
        b=[1/self.a[0]]
        for k in range(1,N):
            b.append(-b[0]*dot(self.a[1:],b,k-1))
        p=TM(b)
        # 1 - self*p has identically zero coefficients below degree N.
        return TM(b,updiv((self*p).rad*ONE,r.lo))
    def root(self):
        r=self.enclosure()
        req(r.lo>0,'TM square root domain')
        b=[sqrt(self.a[0])]
        for k in range(1,N):
            w=dot(b[1:],b[1:],k-2) if k>1 else ZERO
            b.append((self.a[k]-w)/(2*b[0]))
        p=TM(b)
        den=sqrt(r).lo+p.enclosure().lo
        return TM(b,updiv(((p*p).rad+self.rad)*ONE,den))
    def logarithm(self):
        # For P=sum a_k t^k first approximate log(P) by L using P L'=P'.
        # Then integrate (P'-P L')/P and bound log(self)-log(P) separately.
        p=TM(self.a)
        lo=min(self.enclosure().lo,p.enclosure().lo)
        req(lo>0,'TM logarithm domain')
        b=[logpos(self.a[0])]
        d=[]
        for k in range(1,N):
            u=dot(self.a[1:],d,k-2) if k>1 else ZERO
            d.append((k*self.a[k]-u)/self.a[0])
            b.append(d[-1]/k)
        prod=p*TM(d+[ZERO])
        residual=prod.a[-1].mag()+prod.rad
        return TM(b,updiv((self.rad*N+residual)*ONE,N*lo))
    def __truediv__(self,y):
        if isinstance(y,int):
            req(y>0,'TM division by positive integer')
            return TM([x/y for x in self.a],updiv(self.rad,y))
        return self*(y.inverse())
    def __rtruediv__(self,y):return self.inverse()*y
    def __pow__(self,k):
        req(type(k)==int and k>=0,'TM nonnegative power')
        if not k:return make(1)
        if k==1:return self
        z=self**(k//2)
        return z*z if k%2==0 else z*z*self
    def end(self):
        return widen(sum(self.a,ZERO),self.rad)
    def integral(self):
        return widen(sum((x/(i+1) for i,x in enumerate(self.a)),ZERO),updiv(self.rad,N+1))


def linear(A,x,f,w):
    """Solve x'=w*(A x + f). A is a list of sparse rows (j,TM).
    x gives initial intervals and f Taylor models or exact zeros.
    """
    y=[[v] for v in x]
    f=[make(v) for v in f]
    for k in range(N-1):
        for i,row in enumerate(A):
            v=f[i].a[k]
            for j,c in row:
                v+=dot(c.a,y[j],k)
            y[i].append(w*v/(k+1))
    poly=[TM(z) for z in y]
    norm=max(sum(c.mag() for j,c in row) for row in A)
    bound=0
    for row,b in zip(A,f):
        z=sum((poly[j]*c for j,c in row),b)
        bound=max(bound,z.a[-1].mag()+z.rad)
    # Integral equation in the norm max_i sup |x_i-P_i|/t^N.
    # Use 1/N also for the integral of t^N.
    err=updiv(w.mag()*bound*ONE,N*ONE**2-w.mag()*norm)
    return [TM(z,err) for z in y]

