"""Dyadic interval proof of the limiting parameters, turning points and ranks.
Only Python's integer arithmetic and rational inputs. See LIMIT.md.
"""
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
from math import factorial, isqrt
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'extras'))
from fixed import I, ONE, req

ZERO=I()
UNIT=I(ONE)
rat=I.rational

def rng(a,b):
    return I(rat(a).lo,rat(b).hi)

def inter(a,b):
    return I(max(a.lo,b.lo),min(a.hi,b.hi))

def expand(x,s):
    return I(x.lo-s,x.hi+s)

def mid(x):
    return I((x.lo+x.hi)//2)

def display(z,n=36):
    def dec(t):
        whole,rest=divmod(abs(t),10**n)
        sign='-' if t<0 else ''
        return f'{sign}{whole}.{rest:0{n}d}'
    return '['+dec((z.lo*10**n)//ONE)+', '+dec(-((-z.hi*10**n)//ONE))+']'

def sqrt(x):
    req(x.lo>0,'positive square root')
    return I(isqrt(x.lo*ONE),isqrt(x.hi*ONE)+1)

# exp and the analytic part of the primitive of exp(-x)/x, |x|<=2.
N=68
COEFF_EXP=[rat(Fraction(1,factorial(j))) for j in range(N+1)]
COEFF_L=[ZERO]+[rat(Fraction((-1)**j,j*factorial(j))) for j in range(1,N+1)]
PAD=rat(Fraction(9*(2**(N+1)),factorial(N+1))).hi

def taylor(x,cc):
    req(x.mag()<=2*ONE,'Taylor argument')
    p=cc[-1]
    for a in reversed(cc[:-1]):
        p=p*x+a
    return expand(p,PAD)

def increasing(fn,x):
    if x.lo==x.hi:return fn(x)
    return I(fn(I(x.lo)).lo,fn(I(x.hi)).hi)

def exp(x):
    return increasing(lambda t:taylor(t,COEFF_EXP),x)

LOGN=80
LOGPAD=rat(Fraction(3,3**(2*LOGN+1))).hi

def log12(x):
    req(ONE<=x.lo<=x.hi<=2*ONE,'normalized log')
    y=(x-1)/(x+1)
    y2=y*y
    total=ZERO
    # Keep the power series evaluated on point intervals.
    for j in range(LOGN-1,-1,-1):
        total=total*y2+UNIT/(2*j+1)
    return expand(2*y*total,LOGPAD)

LOG2=log12(I(2*ONE))

def logpoint(x):
    req(x.lo==x.hi and x.lo>0 and x.hi<=2*ONE,'log domain')
    i=0
    while x.lo<ONE:
        x=2*x
        i+=1
    return log12(x)-i*LOG2

def log(x):
    return increasing(logpoint,x)

def prim(x):
    return increasing(lambda z:logpoint(z)+taylor(z,COEFF_L),x)

def hfun(q,Q):
    return exp(q-Q)+(1+Q)*exp(q)*(prim(Q)-prim(q))

def vfun(q,Q,h):
    return exp(2*(q-Q))+1+2*Q-2*(1+q)*h+2*(1+Q)*exp(2*q)*(prim(2*Q)-prim(2*q))

def data(r,Q,K):
    S=1+Q
    ea=exp(Q-r)
    C=(1+r)*ea
    d=C-S
    h=hfun(r,Q)
    g=S-r*h
    Z=(h+1/(ea*Q))/S
    lg=log(Q)-log(r)
    U=S*lg+1-Q+(r-1)*h
    UQ=lg+1/Q+(r-1)*Z
    F=S+d*h-K*U
    Fr=(K-d/r)*g-r*ea*h
    FQ=1+(C-1)*h+d*Z-K*UQ
    A=(2*ea+d/(r*r))*g+(K-d/r)*(g-h)-(1-r)*ea*h
    B=-(C-1)*g/r+(K-d/r)*(1-r*Z)-r*ea*(h+Z)
    D=C*h+2*(C-1)*Z-d/(ea*Q*Q)-K*(1/Q-1/(Q*Q)+(1-r)/(ea*Q*Q))
    J=[[A,B,g],[B,D,-UQ],[Fr,FQ,-U]]
    return [Fr,FQ,F],J

def solve(A,b):
    n=len(b)
    v=[row[:]+[s] for row,s in zip(A,b)]
    for j in range(n):
        v[j]=[s/v[j][j] for s in v[j]]
        for i in range(n):
            if i!=j:
                v[i]=[s-v[i][j]*t for s,t in zip(v[i],v[j])]
    return [row[-1] for row in v]

def endpoints():
    # Slightly wider than the binary64 endpoints in (55).
    box=[rng('.067429','.068361'),rng('.638709','.641441'),rng('4.03779','4.03879')]
    _,jac=data(*box)
    A,B=jac[0][:2]
    D=jac[1][1]
    det=A*D-B*B
    req(A.lo>0 and det.lo>0 and jac[2][-1].hi<0,'endpoint strong convexity')
    print('Initial curvature A, det',display(A,5),display(det,5))
    for j in range(14):
        center=list(map(mid,box))
        f,_=data(*center)
        _,jac=data(*box)
        step=solve(jac,[-v for v in f])
        box=[inter(x,c+d) for x,c,d in zip(box,center,step)]
    for name,x in zip(['r','Q','K'],box):
        print(name,display(x,48))
        req((x.hi-x.lo)*10**53<ONE,'endpoint enclosure')
    r,Q,K=box
    print('welfare',display(1-1/(K+1),48))
    return box


def mul(a,b):
    return [sum((a[j]*b[k-j] for j in range(k+1)),ZERO) for k in range(len(a))]

def div(a,b):
    c=[]
    for k in range(len(a)):
        c.append((a[k]-sum((c[j]*b[k-j] for j in range(k)),ZERO))/b[0])
    return c

def deriv(a):
    return [(i+1)*x for i,x in enumerate(a[1:])]+[ZERO]

class Profile:
    def __init__(self,par):
        r,Q,K=par
        self.r,self.Q,self.K=r,Q,K
        self.S=1+Q
        C=(1+r)*exp(Q-r)
        self.d=C-1-Q
        h=hfun(r,Q)
        self.J=C*h/K
        self.U=(1+Q)*(log(Q)-log(r))+1-Q+(r-1)*h
        self.hg=h
        self.b=1-r+self.d/K

    def jet(self,x,n):
        # Taylor coefficients in q, powers of q-x up through n.
        h=[hfun(x,self.Q)]
        v=[vfun(x,self.Q,h[0])]
        w=[self.b*exp(self.r-x)]
        ix=[1/x]
        S=self.S
        for j in range(n):
            m=(self.Q if j==0 else ZERO)-x*h[j]-(h[j-1] if j else ZERO)
            v.append(2*(v[j]-m)/(j+1))
            h.append((h[j]-S*ix[j])/(j+1))
            w.append(-w[j]/(j+1))
            ix.append(-ix[j]/x)
        # ell=J-S+(2-w)H+(q-1+w)(1-Q+S*q+2*V)/q^2
        wh=mul(w,h)
        z=[2*t for t in v]
        z[0]+=1-self.Q+S*x
        z[1]+=S
        w[0]+=x-1
        w[1]+=1
        s=mul(mul(w,z),mul(ix,ix))
        y=[2*t-u+l for t,u,l in zip(h,wh,s)]
        y[0]+=self.J-S
        req(y[0].lo>0,'ell lower bound')
        return y

    def local(self,x):
        # L = -q ell'/(2 ell), up to the second derivative.
        y=self.jet(x,3)
        q=[x,UNIT,ZERO,ZERO]
        l=[-s/2 for s in div(mul(q,deriv(y)),y)]
        hazard=[t+2*u-w for t,u,w in zip(mul(q,deriv(l)),mul(l,l),l)]
        mass=[t+3*u+w for t,u,w in zip(hazard,mul(q,l),mul(q,q))]
        peak=[t-u for t,u in zip(l,q)]
        return [z[:2] for z in [hazard,mass,peak]]

    def isolate(self,label,j,lo,hi,sign):
        x=rng(lo,hi)
        req(x.lo>self.r.hi and x.hi<self.Q.lo,'interior root')
        req((sign*self.local(I(x.lo))[j][0]).hi<0,'left sign')
        req((sign*self.local(I(x.hi))[j][0]).lo>0,'right sign')
        slope=sign*self.local(x)[j][1]
        req(slope.lo>0,'strictly signed derivative')
        for _ in range(12):
            c=mid(x)
            f=self.local(c)[j][0]
            x=inter(x,c-f/self.local(x)[j][1])
        req((x.hi-x.lo)*10**48<ONE,'root width')
        print(label,display(x,42),'slope times',sign,display(slope,7))
        return x

    def locations(self):
        return [
            self.isolate('hazard',0,'.0687399','.0687400',-1),
            self.isolate('early mass',1,'.0859929','.0859930',-1),
            self.isolate('late mass',1,'.2786652','.2786653',1),
            self.isolate('width peak',2,'.2787438','.2787439',-1)]

    def density(self,x,n):
        ell=self.jet(x,n)
        y=[sqrt(ell[0])]
        for k in range(1,n+1):
            y.append((ell[k]-sum((y[j]*y[k-j] for j in range(1,k)),ZERO))/(2*y[0]))
        return y

    def integrate(self,a,b,panels,n=16):
        # Use the exact same endpoints throughout, despite interval rounding.
        req(a.hi<b.lo and n%2==0 and n>=2,'integral setup')
        h=(b-a)/(2*panels)
        ans=ZERO
        for i in range(panels):
            c=a+(2*i+1)*h
            co=self.density(c,n-1)
            mag=self.density(I(c.lo-h.hi,c.hi+h.hi),n)[n].mag()
            val=sum((co[j]*(h**(j+1))/(j+1) for j in range(0,n,2)),ZERO)
            err=(I(mag)*h**(n+1)/(n+1)).hi
            ans+=2*expand(val,err)
        return ans

    def all_ranks(self,pts):
        grid=[self.r]+pts+[self.Q]
        areas=[self.integrate(a,b,n) for a,b,n in zip(grid,grid[1:],[2,12,80,2,88])]
        total=sum(areas,ZERO)
        print('Z',display(total,26))
        print('U',display(self.U,32))
        print('mean per-unit hazard at each endpoint',display(total/sqrt(self.jet(self.r,1)[0]),23),display(total/sqrt(self.jet(self.Q,1)[0]),23))
        print('K first correction',display(self.K*total**2/(2*self.U),23))
        print('welfare first correction',display(self.K*total**2/(2*self.U*(1+self.K)**2),23))
        for i,name in enumerate(['hazard','early mass','late mass','width peak']):
            tau=sum(areas[:i+1],ZERO)/total
            req((tau.hi-tau.lo)*10**20<ONE,'rank precision')
            print('rank',name,display(tau,23))
        gap=areas[3]/total
        req(gap.lo>0 and (gap.hi-gap.lo)*10**23<ONE,'separation')
        print('rank gap',display(gap,26))

def main():
    par=endpoints()
    p=Profile(par)
    pts=p.locations()
    p.all_ranks(pts)
    print('PASS endpoint, turning points, rank and value integrals')

if __name__=='__main__':
    main()

