"""Exact algebra checks for X3, X8, X13 and samples of Taylor enclosures.

Uses an s-time Taylor expansion instead of a q-time matrix recurrence.
No numerical ODE solution is used in the algebra checks.
"""
from fractions import Fraction as R
from math import comb, factorial
from random import Random
import tmodel as tm
import motion as m
from limit import rat, I, UNIT, ZERO, ONE, req

def scalar(*coeff):
    return m.Laurent({(j,j,i):R(c) for j in range(m.N)
                      for i,c in enumerate(coeff) if c})

identity=scalar(1)
nil=m.Laurent()
def acc(seq):return sum(seq,nil)
def product(x,y,d):return acc(x[j]*y[d-j] for j in range(d+1))
def mul(x,y,N=4):return [product(x,y,d) for d in range(N+1)]

def exact():
    def evalrow(row,x,q,t):
        return sum(c*t**j/q**p for (i,j,p),c in x.items() if i==row)
    def step(row,j,q,t):
        # Action on an atom at t, (t+a(1-t))^row + ...
        if j<=row:return comb(row,j)*t**(row-j)*(1-t)**j
        return t/q*(1-t)**row*((t-1)/q)**(j-row-1)
    M=[identity,m.B,m.B2,m.B3,m.B4]
    for q,t in [(R(1,8),R(3,5)),(R(7,12),R(0)),(R(2),R(1)),(R(3,20),R(-2,9))]:
        for l in range(5):
            for j in range(5):
                req(evalrow(l,M[j],q,t)==step(l,j,q,t),'moment row')
    D=[-m.B,m.D1,m.D2,m.D3]
    for j in range(4):
        req(product(D,M,j)==M[j].deriv()-(j+1)*M[j+1],'right logarithmic derivative')
    print('PASS 100 atom moments and four matrix D identities')
    for poly in [(1,), (3,-4),(R(1,5),0,3,1)]:
        b=scalar(*poly)
        d=b.deriv()
        e=d.deriv()
        # Time derivative, no q-increment Taylor inversion.
        y=[nil,b]
        for j in range(2,5):y.append(b*y[-1].deriv()/j)
        bb=b*b
        b3=bb*b
        G=[m.B,b*m.X,bb*m.X2,
           b3*m.X3-bb*d*m.X.connection()/12-b*d*d*m.X/12]
        V=[identity]+[nil]*3
        flow=[identity]+[nil]*4
        for p in range(1,5):
            V=[b*(V[j].deriv()+product(G,V,j))/p for j in range(5-p)]
            for j,z in enumerate(V):flow[j+p]+=z
        ym=[identity]+[nil]*4
        ref=[identity]+[nil]*4
        dd=[D[0]]+[nil]*4
        for j in range(1,5):
            ym=mul(ym,y)
            for k in range(j,5):
                ref[k]+=ym[k]*M[j]
                if j<4:dd[k]+=ym[k]*D[j]
        req(flow==ref,'direct s-time transport through order four')
        W=[2*bb*m.X,2*bb*d*m.X-2*b3*m.A,
           -2*b3*b*m.F3-2*b3*d*m.F4+(5*bb*d*d/6+2*b3*e/3)*m.X]
        req([-2*b*(G[j]+dd[j]) for j in range(1,4)]==W,'invariant matrix')
    print('PASS direct s-time flow and invariant, three Laurent velocities')

def at(f,t):
    a=rat(t)
    s=ZERO
    for v in reversed(f.a):s=s*a+v
    return tm.widen(s,tm.updiv((a**tm.N).mag()*f.rad,ONE))

def exact_in(v,r):
    req(v.lo*r.denominator<=r.numerator*ONE<=v.hi*r.denominator,'Taylor model value')

def sample():
    rng=Random(28545)
    for i in range(72):
        tm.N=rng.randrange(6,19)
        def generator():
            a=[I(3*ONE//4,5*ONE//4)]
            r=[R(rng.randint(3,5),4)]
            for j in range(1,tm.N):
                p,q=sorted([rng.randint(-40,40),rng.randint(-40,40)])
                a.append(I(p*ONE//(256<<j),q*ONE//(256<<j)))
                r.append(R(rng.randint(p,q),256<<j))
            r.append(R(rng.randint(-8,8),512))
            return tm.TM(a,ONE//64),r
        x,X=generator()
        y,Y=generator()
        inv=x.inverse()
        sq=x.root()
        lg=x.logarithm()
        z=x*y
        for t in (R(0),R(1,17),R(2,3),R(1)):
            xv=sum(v*t**j for j,v in enumerate(X))
            yv=sum(v*t**j for j,v in enumerate(Y))
            exact_in(at(x,t),xv)
            exact_in(at(z,t),xv*yv)
            exact_in(at(inv,t),1/xv)
            v=at(sq,t)
            req(v.lo>0,'positive root')
            exact_in(v*v,xv)
            log=tm.logpos(rat(xv))
            w=at(lg,t)
            req(log.lo<=w.hi and log.hi>=w.lo,'logarithm')
    print('PASS 288 random rational samples each for product, inverse, root and log')
    for tm.N in (9,13,18,25):
        t=tm.TM.coordinate(ZERO,UNIT)
        A=[[(1,tm.make(7)/3)],[(1,14/(3-t))]]
        x,y=tm.linear(A,[UNIT,UNIT],[0,0],rat(R(1,7)))
        for j in range(tm.N):
            exact_in(x.a[j],R(1,3**j))
            exact_in(y.a[j],R(j+1,3**j))
        for i in range(34):
            a=R(i,33)
            v=3/(3-a)
            exact_in(at(x,a),v)
            exact_in(at(y,a),v*v)
        # An inhomogeneous test for y(t)=t^N*(1+t).
        z=tm.linear([[]],[ZERO],[7*(tm.N*t**(tm.N-1)+(tm.N+1)*t**tm.N)],rat(R(1,7)))[0]
        exact_in(z.end(),R(2))
        exact_in(z.integral(),R(1,tm.N+1)+R(1,tm.N+2))
    print('PASS time-dependent 2D system, inhomogeneous integrals, four orders')

if __name__=='__main__':
    exact()
    sample()
