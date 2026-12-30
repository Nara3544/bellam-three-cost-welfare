"""Interval certificates of the boundary between two deletion choices
and of the absolute prefactor in ONE-LESS. See TRANSPORT and ROUNDING.
"""
from limit import req, rat, display, exp, ONE, ZERO, UNIT, rng
from rarity import logpos
import tmodel as tm
from tmodel import make, base
from transport import Flow, integral, overlaps
import argparse


def H(x):return [make(x),make(0),make(0)]
def add(*args):return [sum(t,make(0)) for t in zip(*args)]
def neg(a):return [-x for x in a]
def shift(a):return [make(0)]+a[:2]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
    return [sum((a[j]*b[k-j] for j in range(k+1)),make(0)) for k in range(3)]
def div(a,b):
    y=[]
    d=1/b[0]
    for k in range(3):
        y.append((a[k]-sum((y[j]*b[k-j] for j in range(k)),make(0)))*d)
    return y

def coefficient(c):
    """J_l as a local function of q_(l-1). Power series in h through h^2.
    Local variable q varies on a Taylor panel. Lengths are divided by h.
    """
    b,d,e,t,f=c.b,c.db,c.ddb,c.b1,c.db1
    def length(j):
        return [b,t+(2*j+1)*b*d/2,
                c.b2+(2*j+1)*(t*d+b*f)/2+(3*j*j+3*j+1)*b*(d*d+b*e)/6]
    A={j:length(j) for j in range(-3,4)}
    q=H(c.q)
    one=H(1)
    # lambda=e_l/h, where e_l=a_(l+1)*(1-e_(l+1)).
    ell=A[3]
    for j in (2,1):
        ell=mul(A[j],sub(one,shift(ell)))
    Q=add(q,shift(A[0]))
    factor=mul(sub(one,shift(A[0])),sub(Q,shift(shift(mul(A[0],ell)))))
    res=div(factor,mul(mul(A[0],A[0]),ell))
    delta=ell
    for k in range(1,4):
        ell=mul(A[1-k],sub(one,shift(ell)))
        Q=sub(Q,shift(A[1-k]))
        t=shift(shift(A[-k]))
        r1=add(one,div(delta,ell))
        r2=sub(one,div(mul(t,delta),sub(Q,mul(t,ell))))
        res=mul(res,div(r1,r2))
        delta=neg(shift(mul(A[-k],delta)))
    return res


def position(o,full):
    c=o.cells[o.crit]
    req(c.a.lo==o.qc.lo and c.a.hi==o.qc.hi,'critical interval start')
    a,b,d=coefficient(c)
    w=c.w
    j00=base(a)
    j01=a.a[1]/w
    j02=a.a[2]*2/(w*w)
    j03=a.a[3]*6/(w**3)
    j11=b.a[1]/w
    j12=b.a[2]*2/(w*w)
    j21=d.a[1]/w
    speed=base(c.b)
    dspeed=base(c.db)
    req(overlaps(j00,2*o.qc/speed**3) and overlaps(j01,ZERO) and j02.lo>0,'local minimum')
    qa=-j11/j02
    qb=-(j21+qa*j12+qa*qa*j03/2)/j02
    qn=-(speed*speed*j03/j02+3*speed*dspeed)/24
    first=integral((z.w,-z.v1/z.b) for z in o.cells[:o.crit])
    second=integral((z.w,(z.v1**2-z.v2)/z.b) for z in o.cells[:o.crit])
    t0=integral((z.w,1/z.b) for z in o.cells[:o.crit])
    t1=first+qa/speed-o.boundary_length(o.lo,o.R,1)
    t20=(second+qb/speed-(qa*base(c.b1)+qa**2*dspeed/2)/(speed*speed)
                     -o.boundary_length(o.lo,o.R,2))
    t22=qn/speed
    items=[('J0',j00),('J0 derivative',j01),('J0 second',j02),('J0 third',j03),
           ('J1 derivative',j11),('J1 second',j12),('J2 derivative',j21),
           ('qa',qa),('qb0',qb),('qb2',qn),
           ('tau',t0),('tau1',t1),('tau20',t20),('tau22',t22)]
    for name,z in items:
        print(name,display(z,23))
        if full and name.startswith('tau'):req(z.hi-z.lo<ONE//10**15,'rounding width')
    req(t22.lo>0 or t22.hi<0,'nonzero quadratic term')
    # Exhaust low positive integers until the expression has the sign of t22.
    for n in range(1,201):
        y=t20+n*n*t22
        print('second phase for n',n,display(y,20))
        req(y.lo>0 or y.hi<0,'nonzero boundary displacement')
        if t22.lo>0 and y.lo>0 or t22.hi<0 and y.hi<0:break
    else:raise ArithmeticError('sign not reached')
    return t0,t1,t20,t22


def prefactors(o,full):
    p=o.profile
    def g0(b,q):return 3*logpos(b)-logpos(q)
    l=o.lo['b'];r=o.hi['b']
    C=p.d+p.S
    D=(p.S+p.d*p.hg+p.U)/(C*p.hg)
    L=p.d/C/((p.K+1)*(p.r/(1+p.r))*D)
    vs=integral((z.w,(3-3*z.b.logarithm()+z.q.logarithm())*z.v1/z.b)
                 for z in o.cells)
    d=(g0(r,p.Q)*o.T[1]/r-g0(l,p.r)*o.R[1]/l
               +(logpos(p.Q)-logpos(p.r))/2+vs)
    ef=exp(d/32)**32
    lead=L*p.r*ef/(C*p.hg*l*r**3)
    data=[('Delta log',d),('exp Delta',ef),('one less even',lead),
          ('one less odd',lead/r),('two less both',lead*p.Q/r**3),
          ('three less odd',lead*(p.Q/r**3+p.r/l**3)),
          ('three less even',lead*p.r/(r*l**3))]
    for name,z in data:
        print(name,display(z,23))
        if full:req(z.hi-z.lo<ONE//10**15,'prefactor width')
    return d,lead,lead/r


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--smoke',action='store_true')
    parser.add_argument('--cells',type=int,default=32)
    parser.add_argument('--order',type=int,default=21)
    a=parser.parse_args()
    tm.N=a.order
    req(tm.N>=6 and a.cells>=1,'resolution')
    o=Flow(a.cells,fast=a.smoke).solve()
    print('local models',a.cells*4,'order',a.order)
    position(o,not a.smoke)
    prefactors(o,not a.smoke)
    print('PASS deletion phases and prefactors' if not a.smoke else 'PASS smoke check only')

