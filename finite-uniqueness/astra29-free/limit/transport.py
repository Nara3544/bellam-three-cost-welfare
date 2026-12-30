"""Validated construction of b_1,b_2, R,T,kappa through second order.
See TRANSPORT, ROUNDING.  No third-party packages or stored certificates.
"""
import argparse
from time import monotonic
from limit import (I, ZERO, UNIT, ONE, req, rat, rng, inter, mid, endpoints,
                   Profile, display, exp, sqrt)
from deletion_cost import Cost
from motion import (N,GAIN,PROD,V,B,X,X2,TABLE,at,act,transpose,negate,combine,eval3,add)
import tmodel as tm
from tmodel import make, base, TM, linear

ZERO_VEC=[ZERO]*N
ID=[[int(i==j)*UNIT for j in range(N)] for i in range(N)]

def dot(x,y):
    return sum((a*b for a,b in zip(x,y)),ZERO)

def mv(a,y):return [dot(b,y) for b in a]
def vm(y,a):return mv(zip(*a),y)
def vec(x,c):return [t*c for t in x]
def ends(y):return [t.end() for t in y]
def starts(y):return [base(t) for t in y]
def overlaps(a,b):return a.lo<=b.hi and b.lo<=a.hi

def det(a):
    b,c,d=a
    return sum((b[i]*(c[(i+1)%3]*d[(i+2)%3]-c[(i+2)%3]*d[(i+1)%3])
                for i in range(3)),ZERO)

def solve3(rows,rhs):
    # Transposed input: one list for each unknown.
    dd=det(rows)
    req(dd.hi<0 or dd.lo>0,'endpoint Jacobian')
    return [det(rows[:i]+[rhs]+rows[i+1:])/dd for i in range(3)]

def integral(terms):
    return sum((t.integral()*w for w,t in terms),ZERO)

def root(p):
    q=rng('.2174527','.2174529')
    req(p.grad(I(q.lo))[0].hi<0<p.grad(I(q.hi))[0].lo,'critical q')
    for _ in range(8):
        c=mid(q)
        d=p.grad(q)[1]
        req(d.lo>0,'simple root')
        q=inter(q,c-p.grad(c)[0]/d)
    return q


class Cell:
    def __init__(self,a,z,idx,info,point=False):
        self.a=a
        self.w=z-a
        self.idx=idx
        self.info=info
        self.point=point
        self.q=TM.coordinate(a,self.w)
        self.m={k:at(v,self.q) for k,v in TABLE.items()}
        self.B=self.m['B']
        self.left=negate(self.B)
        self.right=transpose(self.B)
        self.Y=[]
        self.U=[]
        self.G=[self.B]
        self.c=info.c

    def identity(self,init):
        # P' = P B, initial data identity at r.
        self.P=[linear(self.right,row,[0]*N,self.w) for row in init]
        return [ends(r) for r in self.P]

    def forcing(self,n,u):
        if not n:return [0]*N,[0]*N,u
        self.fy=add(*[act(self.G[k],self.Y[n-k]) for k in range(1,n+1)])
        self.fu=add(*[act(transpose(self.G[k]),self.U[n-k]) for k in range(1,n+1)])
        v=ends(linear(self.right,u,self.fu,self.w))
        f=[sum((p*f for p,f in zip(row,self.fy) if p.mag() and f.mag()),
               make(0)).integral()*self.w for row in self.P]
        return self.fy,self.fu,(f,v)

    def step(self,n,y,u):
        if not n:fy=fu=[0]*N
        else:fy,fu=self.fy,self.fu
        self.Y.append(linear(self.left,y,[-v for v in fy],self.w))
        self.U.append(linear(self.right,u,fu,self.w))
        return ends(self.Y[-1]),ends(self.U[-1])

    def term(self,key,d=0):
        return sum((eval3(self.U[i],self.m[key],self.Y[d-i]) for i in range(d+1)),
                   make(0))

    def first(self):
        self.X0=x=self.term('X')
        dx=self.term('dX')
        ddx=self.term('ddX')
        self.b=b=(x.inverse()*(self.c[0]/2)).root()
        self.db=-b*dx/(2*x)
        self.ddb=b*(3*(dx/x)**2/4-ddx/(2*x))
        self.G.append(combine((self.m['X'],b)))

    def J1(self):
        b,db,ddb=self.b,self.db,self.ddb
        self.X1=xc=self.term('X',1)
        self.A0=a=self.term('A')
        self.j1=2*b*b*xc+db*self.c[0]-2*(b**3)*a
        # d(U_1 X Y_0 + U_0 X Y_1) has no forcing term: [bX,X]=0.
        self.dj1=(4*b*db*xc+2*b*b*self.term('dX',1)+ddb*self.c[0]
                  -6*b*b*db*a-2*(b**3)*self.term('dA'))

    def second(self):
        b=self.b
        self.v1=(-self.j1+self.c[1])/(2*self.c[0])
        self.b1=self.v1*b
        self.db1=self.v1*self.db-b*self.dj1/(2*self.c[0])
        self.G.append(combine((self.m['X'],self.b1),(self.m['X2'],b*b)))

    def J2(self):
        b,d,e,t,f=self.b,self.db,self.ddb,self.b1,self.db1
        x=self.X0
        self.j2=(2*b*b*self.term('X',2)+(4*b*t+2*b*b*d)*self.X1
            +(2*t*t+4*b*t*d+2*b*b*f)*x-6*b*b*t*self.A0
            -2*b**3*self.term('A',1)-2*b**4*self.term('F3')-2*b**3*d*self.term('F4')
            +(5*b*b*d*d/6+2*b**3*e/3)*x)

    def third(self):
        self.v2=(-self.j2+self.c[2])/(2*self.c[0])
        self.b2=self.b*self.v2

    def inhomogeneous(self,n):
        # For a pointwise jet. The initial data come from solved cells.
        self.fy=add(*[act(self.G[k],self.Y[n-k]) for k in range(1,n+1)])
        self.fu=add(*[act(transpose(self.G[k]),self.U[n-k]) for k in range(1,n+1)])


def boundary_data(q,Y,U,b,db,t):
    """Y and U are coefficient lists evaluated at fixed q."""
    M=at(B,q)
    D=at(B.deriv(),q)
    Z=at(X,q)
    return dict(q=q,Y=Y,U=U,b=b,db=db,t=t,M=M,D=D,X=Z)

def shift_vec(side,k,n,r1,r2):
    # Contributions from moving the argument. The n-th coefficient
    # at the fixed endpoint is NOT included.
    M,D,X=side['M'],side['D'],side['X']
    z=side[k]
    if k=='Y':
        M,D,X=negate(M),negate(D),negate(X)
    else:
        M,D,X=transpose(M),transpose(D),transpose(X)
    g0=act(M,z[0])
    if n==1:return vec(g0,r1)
    h0=add(act(D,z[0]),act(M,g0))
    g1=add(act(M,z[1]),vec(act(X,z[0]),side['b']))
    return add(vec(g0,r2),vec(h0,r1*r1/2),vec(g1,r1))


def at_end(side,n,steps):
    # Coefficients of G(q(h),h).
    q=side['q']
    b=side['b']
    M,D,Z=side['M'],side['D'],side['X']
    x=steps[1]
    z=[M,combine((D,x),(Z,b))]
    if n==2:
        z.append(combine((D,steps[2]),(at(B.deriv().deriv(),q),x*x/2),
                         (Z,side['t']+side['db']*x),(at(X.deriv(),q),b*x),
                         (at(X2,q),b*b)))
    return z

def product(a,b,n):
    return sum((a[j]*b[n-j] for j in range(n+1)),ZERO)

def chain(u,G,y,k):
    return sum((eval3(u[i],G[j],y[k-i-j])
        for i in range(k+1) for j in range(k+1-i)),ZERO)

def adjoint(R,T,K,Y,n):
    p=[v[PROD] for v in Y]
    m0=[v[0] for v in Y]
    u=ZERO_VEC.copy()
    u[0]=product(R,p,n)-T[n]
    u[GAIN]=-K[n]
    u[PROD]=product(R,m0,n)
    return u

def bc_speed(side,c,step,n):
    b=side['b']
    if n==1:return c[0]/(2*b)
    return c[1]/(2*b)-c[0]*(side['t']+side['db']*step[1])/(2*b*b)



class Flow:
    def __init__(self,k,par=None,fast=False):
        self.start=monotonic()
        if par is None:par=endpoints()
        p=Cost(par)
        self.profile=p
        self.R,self.T,self.K=([a] for a in par)
        self.qc=root(p)
        if fast:
            # Previously certified by limit/deletion_cost.py; only used in
            # optional smoke tests. The default recomputes Z from scratch.
            self.Z=rng('1.059489710880311662048670','1.059489710880311662048671')
        else:self.Z=p.integrate(p.r,p.Q,512)
        self.c=[p.K*self.Z**2]
        split=[p.r,rat('.125'),self.qc,rat('.375'),p.Q]
        self.cells=[]
        self.crit=2*k
        for a,b in zip(split,split[1:]):
            for j in range(k):
                x=a+(b-a)*j/k
                z=a+(b-a)*(j+1)/k
                self.cells.append(Cell(x,z,len(self.cells),self))
        P=ID
        for cell in self.cells:P=cell.identity(P)
        self.P=P
        self.log('fundamental matrix')
        self.ys=[]
        self.us=[]
        self.yt=[]
        self.ut=[]

    def log(self,s):
        print(s,'time',round(monotonic()-self.start,2),flush=True)

    def run(self,n,y,u):
        self.ys.append(y)
        self.us.append(u)
        for cell in self.cells:
            y,u=cell.step(n,y,u)
        self.yt.append(y)
        self.ut.append(u)
        self.log('solved Y,U order '+str(n))

    def both_ends(self):
        def data(q,y,u,cell,ev):
            return boundary_data(q,y,u,ev(cell.b),ev(cell.db),
                             ev(cell.b1) if hasattr(cell,'b1') else ZERO)
        self.lo=data(self.R[0],self.ys,self.us,self.cells[0],base)
        self.hi=data(self.T[0],self.yt,self.ut,self.cells[-1],lambda t:t.end())

    def initial(self):
        r,Q,K=self.R[0],self.T[0],self.K[0]
        p=self.profile
        y=mv(self.P,V)
        u=adjoint([1+r],[1+Q],[K],[y],0)
        self.run(0,y,u)
        for s,v in zip(self.yt[0],V):req(overlaps(s,v),'terminal #0')
        for s,v in zip((y[0],y[GAIN],y[PROD]),(p.hg,p.U,exp(Q-r))):
            req(overlaps(s,v),'continuum identities')
        for cell in self.cells:cell.first()
        self.both_ends()
        req(overlaps(self.lo['b'],self.Z/sqrt(p.jet(r,1)[0])),'left b')
        req(overlaps(self.hi['b'],self.Z/sqrt(p.jet(Q,1)[0])),'right b')
        length=integral((c.w,1/c.b) for c in self.cells)
        req(overlaps(length,UNIT),'normalization')
        print('zeroth length',display(length,30))
        self.log('base checked')

    def solve_ends(self,n):
        self.both_ends()
        u=ZERO_VEC
        amount=ZERO_VEC
        for cell in self.cells:
            _,_,(f,u)=cell.forcing(n,u)
            amount=add(amount,f)
        self.log('endpoint sources #'+str(n))
        def data(r,Q,k):
            dr=self.R+[r];dt=self.T+[Q];dk=self.K+[k]
            R=[dr[0]+1]+dr[1:]
            T=[dt[0]+1]+dt[1:]
            def evaluate(side,name,shift):
                return [side[name][0]]+[add(side[name][j],shift_vec(side,name,j,shift[1],ZERO))
                    for j in range(1,n)]
            def move(side,name,shift):
                return shift_vec(side,name,n,shift[1],shift[2] if n==2 else ZERO)
            yT=vec(move(self.hi,'Y',dt),-1)
            yR=add(mv(self.P,yT),amount)
            rY=evaluate(self.lo,'Y',dr)+[add(yR,move(self.lo,'Y',dr))]
            rU=evaluate(self.lo,'U',dr)+[adjoint(R,T,dk,rY,n)]
            uR=add(rU[-1],vec(move(self.lo,'U',dr),-1))
            uT=add(vm(uR,self.P),u)
            qU=evaluate(self.hi,'U',dt)+[add(uT,move(self.hi,'U',dt))]
            qY=[V]+[ZERO_VEC]*n
            p=[z[PROD] for z in rY];Y0=[z[0] for z in rY];g=[z[GAIN] for z in rY]
            d=[z[0] for z in rU]
            value=T[n]+product(d,Y0,n)-product(dk,g,n)
            left=product(p,Y0,n)-chain(rU,at_end(self.lo,n,dr),rY,n)-bc_speed(self.lo,self.c,dr,n)
            right=-Y0[n]+chain(qU,at_end(self.hi,n,dt),qY,n)+bc_speed(self.hi,self.c,dt,n)
            return [value,left,right],yR,uR,yT,uT
        E=data(ZERO,ZERO,ZERO)[0]
        jac=[add(data(*row[:3])[0],vec(E,-1)) for row in ID[:3]]
        x=solve3(jac,vec(E,-1))
        r,q,k=x
        for name,z in zip(['R','T','K'],x):print(name,n,display(z,24))
        err,y,u,yt,ut=data(r,q,k)
        self.R.append(r);self.T.append(q);self.K.append(k)
        req(all(overlaps(t,ZERO) for t in err),'endpoint residual')
        self.run(n,y,u)
        req(all(overlaps(z,t) for z,t in zip(yt+ut,self.yt[n]+self.ut[n])),'terminal replay')
        if n==1:
            req(overlaps(k,self.c[0]/(2*self.profile.U)),'odds first coefficient')

    def boundary_length(self,end,steps,n):
        b=end['b']
        if n==1:return steps[1]/b
        return steps[2]/b-(steps[1]*end['t']+steps[1]**2*end['db']/2)/(b*b)

    def speeds(self,n):
        self.both_ends()
        d=self.boundary_length(self.hi,self.T,n)-self.boundary_length(self.lo,self.R,n)
        if n==1:
            for cell in self.cells:cell.J1()
            avg=integral((c.w,c.j1/c.b) for c in self.cells)
        else:
            for cell in self.cells:cell.J2()
            avg=integral((c.w,c.j2/c.b) for c in self.cells)
            d+=integral((c.w,c.v1**2/c.b) for c in self.cells)
        coeff=avg+2*self.c[0]*d
        self.c.append(coeff)
        print('constant',n,display(coeff,24))
        for cell in self.cells:
            if n==1:cell.second()
            else:cell.third()
        def integrand(c):
            return (-c.v1 if n==1 else c.v1*c.v1-c.v2)/c.b
        null=integral((c.w,integrand(c)) for c in self.cells)
        null+=self.boundary_length(self.hi,self.T,n)-self.boundary_length(self.lo,self.R,n)
        req(overlaps(null,ZERO),'normalized speed')
        print('integrated defect',n,display(null,25))
        self.log('speed #'+str(n))

    def solve(self):
        self.initial()
        for n in (1,2):
            self.solve_ends(n)
            self.speeds(n)
        return self

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--cells',type=int,default=24)
    ap.add_argument('--order',type=int,default=16)
    ap.add_argument('--smoke',action='store_true')
    args=ap.parse_args()
    tm.N=args.order
    o=Flow(args.cells,fast=args.smoke).solve()
    print('PASS endpoint equations and length checks')

