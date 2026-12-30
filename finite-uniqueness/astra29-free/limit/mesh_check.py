"""Finite-size checks only, not a proof. Uses stored trial minimizers.

Computes each path from its seller costs, probabilities and E(v); the
interpolated crossing does not use the formula for the local J expansion.
The finite deletion fees hold the reference seller fixed. See ROUNDING.
"""
from decimal import Decimal as D, getcontext
from csv import DictReader
from pathlib import Path
from math import comb, prod

getcontext().prec=62
getcontext().Emin=-9999999
getcontext().Emax=9999999
root=Path(__file__).resolve().parents[1]/'results'
zero=D(0)
one=D(1)
r0=D('.067872505213009756855069415207824671076978859713')
Q0=D('.640360740213101129085999472718101953174644648682')
K0=D('4.037878172045274322786552878846086253120685294773')
chi=D('-.43871067997428303215416041')
delta=D('-1.50229380624887879688514')
tau=D('.34264424962156605656989')
tau1=D('.67895730839065909033522')
alpha=D('-1.11091770084254005764708')
beta=D('.31790891561003497132248')
target=[D(v) for v in ('.188073182050114455897585','.558414306379285524939700',
                        '.142476965106185787046074')]+[delta]+[alpha+n*n*beta for n in (1,2,3)]
constants=[[D(x) for x in v] for v in [
    ('.01830166410116207829556','.03225616739267909614552','.06705761882119020428313'),
    ('.02564817149665044786075','.03225616739267909614552','.08010620673171983384550')]]

def from_pair(w):
    return sum(D.from_float(float.fromhex(z)) for z in w.split(','))

def crossing(g,n,m):
    k=tau*m+1-D(n)/2+tau1
    l=int(k)-4
    col=[g(i+n)-g(i) for i in range(l,l+10)]
    a=[]
    while col:
        a.append(col[0])
        col=[(y-x)/len(a) for x,y in zip(col,col[1:])]
    def fun(s):
        y=zero
        for j in reversed(range(len(a))):
            y=a[j]+(s-l-j)*y
        return y
    x,y=k-1,k+1
    if not fun(x)<0<fun(y):raise ValueError('missing sign at a bracket')
    for i in range(130):
        mid=(x+y)/2
        if fun(mid)<0:x=mid
        else:y=mid
    return ((x+y)/2-k)*m

def direct_gain(q,a,N=8):
    # Forward moment sum at the test point. Geometric tail omitted (diagnostic).
    table=[[comb(n,i) for i in range(n+1)] for n in range(N+1)]
    u=[zero]*(N+1)
    G=zero
    for i in range(len(a)-1,0,-1):
        t=a[i]
        G+=t*(1+u[1])
        z=t/q[i]
        j=[zero]*(N+1)
        for l in reversed(range(N)):j[l]=u[l+1]+z*j[l+1]
        x=[t**l for l in range(N+1)]
        y=[v*(1-t)**l for l,v in enumerate(u)]
        u=[sum(c*(x[n-l]*y[l]+z*x[n]*j[l]*(-1)**l) for l,c in enumerate(row))
           for n,row in enumerate(table)]
        u[0]+=t/q[i-1]
    return G

def check(m,r,a,K):
    a=[zero]+a
    q=[r]
    S=[one]
    for u in a[1:]:
        q.append(q[-1]+u)
        S.append(S[-1]*(1-u))
    c=[zero]+[1-x/(1+r) for x in S[1:]]
    f=[S[-1]]+[S[-1]*u/x for u,x in zip(a[1:],S[1:])]
    rho=[x/(1-x) for x in a]
    F=[zero]
    cost=[zero]
    for p,t in zip(f,c):
        F.append(F[-1]+p)
        cost.append(cost[-1]+p*t)
    M=cost[-1]
    def follow(seq):
        v,w=one,one
        for i in seq:
            h=v-c[i]
            v=c[i]-rho[i]*h
            w=w*f[i]*h/(v*F[i]-cost[i])
        return v,w
    A=[m]+list(range(m-2,0,-1))
    B=[m-1]+list(range(m-3,0,-1))
    Z=([m-2]+list(range(m-4,0,-1)) if m%2 else A[:1]+A[2:])
    uA,wA=follow(A)
    uP,wP=follow(A[:-1])
    uB,wB=follow(B)
    uZ,wZ=follow(Z)
    zA={}
    def fun(l):
        if l in zA:return zA[l]
        v,w=follow(i for i in A if i!=l)
        d=c[m-2 if m%2 else m-3]
        for i in range(m-3,0,-1):
            if i!=l:d=c[i]-rho[i]*(d-c[i])
        zA[l]=w*uA/(wA*m**3*rho[l]*d)
        return zA[l]
    phase=[crossing(fun,n,m) for n in (1,2,3)]
    out=[m*(m*(r-r0)-D('.144987669249945966101925')),
         m*(m*(q[-1]-Q0)+D('.343817157109816823234017')),
         m*(m*(K-K0)-D('3.569646116271552692309182')),
         prod((m*x)**3/t for x,t in zip(a[1:],q)).ln()-chi*m]+phase
    # Use exact gap identities (L5), to avoid subtracting two values whose
    # first several thousand digits agree. Evaluate differences of the score
    # by divided differences of its rational expression on each interval.
    d0=prod(rho[1:])*(1-c[m-1])/rho[m]
    d1=d0/(rho[m-1] if m%2 else 1)
    dB=d0/(a[m-1] if m%2 else rho[m-2])
    dP=d0/(rho[1]*(1 if m%2 else rho[m-1]))
    uD,_=follow(B[:-1] if m%2 else [m-2]+list(range(m-4,1,-1)))
    L=direct_gain(q,a)*S[-1]/(1+r)
    g=lambda v:f[1]*(v-c[1])
    E=lambda v:f[0]*v+g(v)
    child=lambda v:c[1]-rho[1]*(v-c[1])
    np=(K*g(uD)-M-M*g(uD)/(f[0]*child(uD)))/E(uD)
    slope=K*f[1]-M*f[1]*c[1]/(f[0]*child(uP)*child(uD))-F[2]*np
    e1=M*wA*d1/(uB if m%2==0 else uZ)/L
    e2=M*(wA*(d1 if m%2 else d0+dB)+wB*dB)/uZ/L
    extra=wP*E(uP)*g(uD)/E(uD)/(f[0]*uB) if m%2 else 0
    deriv=wP*dP*(f[1]-F[2]*g(uD)/E(uD))
    e3=(M*(wB+extra)*dB/uZ+wP*dP*slope)/(L-deriv)
    fees=[e/(1+K)/(1+K+e)*D(m)**(3*m-p)*(-m*chi).exp()
          for e,p in zip((e1,e2,e3),(4+m%2,7,8-m%2))]
    return out,fees

if __name__=='__main__':
    with open(root/'accurate.tsv') as f:
        values={int(row['k'])-1:D(row['K_lo']) for row in DictReader(f,delimiter='\t')}
    print('Decimal diagnostics only. Interpolated crossings use ten grid samples.')
    print('m   scaled R2 Q2 K2 Delta and phase2(n=1,2,3)   prefactors j=1,2,3')
    shown=0
    with open(root/'accurate-centers.txt') as f:
        for line in f:
            u,*xs=line.split()
            m=int(u)
            if m<199:continue
            x=[from_pair(t) for t in xs]
            out,fees=check(m,x[0],x[1:],values[m])
            print(m,*[f'{v:.9f}' for v in out+fees],flush=True)
            if any(abs(a-b)*m>1000 for a,b in zip(out,target)):raise ValueError('phase check')
            if any(abs(x/y-1)*m>100 for x,y in zip(fees,constants[m%2])):raise ValueError('fee check')
            shown+=1
    for p in (0,1):print('limit parity',p,*[f'{v:.9f}' for v in target+constants[p]])
    if shown!=11:raise ValueError('finite coverage')
    print('PASS finite numerical checks only, rows',shown)
