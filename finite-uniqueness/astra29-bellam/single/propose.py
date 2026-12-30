"""Generate polynomial guesses by collocation. Only the integer checks in verify.py
are needed to verify any specific guess. Decimal linear solves are not trusted."""
from decimal import Decimal as D, getcontext
from pathlib import Path
import sys,json
getcontext().prec=110
ZERO=D(0)
ONE=D(1)
def grid(n):
    return [D(i*i)/(i*i+(n-i)*(n-i)) for i in range(n+1)]
def solve(M,Y):
    a=[x+y for x,y in zip(M,Y)]
    n=len(a)
    for k in range(n):
        j=max(range(k,n),key=lambda i:abs(a[i][k]))
        a[j],a[k]=a[k],a[j]
        pivot=a[k][k]
        a[k]=[x/pivot for x in a[k]]
        for j in range(n):
            if j==k:continue
            fac=a[j][k]
            for h in range(k+1,len(a[j])):
                a[j][h]-=fac*a[k][h]
    return [row[n:] for row in a]
def powers(t,n):
    v=[ONE]
    for _ in range(n):v.append(v[-1]*t)
    return v
def poly(row,t):
    f=ZERO
    for x in row[::-1]:f=t*f+x
    return f
def value(y,n,eps):
    p=y/7
    K=D('4.04')+D('3.56')*p
    A=D('.573')-D('.453')*p
    r=D('.068')+D('.151')*p
    Q=r+A
    g=[]
    for v in grid(n-1):
        t=v*(1-p)
        q=r+A*t*(17+22*t-7*t*t)/32
        w=A*(17+22*(2*t+p)-7*(3*t*(t+p)+p*p))/32
        a=p*w;Z=q+a
        Y=Q-Z;z=Z-a*Y
        u=powers(t,n);j=powers(t+p,n)
        du=[(j[l]-u[l])/p if p else l*u[l-1] for l in range(1,n+1)]
        g.append((t,u,du,w,q,a,Z,Y,z))
    def block(initial,slope):
        M=[];rhs=[]
        for t,u,du,w,q,a,Z,Y,z in g:
            factor,force=slope(t,w,q,a,Z,Y,z)
            M.append([v-factor*b for v,b in zip(du,u[1:])])
            rhs.append([x+factor*y for x,y in zip(force,initial)])
        mat=solve(M,rhs)
        return [[x]+[line[j] for line in mat] for j,x in enumerate(initial)]
    P=block([ONE],lambda t,w,q,a,Z,Y,z:(-w,[ZERO]))[0]
    C=(1+r)/sum(P)
    ep,ec,ev,ed,eu,es=map(D,eps)
    V=block([C-1-Q+ec],lambda t,w,q,a,Z,Y,z:(-w,[w*Z*K+ev]))[0]
    H=block([ZERO],lambda t,w,q,a,Z,Y,z:(w*(-2+a+a*a*Y/z),[2*w*a*Z*poly(V,t)/(z**3)+ed]))[0]
    U=block([C-1-Q-ec],lambda t,w,q,a,Z,Y,z:(-w,[w*Z*K-w*(1-a)*(q+a/2)*poly(H,t)-eu]))[0]
    S=block([ZERO],lambda t,w,q,a,Z,Y,z:(ZERO,[w*Y/Z*(poly(U,t)/q-a*poly(H,t)/2)-es]))[0]
    return [P,V,H,U,S]
def create(n=18,m=6,e=None):
    if e is None:e=['.00000002','.00000025','.0000005','.0001','.000002','.00001']
    gridY=grid(m)
    rows=[]
    for y in gridY:
        z=value(y,n,e)
        rows.append(sum(z,[]))
    mat=solve([powers(y,m) for y in gridY],rows)
    scale=10**12
    def coef(i):return [int((row[i]*scale).to_integral_value()) for row in mat]
    return dict(n=n,m=m,scale=scale,eps=e,coeff={name:[coef(k*(n+1)+i) for i in range(n+1)]
                         for k,name in enumerate('PVDUS')})
if __name__=='__main__':
    data=create(*map(int,sys.argv[2:]))
    Path(sys.argv[1]).write_text(json.dumps(data,separators=(',',':'))+'\n')
