"""Fixed-size elimination for the rigorous lower quadratic form.
All inputs and outputs are rational. Supply an upper bound for log(Q/r).
"""
from fractions import Fraction as R
if __package__:
    from .normal import dot, sym
else:
    from normal import dot, sym


def rank(X,x,y,c):
    for i,u in enumerate(x):
        for j,v in enumerate(y):
            X[i][j]+=c*u*v


def identity(n):
    return [[R(i==j) for j in range(n)] for i in range(n)]


def lift(X,rows):
    Y=sym(len(rows[0]))
    for i,x in enumerate(rows):
        for j,y in enumerate(rows):
            rank(Y,x,y,X[i][j])
    return Y


def sub(x,y):
    return [s-t for s,t in zip(x,y)]


def scale(a,x):
    return [a*s for s in x]


def plus(X,x,y,c):
    rank(X,x,y,c)
    rank(X,y,x,c)


def lose(q,a,d,cap):
    v=a/(q+a)
    # log(1+a/q) >= 2a/(2q+a)
    u=2*a/(2*q+a)
    Z=q+a
    k=R(11,2)*d*v**2*(cap/u-1)
    return k*(1+R(3,16)/Z)**2,k


def energy(N,cap,rho,xi,v):
    eps=rho+xi
    z=[]
    for i,a in enumerate(N['a']):
        w=(1-a)*v[i]
        y=a*eps/N['q'][i]
        z.append((w-y,y))
        eps+=w
    rr,re,ee=N['A']
    out=rr*rho*rho+2*re*rho*eps+ee*eps*eps
    l=s=0
    for i,a in enumerate(N['a']):
        D,Rr,Re,B,P=N['stages'][i]
        x,y=z[i]
        h,e,f=D
        u,w=lose(N['q'][i],a,N['d'],cap)
        out+=(h-u)*x*x+2*e*x*y+(f-w)*y*y
        out+=2*a*(rho*dot(Rr,z[i])+eps*dot(Re,z[i])+N['K']*l*dot(P,z[i]))
        s+=a*dot(B,z[i])
        l+=a*v[i]
    return out+N['C']*((1+N['H'])*l*l+2*l*s)


def pivot(X):
    v=X[-1][-1]
    if v<=0:raise ValueError("nonpositive pivot")
    return [[a-X[i][-1]*X[-1][j]/v for j,a in enumerate(x[:-1])] for i,x in enumerate(X[:-1])],v


def steps(N,cap,margin=0):
    """Zeros have been absorbed in a free initial segment.
    Output is the sequence of leading pivots for eta_1,...,eta_(m-1)
    followed by L,eps,rho, in that order.
    """
    piv=[]
    for i,a in enumerate(N['a']):
        z=N['q'][i]
        h=a/(1-a)
        if not i:
            r,e,L,l,w=identity(5)
            t=sub(w,scale(1/h,l))
            prev=scale(0,w)
            P=sym(5)
        else:
            r,e,L,l,w,t=identity(6)
            prev=sub(l,scale(h,sub(w,t)))
            P=lift(P,[r,e,L,prev,t])
        y=scale(a/z,t)
        x=sub(sub(w,t),y)
        D,Rr,Re,B,U=N['stages'][i]
        lx,ly=lose(z,a,N['d'],cap)
        rank(P,x,x,D[0]-lx)
        plus(P,x,y,D[1])
        rank(P,y,y,D[2]-ly)
        rank(P,sub(w,t),sub(w,t),-margin)
        for u,v,c in ((r,Rr,1),(e,Re,1),(L,B,N['C']),(prev,U,N['K'])):
            plus(P,u,x,a*c*v[0])
            plus(P,u,y,a*c*v[1])
        if i:
            P,d=pivot(P)
            piv.append(d)
    r,e,L=identity(3)
    P=lift(P,[r,e,L,L,e])
    rr,re,ee=N['A']
    rank(P,r,r,rr-margin)
    plus(P,r,e,re)
    rank(P,e,e,ee-margin)
    rank(P,L,L,N['C']*(1+N['H']))
    for _ in range(3):
        P,d=pivot(P)
        piv.append(d)
    return piv

