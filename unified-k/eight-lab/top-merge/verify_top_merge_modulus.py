#!/usr/bin/env python3
"""Exact outward-integer sign check for the merged top-two hazard second derivative."""
from fractions import Fraction as F
from math import prod
from dataclasses import dataclass
from random import Random

if not __debug__:
    raise RuntimeError("enable assertions")
S=1 << 48

def I(q):
    x=F(q)*S
    return (x.numerator//x.denominator, -(-x.numerator//x.denominator))

ONE, ZERO=I(1),I(0)
K=I(F(204903,45097))
ALO, AHI=I(F(177,512)), I(F(403,512))
RLO, RHI=I(F(19,1000)), I(F(15,64))
MAX=I(F(3,10))
MIN=I(0)
MIN_TOP=I(F(177,3584))

def add(a,b):
    return a[0]+b[0],a[1]+b[1]

def neg(a):
    return -a[1],-a[0]

def sub(a,b):
    return add(a,neg(b))

def mul(a,b):
    X=[i*j for i in a for j in b]
    return min(X)//S,-(-max(X)//S)

def div(a,b):
    if b[0] <= 0:
        raise ArithmeticError("unresolved interval denominator")
    return mul(a,(S*S//b[1],-(-S*S//b[0])))

def isum(*vs):
    H=ZERO
    for x in vs:
        H=add(H,x)
    return H

def iprod(*vs):
    H=ONE
    for x in vs:
        H=mul(H,x)
    return H

def family_data(a,r):
    p=[isum(*a[:i]) for i in range(6)]
    c=[[iprod(*(sub(ONE,x) for x in a[i+1:j])) for i in range(j)]
       for j in range(6)]
    h=[[mul(a[i],c[j][i]) for i in range(j)] for j in range(6)]
    return p,c,h

def h_unit(a,r,p,c,h,i,s):
    """Unit incoming-gain H coefficient and derivative w.r.t. the local sweep."""
    Q=isum(r,p[i],s)
    N=ONE
    Np=ZERO
    for j in range(i):
        z=mul(h[i][j],sub(ONE,s))
        g=mul(a[j],sub(ONE,mul(c[i][j],sub(ONE,s))))
        f,fp=h_unit(a,r,p,c,h,j,z)
        N=add(N,mul(g,f))
        Np=add(Np,mul(h[i][j],sub(f,mul(g,fp))))
    H=div(N,Q)
    return H,div(sub(Np,H),Q)

def certify(a,r,u,v,return_margin=False):
    p,c,h=family_data(a,r)
    e=add(r,p[-1])
    Q=add(e,u)
    h0,_=h_unit(a,r,p,c,h,5,ZERO)
    hu,hpu=h_unit(a,r,p,c,h,5,u)
    minus_vp=div(sub(ONE,v),sub(ONE,u))
    Hprime=isum(h0,neg(mul(minus_vp,hu)),mul(v,hpu))
    fac=div(mul(sub(v,u),sub(ONE,u)),sub(ONE,v))
    n_floor=div(add(p[-1],u),Q)
    H_floor=isum(div(p[-1],e),div(u,e),div(v,Q))
    margin=sub(add(H_floor,mul(K,n_floor)),mul(fac,Hprime))[0]
    return margin if return_margin else margin > 0

def contract(box):
    # Coordinates (a1,...,a5,a6,a7,r); chronological order of hazards only.
    l=[x[0] for x in box]
    u=[x[1] for x in box]
    for i in range(1,7):
        l[i]=max(l[i],l[i-1])
    for i in range(5,-1,-1):
        u[i]=min(u[i],u[i+1])
    if any(A>B for A,B in zip(l,u)):
        return None
    if sum(l[:7])>AHI[1] or sum(u[:7])<ALO[0]:
        return None
    # Order/sum implication a7 >= A/7, but NO such bound on a6. The
    # caller's initial box only enforces it on a7. There is no lower
    # hazard floor; activation of the full model still applies.
    return tuple(zip(l,u))

def can_activate(a,r):
    A=isum(*a)
    p=div(ONE,iprod(*(sub(ONE,x) for x in a)))
    delta=sub(mul(add(ONE,r),sub(p,ONE)),A)
    return delta[0] <= mul(K,r)[1]

def cover():
    """Refine until the exact lower endpoint of (2) exceeds one."""
    stack=[((MIN[0],MAX[1]),)*6+((MIN_TOP[0],MAX[1]),)+((RLO[0],RHI[1]),)]
    count=[0,0,0]
    lower=None
    while stack:
        b=contract(stack.pop())
        if b is None:
            count[0]+=1
            continue
        a,r=b[:-1],b[-1]
        if not can_activate(a,r):
            count[0]+=1
            continue
        try:
            margin=certify(a[:5],r,a[-2],a[-1],True)
            ok=margin>S
        except ArithmeticError:
            ok=False
        if ok:
            lower=margin if lower is None else min(lower,margin)
            count[1]+=1
            continue
        count[2]+=1
        if count[2]>1000000:
            raise ArithmeticError("coverage stopped unresolved")
        j=max(range(8),key=lambda i:b[i][1]-b[i][0])
        l,u=b[j]
        m=(l+u)//2
        if not l<m<u:
            raise ArithmeticError("exhausted dyadic mesh")
        stack.append(b[:j]+((m,u),)+b[j+1:])
        stack.append(b[:j]+((l,m),)+b[j+1:])
    assert count[0]+count[1]==count[2]+1
    assert lower is not None and lower>S
    return tuple(count),lower

@dataclass(frozen=True)
class J:
    v: F
    d: F=F(0)
    dd:F=F(0)

    @staticmethod
    def cast(a):
        return a if isinstance(a,J) else J(F(a))

    def __add__(self,a):
        b=self.cast(a)
        return J(self.v+b.v,self.d+b.d,self.dd+b.dd)

    __radd__=__add__

    def __neg__(self):
        return J(-self.v,-self.d,-self.dd)

    def __sub__(self,a):
        return self+-self.cast(a)

    def __rsub__(self,a):
        return self.cast(a)+-self

    def __mul__(self,a):
        b=self.cast(a)
        return J(self.v*b.v,
                 self.v*b.d+self.d*b.v,
                 self.v*b.dd+2*self.d*b.d+self.dd*b.v)

    __rmul__=__mul__

    def inv(self):
        assert self.v>0
        q=1/self.v
        return J(q,-q*q*self.d,2*q**3*self.d**2-q*q*self.dd)

    def __truediv__(self,a):
        return self*self.cast(a).inv()

    def __rtruediv__(self,a):
        return self.cast(a)*self.inv()

def full(a,r):
    """Independent literal path sum for the entire tree."""
    def walk(j,t,w):
        G=H=0
        for i in range(j):
            y=a[i]*prod(1-z for z in a[i+1:j])*(1-t)
            g=w*(a[i]-y)
            h=g/(r+sum(a[:i])+y)
            b,c=walk(i,y,h)
            G+=g+b
            H+=h+c
        return G,H
    return walk(len(a),1,1)

def unit(a,r,t,D):
    """Use power-tree sums directly, not a n/H derivative recurrence."""
    Q=r+sum(a)+t
    def walk(j,z,w):
        G=H=0
        for i in range(j):
            zz=a[i]*prod(1-x for x in a[i+1:j])*(1-z)
            g=w*(a[i]-zz)
            h=g/(r+sum(a[:i])+zz)
            b,c=walk(i,zz,h)
            G+=g+b
            H+=h+c
        return G,H
    G,H=walk(len(a),t,1/Q)
    return 1+G-D*(H+1/Q)

def checks():
    rng=Random(93273)
    k=F(204903,45097)
    n=0
    while n<80:
        a=tuple(sorted(F(rng.randrange(5,180),1000) for _ in range(7)))
        r=F(rng.randrange(20,235),1000)
        A=sum(a)
        if not F(177,512)<A<F(403,512):
            continue
        C=(1+r)/prod(1-x for x in a)
        D=(C-1-r-A)/k
        if D>=r:
            continue
        t,w=a[-2:]
        b=t+(1-t)*w
        u=J(t,F(1))
        v=(b-u)/(1-u)
        G,H=full(a[:-2]+(u,v),r)
        Cder=(1+r)/prod(1-x for x in a[:-2]+(u,v))
        assert Cder==J(C)
        Fk=Cder+(Cder-1-r-sum(a[:-2])-u-v)*H-k*G
        n0=unit(a[:-2],r,u,D)
        rhs=-v.dd*(H.v+k*n0.v)-k*(2*v.d*n0.d+v.v*n0.dd)-2*(1+v.d)*H.d
        assert Fk.dd==rhs>0
        assert can_activate(tuple(I(x) for x in a),I(r))
        assert certify(tuple(I(x) for x in a[:-2]),I(r),I(t),I(w))
        n+=1
    return n

def main():
    c, lower=cover()
    assert c==(2704,19135,21838)
    assert lower==281555188066611
    print("PASS exact cover (outside, positive, splits)",c,flush=True)
    print("PASS minimum lower endpoint:",lower,"/",S,"(strictly > 1)",flush=True)
    print("PASS exact merged derivative identities",checks(),flush=True)

if __name__=="__main__":
    main()