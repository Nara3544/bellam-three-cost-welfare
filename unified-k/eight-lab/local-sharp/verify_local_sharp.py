#!/usr/bin/env python3
"""Exact interval local isolator for the eight-cost diagonal tree.

No optimizer, floating roots, or global localization is used during replay.
"""
from dataclasses import dataclass
from fractions import Fraction as Q

N = 8
S = 1 << 265


def down(x, y):
    if y <= 0:
        raise ValueError("nonpositive divisor")
    return x // y


def up(x, y):
    return -down(-x, y)


@dataclass(frozen=True)
class I:
    a: int
    b: int

    def __post_init__(self):
        if self.a > self.b:
            raise ValueError("inverted interval")

    @staticmethod
    def q(x):
        if isinstance(x, I):
            return x
        f = Q(x)
        return I(down(f.numerator*S, f.denominator), up(f.numerator*S, f.denominator))

    def __add__(a, b):
        b = I.q(b)
        return I(a.a+b.a, a.b+b.b)

    __radd__ = __add__

    def __neg__(a):
        return I(-a.b, -a.a)

    def __sub__(a,b):
        return a + -I.q(b)

    def __rsub__(a,b):
        return I.q(b) + -a

    def __mul__(a,b):
        b=I.q(b)
        z=(a.a*b.a, a.a*b.b, a.b*b.a, a.b*b.b)
        return I(down(min(z),S),up(max(z),S))

    __rmul__=__mul__

    def inv(a):
        if a.a<=0:
            raise ValueError("nonpositive interval reciprocal")
        return I(down(S*S,a.b),up(S*S,a.a))

    def __truediv__(a,b):
        return a*I.q(b).inv()

    def __rtruediv__(a,b):
        return I.q(b)*a.inv()

    @property
    def mag(self):
        return max(abs(self.a),abs(self.b))


zero=I(0,0)
one=I(S,S)
zero_vector=(zero,)*N
zero_mat=(zero_vector,)*N


@dataclass(frozen=True)
class Jet:
    v:I
    g:tuple=zero_vector
    h:tuple=zero_mat

    @staticmethod
    def q(x):
        return x if isinstance(x,Jet) else Jet(I.q(x))

    @staticmethod
    def var(x,j):
        return Jet(I.q(x), tuple(one if k==j else zero for k in range(N)))

    def __add__(a,b):
        b=Jet.q(b)
        return Jet(a.v+b.v,tuple(x+y for x,y in zip(a.g,b.g)),
                   tuple(tuple(x+y for x,y in zip(ra,rb)) for ra,rb in zip(a.h,b.h)))

    __radd__=__add__

    def __neg__(a):
        return Jet(-a.v,tuple(-x for x in a.g),
                   tuple(tuple(-x for x in ra) for ra in a.h))

    def __sub__(a,b):
        return a+-Jet.q(b)

    def __rsub__(a,b):
        return Jet.q(b)+-a

    def __mul__(a,b):
        b=Jet.q(b)
        ra,rb=a.v,b.v
        return Jet(ra*rb,tuple(ra*y+rb*x for x,y in zip(a.g,b.g)),
                   tuple(tuple(ra*b.h[i][j]+rb*a.h[i][j]+a.g[i]*b.g[j]+b.g[i]*a.g[j]
                               for j in range(N)) for i in range(N)))

    __rmul__=__mul__

    def inv(a):
        x=a.v.inv()
        x2=x*x
        x3=x2*x
        return Jet(x,tuple(-x2*y for y in a.g),
                   tuple(tuple(2*x3*a.g[i]*a.g[j]-x2*a.h[i][j] for j in range(N)) for i in range(N)))

    def __truediv__(a,b):
        return a*Jet.q(b).inv()

    def __rtruediv__(a,b):
        return Jet.q(b)*a.inv()


def objective(z,jets=False):
    if jets:
        q=Jet.q
        z=[Jet.var(x,j) for j,x in enumerate(z)]
    else:
        q=I.q
        z=[q(x) for x in z]
    a=z[:6]+[(z[6]-z[5])/(1-z[5])]
    r=z[-1]
    # Require all seven individual hazards/r strictly interior.
    val=lambda x:x.v if jets else x
    if val(r).a<=0 or any(val(a0).a<=0 or val(a0).b>=S for a0 in a):
        raise ValueError("not a proved physical box")
    A=[q(0)]
    survival=q(1)
    for aj in a:
        A.append(A[-1]+aj)
        survival=survival*(1-aj)
    C=(1+r)/survival
    d=C-1-r-A[-1]

    def child(i,t,root):
        Q0=r+A[i]+t
        H,G=1/Q0,q(1)
        prod=q(1)
        for j in range(i-1,-1,-1):
            if root and j==i-1:
                # The immediately preceding edge is exactly absent,
                # including in derivatives at that root child.
                prod=prod*(1-a[j])
                continue
            l=prod*(1-t)
            g=a[j]*(1-l)
            gc,hc=child(j,a[j]*l,False)
            H=H+g*hc/Q0
            G=G+g*gc/Q0
            prod=prod*(1-a[j])
        return G,H

    G,H=q(0),q(0)
    for j,aj in enumerate(a):
        g,h=child(j,q(0),True)
        G=G+aj*g
        H=H+aj*h
    result=(C+d*H)/G
    return result,G


CENTER=tuple(Q(x) for x in (
"0.04760680601235336993403193155470573947982452657457338534282866027",
"0.05984306365801384237711443183349987983283051267990064144031538622",
"0.06920035735860929881978327989488299392907512171385979978487202605",
"0.07606150911247396395480320815169809582288738226819876890202072175",
"0.08134556283793387625061568204450063072385105735294863968850572596",
"0.08576519534704255890621621142056194963099159491042021233709759512",
"0.1678692668105546004420196211824340833456428637014818045745233705",
"0.09089328145650935163713126714334516542582202475510643946954427959"))
A0=(
 (155258,-36703,-39805,-36321,-31941,279,-37560,47405),
 (0,185647,-56735,-51642,-45313,354,-53151,33901),
 (0,0,215273,-61286,-53594,353,-62644,21600),
 (0,0,0,241143,-58921,302,-68581,13915),
 (0,0,0,0,262281,222,-73507,9546),
 (0,0,0,0,0,223388,176474,6969),
 (0,0,0,0,0,0,338454,11180),
 (0,0,0,0,0,0,0,192994))
J0=(
 (33034231247,2371128574,-1254203825,-3640938347,-5163882333,-6235647943,-12182435779,9148829425),
 (2371128574,46378411224,-2558113782,-5666201486,-7654133685,-9064387514,-17610158195,6542645275),
 (-1254203825,-2558113782,57361922206,-7023953302,-9245638069,-10825810559,-20960753691,4168639152),
 (-3640938347,-5666201486,-7023953302,66518613206,-10279789943,-11938386656,-23056083256,2685424417),
 (-5163882333,-7654133685,-9245638069,-10279789943,74285725137,-12855875039,-24771928321,1842320097),
 (-6235647943,-9064387514,-10825810559,-11938386656,-12855875039,81093494968,59806082540,1344920903),
 (-12182435779,-17610158195,-20960753691,-23056083256,-24771928321,59806082540,114675927693,2157717032),
 (9148829425,6542645275,4168639152,2685424417,1842320097,1344920903,2157717032,37246630944))


def mm(x,y):
    return tuple(tuple(sum((x[i][k]*y[k][j] for k in range(N)),zero)
                       for j in range(N)) for i in range(N))


def transpose(x):
    return tuple(zip(*x))


def mat_vec(A,g):
    return tuple(sum((x*y for x,y in zip(row,g)),zero) for row in A)


def norms(A):
    return tuple(sum(x.mag for x in row) for row in A)


def local_box(r):
    return tuple(I(I.q(c-r).a,I.q(c+r).b) for c in CENTER)


def hessian_pd(rad):
    O,G=objective(local_box(rad),True)
    A=tuple(tuple(I.q(Q(x,10**6)) for x in row) for row in A0)
    H=mm(transpose(A),mm(O.h,A))
    values=tuple(H[i][i].a-sum(H[i][j].mag for j in range(N) if j!=i) for i in range(N))
    return O,G,min(values)


def bounds(x,digits=50):
    l,u=down(x.a*10**digits,S),up(x.b*10**digits,S)
    return l,u


def normalized(P,C):
    JJ=mm(P,C.h)
    errors=tuple(tuple(I.q(i==j)-JJ[i][j] for j in range(N)) for i in range(N))
    return max(norms(errors))


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    for width in [10000,20000,100000,1000000,10**20]:
        rad=Q(1,width)
        S0,G,mu=hessian_pd(rad)
        print('congruence lower grid',width,mu,flush=True)
    rad=Q(1,100000)
    Outer,G,mu=hessian_pd(rad)
    assert mu>0 and all(A0[i][i]!=0 for i in range(N))
    inner=Q(1,10**58)
    C,Gi=objective(CENTER,True)
    X,G=objective(local_box(inner),True)
    P=tuple(tuple(I.q(Q(x,10**12))*Gi.v for x in row) for row in J0)
    # Use exact dyadic points, not a family of preconditioners.
    P=tuple(tuple(I((x.a+x.b)//2,(x.a+x.b)//2) for x in row) for row in P)
    e=max(x.mag for x in mat_vec(P,C.g))
    rho=normalized(P,X)
    assert 0<=rho<S
    assert Q(e,S)+Q(rho,S)*inner<inner
    # JF Hessian uniformly pd and ||I-P JF||∞<1 make P nonsingular.
    # Banach mapping contraction gives an interior critical point and uniqueness in inner.
    # Strict convexity of odds on Outer gives uniqueness there too.
    H=tuple(tuple(Q(A0[i][j],10**6) for j in range(N)) for i in range(N))
    afrob=sum(a*a for row in H for a in row)
    m=Q(mu,S)/afrob
    h2=sum(Q(q.mag,S)**2 for q in C.g)
    floor=Q(C.v.a,S)-h2/(2*m)
    rounded=I(I.q(floor).a,C.v.b)
    actual=rounded/(1+rounded)
    gl,gu=bounds(actual,55)
    assert gu-gl<=2
    print('PASS exact local isolation outer radius',rad,'inner radius',inner)
    print('Hessian lower floor',Q(down(m.numerator*1000,m.denominator),1000))
    print('contraction norm at most',Q(up(rho*10**10,S),10**10))
    print('center displacement norm at most',Q(up(e*10**62,S),10**62))
    print('odds 55-place endpoints',*bounds(rounded,55))
    print('welfare 55-place endpoints',gl,gu)
    # No statement about the exterior or global minimum.


if __name__=='__main__':
    main()
