#!/usr/bin/env python3
"""Outward-integer residue bounds proving n''' >= 0 on the activated middle tail."""
from fractions import Fraction as F
from math import prod
from random import Random

if not __debug__:
    raise RuntimeError("enable assertions")
S = 1 << 48

def I(q):
    x = F(q) * S
    return (x.numerator // x.denominator, -(-x.numerator // x.denominator))

ONE, ZERO = I(1), I(0)
RANGE = (I(F(19, 1000))[0], I(F(15, 64))[1])
HALFMAX = (0, I(F(3, 10))[1])
STEP = (0, I(F(51, 100))[1])
K, A_MAX = I(F(204903, 45097)), I(F(403, 512))

def add(a, b):
    return a[0]+b[0], a[1]+b[1]

def neg(a):
    return -a[1], -a[0]

def sub(a, b):
    return add(a, neg(b))

def mul(a, b):
    v = tuple(i*j for i in a for j in b)
    return min(v)//S, -(-max(v)//S)

def div(a, b):
    if b[0] <= 0:
        raise ArithmeticError("denominator unresolved on cell")
    return mul(a, (S*S//b[1], -(-S*S//b[0])))

def iprod(*xs):
    v = ONE
    for x in xs:
        v = mul(v, x)
    return v

def isum(*xs):
    v = ZERO
    for x in xs:
        v = add(v, x)
    return v

def pc(*xs):
    return iprod(*(sub(ONE, u) for u in xs))

def high(x):
    return (x[1],)*2

def low(x):
    return (x[0],)*2

def outside(a, r, extra):
    A = isum(*(a+extra))
    if A[0] > A_MAX[1] or a[0][0] > a[1][1] or a[1][0] > a[2][1]:
        return True
    q = pc(*(a+extra))
    d = sub(mul(add(ONE, low(r)), sub(div(ONE, high(q)), ONE)), high(A))
    return d[0] > mul(K, high(r))[1]

def root_lower(a, r, D):
    e = isum(r,*a)
    R = D
    for j, aj in enumerate(a):
        ej = isum(r,*a[:j])
        T = mul(add(ONE, e), pc(*a[j+1:]))
        ss = mul(aj, T)
        V = (max(0, sub(ONE, div(D, add(ej, ss)))[0]), isum(ONE,*a[:j])[1])
        R = add(R, mul(mul(aj, sub(T, ONE)), V))
    return R

def check_root(a, r):
    L = isum(*a)
    if L[1] <= I(F(1, 250))[0]:
        # On the mathematical domain r >= .019, see the small-L proof in the note.
        return True
    e = add(L, r)
    return all(
        sub(root_lower(a, r, D), mul(I(F(2, 5)), add(D, mul(e, L))))[0] >= 0
        for D in (ZERO, r))

def check_direct(a, r, s):
    e = isum(r,*a)
    Q = add(e, s)
    weights=[]
    for j, aj in enumerate(a):
        h = mul(aj, pc(*a[j+1:]))
        ej = isum(r,*a[:j])
        qj = add(ej, mul(h, sub(ONE, s)))
        dj = add(ej, mul(h, add(ONE, e)))
        v = div(mul(h, Q), qj)
        weights.append(mul(iprod(v,v,v,v), div(add(ej, aj), dj)))
    return isum(*weights)[1] <= I(F(8, 25))[0]

def check_deep(a, r, s):
    # Deep positive pole of the path 2->1->0, before its final normalization.
    e= isum(r,*a)
    Q=add(e,s)
    n,d = I(-1),r
    L = ONE
    for j,aj in enumerate(a):
        E = isum(r,*a[:j+1])
        hn = mul(aj,n)
        U = sub(d,hn)
        # The generic transformation with h=aj for these consecutive ranks.
        alpha = div(iprod(sub(d,mul(aj,n)),aj,d),
                    mul(U,sub(d,mul(add(ONE,E),hn))))
        L = mul(L,alpha)
        n,d = neg(hn),U
    sden=sub(d,mul(n,s))
    v=div(n,sden)
    term=div(iprod(L,div(d,sden),v,v,v,Q,Q,Q,Q),r)
    return term[1] <= I(F(1,100))[0]

def cover(test, use_step, limit=1000000):
    stack=[(HALFMAX,)*3+(RANGE,)+(STEP,)*int(use_step)]
    counts=[0,0,0]
    while stack:
        box=stack.pop()
        a,r,extra=box[:3],box[3],box[4:]
        if outside(a,r,extra):
            counts[0]+=1
            continue
        try:
            passed=test(a,r,*extra)
        except ArithmeticError:
            passed=False
        if passed:
            counts[1]+=1
            continue
        counts[2]+=1
        if counts[2]>limit:
            raise ArithmeticError("cover stopped unresolved")
        j=max(range(len(box)),key=lambda i:box[i][1]-box[i][0])
        l,u=box[j]
        m=(l+u)//2
        if not l<m<u:
            raise ArithmeticError("mesh exhausted unresolved")
        # All children are closed and cover the parent, including splitting faces.
        stack.append(box[:j]+((m,u),)+box[j+1:])
        stack.append(box[:j]+((l,m),)+box[j+1:])
    assert counts[0]+counts[1] == counts[2]+1
    return tuple(counts)

def raw(a, r, D, t):
    e=r+sum(a)
    total=e+t-D
    for j,aj in enumerate(a):
        h=aj*prod(1-v for v in a[j+1:])
        s=h*(1-t)
        total+=(aj-s)*raw(a[:j],r,D,s)
    return total/(e+t)

def exact_poles(a, r, D):
    e=r+sum(a)
    w=[]
    root=D
    for j,aj in enumerate(a):
        h=aj*prod(1-v for v in a[j+1:])
        x=h*(1+e)
        root+=(x-aj)*raw(a[:j],r,D,x)
        for rho,ell,depth in exact_poles(a[:j],r,D):
            f=1-h*ell
            g=1-(1+e)*h*ell
            assert f>0 and g>0
            w.append((rho*(1-aj*ell)*h/(f*g),-h*ell/f,depth+1))
    return [(root/e,-1/e,0)]+w

def examples():
    rng=Random(644)
    K0=F(204903,45097)
    checked=0
    while checked<100:
        a=tuple(sorted(F(rng.randrange(1,211),1000) for _ in range(3)))
        r=F(rng.randrange(20,235),1000)
        s=F(rng.randrange(0,511),1000)
        L=sum(a)
        if L+s>F(403,512):
            continue
        q=prod(1-v for v in a+(s,))
        if (1+r)*(1/q-1)-(L+s)>K0*r:
            continue
        D=F(rng.randrange(0,101),100)*r
        poles=exact_poles(a,r,D)
        rr=poles[0][0]*(r+L)
        for t in (F(0),s,s/2):
            assert raw(a,r,D,t)==1+L-sum(rh/(1-ell*t) for rh,ell,j in poles)
            assert sum(-rh*ell**3/(1-ell*t)**4 for rh,ell,j in poles)>=F(7,40)*rr/(r+L+t)**4
        checked+=1
    return checked

def main():
    c0=cover(check_root,False)
    c1=cover(check_direct,True)
    c2=cover(check_deep,True)
    assert c0==(6593,17378,23970)
    assert c1==(14120,14714,28833)
    assert c2==(1007,2114,3120)
    print("PASS root, direct, deep covers:",c0,c1,c2)
    print("PASS exact partial fraction and slope identities:",3*examples())

if __name__=="__main__":
    main()