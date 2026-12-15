#!/usr/bin/env python3
"""Integer-only checker for the one-parameter comparison proof. No optimization, no nonstandard dependencies."""
import json, sys
from math import factorial

Q = 10**12
g, loss = 79, 21        # guarantee 79/100; a=loss/g and A=g/loss
assert 0 < g <= 4*loss and g+loss == 100

def ceildiv(num, den):
    assert den > 0
    return -(-num//den)

def loglo(U):
    """Floor lower bound on Q * ln(U/Q), using 12 terms of 2 atanh."""
    assert U >= Q
    k = 0
    while U >= Q << (k+1):
        k += 1
    d = Q << k
    return 2*sum((Q*(U-d)**i)//(i*(U+d)**i) + k*(Q//(i*3**i))
                 for i in range(1,24,2))

N = 16
FAC = factorial(N)
MULT = [FAC//factorial(j) for j in range(N+1)]
def checkroot(U, t, p):
    """p=0 is the trivial lower bound. Otherwise lower bound exp by its Taylor sum."""
    assert 0 <= p <= U-t
    if p:
        num = U-t-p
        pol = 0
        for i in range(N,-1,-1):
            pol = pol*num + MULT[i]*p**(N-i)
        assert loss*(t+p)*pol >= (loss*U+g*Q)*FAC*p**N

def check(L, rec):
    U, mu, rows = rec
    assert type(U) is int and type(mu) is int and mu >= 0
    assert L < U <= 1152*Q and rows
    t = Q
    X0 = rows[0][1]
    Xold = X0
    W = 0
    items = []
    # Y, M use scale Q^2, D uses Q^3.
    Y = D = area2 = diagonal2 = 0
    for t1,X,p,w in rows:
        assert all(type(v) is int for v in [t1,X,p,w])
        assert t < t1 <= U and Q <= X <= Xold and w >= 0
        h = t1-t
        W += w
        assert W*t1 <= (t1-Q)*Q
        checkroot(U,t,p)
        C = ceildiv((U-t-p)*Q**2,t*t)
        Y += h*X
        D += h*C*X
        area2 += h*C*(2*(t-Q)+h)
        P = h*(w*Q+h*C)
        diagonal2 += P
        items.append((h,X,w,C,P))
        t, Xold = t1, X
    assert t == U
    # Scale 4 Q^5 throughout the final upper bound.
    total = 4*Q**4*(U-Q-loglo(U)) + 2*Q**2*(area2-diagonal2)
    total += ceildiv(4*Q**3*mu*(loss*U+g*Q),loss)
    total -= 4*Q**2*mu*(X0*Q+Y)
    M = X0*Q
    Rlo = Rhi = Blo = Bhi = 0
    prev = -mu*M*Q**2
    worst = 0
    for i,(h,X,w,C,P) in enumerate(items):
        Y -= h*X
        D -= h*C*X
        M += h*X
        invlo, invhi = Q**2//X, ceildiv(Q**2,X)
        total -= 4*invlo*(w*Y*Q+h*D)
        Blo += h*invlo; Bhi += h*invhi
        Rlo += w*invlo; Rhi += w*invhi
        lo = Y*Rlo*Q + D*Blo - mu*M*Q**2
        hi = Y*Rhi*Q + D*Bhi - mu*M*Q**2
        # Quadratic primitive is below its chord plus P/4.
        worst = max(worst,4*max(prev,hi)+P*Q**2)
        Xnext = items[i+1][1] if i+1<len(items) else Q
        # Reference log drop times minus the primitive, summed by parts.
        total += ceildiv(4*max(0,-lo)*(X-Xnext),Xnext)
        prev = hi
    assert Y == D == 0
    total += 2*worst  # ln(1+A) < 2
    margin = 4*(g*Q+loss*L)*Q**4 - g*total
    assert margin > 0, (L,U,margin)
    return U, margin//(4*g*Q**4),len(rows)

def verify(data):
    L = 2*Q
    m = Q**3
    n = 0
    for rec in data:
        L,margin,sz=check(L,rec)
        m = min(m,margin)
        n += sz
    assert L == 1152*Q
    print("Verified welfare bound",str(g)+"/100","with",len(data),"intervals,",n,"mesh cells.")
    print("Least scaled strict margin (denominator",str(Q)+"):",m)

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Use Python without -O.")
    with open(sys.argv[1],encoding="ascii") as f:
        verify(json.load(f))
