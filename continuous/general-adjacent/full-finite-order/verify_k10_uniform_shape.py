#!/usr/bin/env python3
"""Exact support-independent compactness and physical swap guards; Kcap=4433/1000."""
from fractions import Fraction as Q
from functools import cache
from math import factorial

if not __debug__:
    raise RuntimeError("run without -O")
K=Q(4433,1000)
# The analytic start A∈[1/4,7/4] holds by clearance, activation, and reciprocal survival.
assert K*(Q(1,4)+Q(1,4)**2/4)<1+Q(1,4)
@cache
def taylor(x,n=12):
    return sum((x**i/factorial(i) for i in range(n+1)),Q(0))
assert taylor(Q(7,4))>1+K
# Activation and clearance, not an input truncation, give all surviving radial slabs.
MESH=512

def candidates(hazard_floor=None, radius_min=None, radius_max=None):
    """Yield hazard-sum slabs not excluded by the indicated constraints."""
    for k in range(MESH // 4, 7 * MESH // 4):
        alo, ahi = Q(k, MESH), Q(k + 1, MESH)
        reciprocal_survival = taylor(alo)
        gain_upper = ahi + Q(1,4) * ahi**2
        if hazard_floor is not None:
            b = hazard_floor
            if ahi < b:
                continue

            reciprocal_survival = max(
                reciprocal_survival,
                taylor(max(alo,b)-b)/(1-b),
            )
            gain_upper = min(gain_upper, ahi + (ahi**2 - b**2) / 4)

        P = reciprocal_survival
        if P >= K + 1:
            continue
        rlo = max(Q(0), (P - 1 - ahi) / (K + 1 - P))
        rhi = K * gain_upper / P - 1
        if radius_min is not None:
            rlo = max(radius_min, rlo)
        if radius_max is not None:
            rhi = min(radius_max, rhi)
        if rhi < rlo:
            continue

        # Lower bound after multiplying C + delta*H - K*G by 2r + alo.
        quadratic = 2 * P
        linear = 2 * (P - K * gain_upper) + alo * P + 2 * alo * (P - 1)
        constant = alo * (P - K * gain_upper) + 2 * alo * (P - 1 - ahi)
        vertex = min(rhi, max(rlo, -linear / (2 * quadratic)))
        if quadratic * vertex**2 + linear * vertex + constant < 0:
            yield alo, ahi


"""Sharper scalar restrictions from the normalized diagonal tree flow."""

from fractions import Fraction as Q



MESH = 512
Aall=list(candidates())
A_MIN,A_MAX=Aall[0][0],Aall[-1][1]
R_MIN,R_MAX=Q(0),Q(12)
assert K*(Q(7,4)+Q(7,4)**2/4)/(1+Q(1,4))<12


def slabs(lo, hi):
    """Closed mesh slabs covering a nondegenerate interval."""
    for cell in range(lo * MESH // 1, -(-hi * MESH // 1)):
        yield max(lo, Q(cell, MESH)), min(hi, Q(cell + 1, MESH))


def gain_upper(A, r):
    """Four-panel trapezoid upper bound on the integral gain estimate."""
    points = [A * Q(i, 4) for i in range(5)]
    values = [p*p/(r+p) if p else Q(0) for p in points]
    integral = A * (values[0] + 2*sum(values[1:4]) + values[4]) / 8
    return A + Q(1,2)*integral


def root_weight_lower(alo, ahi, rhi, squares):
    """Four midpoint rectangles plus the finite left-rectangle debit."""
    integral = alo / 4 * sum(1/(rhi + alo*Q(2*i + 1, 8)) for i in range(4))
    return integral + squares / (2*(rhi + ahi)**2)


def candidate_boxes(hazard_floor=None):
    for alo, ahi in slabs(A_MIN, A_MAX):
        P = taylor(alo)
        old_gain = ahi + Q(1,4)*ahi**2
        squares = Q(0)
        if hazard_floor is not None:
            b = hazard_floor
            if ahi < b:
                continue

            P = max(P, taylor(max(alo,b)-b)/(1-b))
            old_gain = min(old_gain, ahi + (ahi**2-b**2)/4)
            squares = max(squares, b**2)

        if P >= K + 1:
            continue
        rmin = max(R_MIN, (P-1-ahi)/(K+1-P))
        rmax = min(R_MAX, K*old_gain/P-1)
        if rmin >= rmax:
            continue
        for rlo, rhi in slabs(rmin, rmax):
            G = min(old_gain, gain_upper(ahi, rlo))
            C = (1+rlo)*P
            delta = max(Q(0), (1+rlo)*(P-1)-ahi)
            H = root_weight_lower(alo, ahi, rhi, squares)
            H += (G-ahi)/(rhi+ahi)
            if C + delta*H < K*G:
                yield alo, ahi, rlo, rhi




# Compute a finite endpoint union in a_max; for each hazard lower threshold
# each scalar box supplies its associated maximum r and A, not unrelated maxima.
def poly(A,r,u):
    return (1-u)**2*(r+A)-(A-u)*(r+A-u)
def min_corner(A,r,ulo,uhi):
    b=2*A*(1-A)+r*(1-2*A)
    c=A+r-1
    cand=[poly(A,r,ulo),poly(A,r,uhi)]
    if c>0:
        uv=-b/(2*c)
        if ulo<uv<uhi: cand.append(poly(A,r,uv))
    return min(cand)
def lower_box(q,ulo,uhi):
    Alo,Ahi,rlo,rhi=q
    # Concave in A and affine in r, so it suffices to minimize at these corners.
    return min(min_corner(A,r,ulo,uhi) for A in [Alo,Ahi] for r in [rlo,rhi])

base=list(candidate_boxes())
assert len(base)==26956
amin=min(q[0] for q in base)
amax=max(q[1] for q in base)
rmin=min(q[2] for q in base)
rmax=max(q[3] for q in base)
assert (amin,amax,rmax)==(Q(85,256),Q(247,256),Q(41,128))
assert rmin>=Q(3,200)
assert not list(candidate_boxes(hazard_floor=Q(31,100)))
print("PASS flow domain",len(base),amin,amax,rmax,"all hazards below 31/100")
pairs=[
    (Q(0),Q(1,5),26956),
    (Q(1,5),Q(1,4),13888),
    (Q(1,4),Q(3,10),6802),
    (Q(3,10),Q(8,25),189),
]
for lo,hi,count in pairs:
    Z=base if lo==0 else list(candidate_boxes(hazard_floor=lo))
    assert len(Z)==count
    v=min(lower_box(z,lo,hi) for z in Z)
    assert v>Q(3,1000)
    print("PASS strict physical swap bin",lo,hi,len(Z),v,flush=True)
