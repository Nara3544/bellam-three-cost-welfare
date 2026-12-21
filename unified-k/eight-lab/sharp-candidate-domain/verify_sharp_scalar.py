#!/usr/bin/env python3
"""Exact baseline scalar, finite and flow gates widened to the witness cap."""
import time
from fractions import Fraction as Q
from math import factorial
if not __debug__:
    raise RuntimeError("enable assertions")

K_STAR = Q(45436146362329342,10**16)
TAU_STAR = Q(204903, 250000)
KAPPA = Q(91, 20)
A_BOX = (Q(139, 512), Q(719, 512))
R_BOX = (Q(9, 1024), Q(73, 64))
X_BOX = (1 / (1 + R_BOX[1]), 1 / (1 + R_BOX[0]))
Q_MIN = (1 + R_BOX[0]) / (K_STAR * (A_BOX[1] + A_BOX[1] ** 2 / 4))

def iadd(x, y):
    return x[0] + y[0], x[1] + y[1]


def isub(x, y):
    return x[0] - y[1], x[1] - y[0]


def imul(x, y):
    p = (x[0] * y[0], x[0] * y[1], x[1] * y[0], x[1] * y[1])
    return min(p), max(p)


def taylor(x, n=12):
    return sum((x ** i / factorial(i) for i in range(n + 1)), Q(0))


def exp_interval(a):
    """Rigorous exp enclosure on 0<=a<=2, using a geometric tail."""
    n = 12
    hi = a[1]
    assert 0 <= a[0] <= hi < n + 2
    tail = hi ** (n + 1) / factorial(n + 1) / (1 - hi / (n + 2))
    return taylor(a[0], n), taylor(hi, n) + tail


def scalar_reject(box):
    A, r = box
    E = exp_interval(A)
    R = iadd((Q(1), Q(1)), r)
    K = (K_STAR, K_STAR)
    # d>= (1+r)(exp(A)-1)-A and d<K*r<=K_STAR*r.
    activation = isub(isub(imul(R, isub(E, (Q(1), Q(1)))), A), imul(K, r))
    if activation[0] >= 0:
        return True
    # C<=(K G)<K_STAR*(A+A^2/4), while C>=(1+r)exp(A).
    G = iadd(A, imul((Q(1, 4), Q(1, 4)), imul(A, A)))
    clearance = isub(imul(R, E), imul(K, G))
    return clearance[0] >= 0


def scalar():
    # Analytic initial bounds A>1/4, A<7/4, r<11.
    f_endpoint = KAPPA * (Q(1, 4) + Q(1, 4) ** 2 / 4) - (1 + Q(1, 4))
    assert f_endpoint < 0
    assert taylor(Q(7, 4)) > 1 + K_STAR
    r_numerator = KAPPA * (Q(7, 4) + Q(7, 4) ** 2 / 4)
    assert 1 + r_numerator / (1 + Q(1, 4)) < 12
    print("SCALAR initial bounds PASS A>1/4, A<7/4, r<11", flush=True)

    candidate = (A_BOX, R_BOX)
    todo = [((Q(0), Q(2)), (Q(0), Q(16)))]
    visited = rejected = retained = 0
    unresolved = []
    start = time.time()
    while todo:
        box = todo.pop()
        visited += 1
        (al, ah), (rl, rh) = box
        if (al >= A_BOX[0] and ah <= A_BOX[1]
                and rl >= R_BOX[0] and rh <= R_BOX[1]):
            retained += 1
            continue
        if scalar_reject(box):
            rejected += 1
            continue
        widths = (ah - al, 2 * (rh - rl))
        if max(widths) < Q(1, 1000000):
            unresolved.append(box)
            continue
        if widths[0] >= widths[1]:
            mid = (al + ah) / 2
            todo.append(((al, mid), (rl, rh)))
            todo.append(((mid, ah), (rl, rh)))
        else:
            mid = (rl + rh) / 2
            todo.append(((al, ah), (rl, mid)))
            todo.append(((al, ah), (mid, rh)))
        if visited > 100000:
            raise RuntimeError("scalar pilot exceeded 100000 boxes")
    assert not unresolved, unresolved[:2]
    if (visited,rejected,retained)!=(1975,837,151):
        raise ArithmeticError("unexpected scalar replay counts")
    print("PASS scalar", visited, rejected, retained)
    print("SCALAR BOX A", A_BOX, "r", R_BOX, "x", X_BOX, flush=True)
    print("SCALAR q_min", Q_MIN, float(Q_MIN),
          "ai_upper", 1 - Q_MIN, float(1 - Q_MIN), flush=True)




scalar()
"""Exact finite-hazard restrictions for a sub-milestone minimizing diagonal."""
from fractions import Fraction as Q

K = K_STAR
MESH = 4096


def candidates(hazard_floor=None, radius_min=None, radius_max=None):
    """Yield hazard-sum slabs not excluded by the indicated constraints."""
    for k in range(MESH // 4, 7 * MESH // 4):
        alo, ahi = Q(k, MESH), Q(k + 1, MESH)
        reciprocal_survival = (1 - alo / 7)**-7
        gain_upper = ahi + Q(3, 14) * ahi**2
        if hazard_floor is not None:
            b = hazard_floor
            if ahi < b:
                continue
            assert b >= ahi / 7
            reciprocal_survival = max(
                reciprocal_survival,
                1 / ((1 - b) * (1 - (max(alo, b) - b) / 6)**6),
            )
            gain_upper = min(gain_upper, ahi + (ahi**2 - b**2 - (ahi - b)**2 / 6) / 4)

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


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    remaining = list(candidates())
    alo, ahi = remaining[0][0], remaining[-1][1]
    assert len(remaining) == 2542
    assert (alo, ahi) == (Q(647, 2048), Q(959, 1024))
    assert not list(candidates(hazard_floor=Q(37, 100)))
    assert not list(candidates(radius_max=Q(31, 2000)))
    assert not list(candidates(radius_min=Q(2, 5)))
    print("PASS finite hazard gate", len(remaining), "A bounds", alo, ahi)
    print("PASS a_i < 37/100, 31/2000 < r < 2/5")



main()
"""Sharper scalar restrictions from the normalized diagonal tree flow."""

from fractions import Fraction as Q



MESH = 512
A_MIN, A_MAX = Q(647, 2048), Q(959, 1024)
R_MIN, R_MAX = Q(31, 2000), Q(2, 5)


def slabs(lo, hi):
    """Closed mesh slabs covering a nondegenerate interval."""
    for cell in range(lo * MESH // 1, -(-hi * MESH // 1)):
        yield max(lo, Q(cell, MESH)), min(hi, Q(cell + 1, MESH))


def gain_upper(A, r):
    """Four-panel trapezoid upper bound on the integral gain estimate."""
    points = [A * Q(i, 4) for i in range(5)]
    values = [p*p/(r+p) for p in points]
    integral = A * (values[0] + 2*sum(values[1:4]) + values[4]) / 8
    return A + Q(5, 12)*integral


def root_weight_lower(alo, ahi, rhi, squares):
    """Four midpoint rectangles plus the finite left-rectangle debit."""
    integral = alo / 4 * sum(1/(rhi + alo*Q(2*i + 1, 8)) for i in range(4))
    return integral + squares / (2*(rhi + ahi)**2)


def candidate_boxes(hazard_floor=None):
    for alo, ahi in slabs(A_MIN, A_MAX):
        P = (1 - alo/7)**-7
        old_gain = ahi + Q(3, 14)*ahi**2
        squares = alo**2 / 7
        if hazard_floor is not None:
            b = hazard_floor
            if ahi < b:
                continue
            assert b >= ahi / 7
            P = max(P, 1/((1-b)*(1-(max(alo, b)-b)/6)**6))
            old_gain = min(old_gain, ahi + (ahi**2-b**2-(ahi-b)**2/6)/4)
            squares = max(squares, b**2+(max(alo, b)-b)**2/6)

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


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    boxes = list(candidate_boxes())
    assert len(boxes) == 13257
    alo = min(box[0] for box in boxes)
    ahi = max(box[1] for box in boxes)
    assert (alo, ahi) == (Q(177, 512), Q(403, 512))
    assert min(box[2] for box in boxes) > Q(19, 1000)
    assert max(box[3] for box in boxes) == Q(15, 64)
    assert not list(candidate_boxes(hazard_floor=Q(3, 10)))
    print("PASS diagonal flow gate", len(boxes), "A", alo, ahi)
    print("PASS a_i < 3/10, 19/1000 < r <= 15/64")



main()
