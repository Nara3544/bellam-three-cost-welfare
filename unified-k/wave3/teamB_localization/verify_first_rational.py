#!/usr/bin/env python3
"""Exact rational box check for FIRST_SIGN.md and verify_first_sign.cpp.

Run with Python 3: python3 -B verify_first_rational.py
No floating-point arithmetic is used, including for the splitting threshold.
"""

from fractions import Fraction as Q
from functools import lru_cache
import sys

ZERO = Q(0)
ONE = Q(1)
KAPPA = Q(91, 20)
TOL = Q(1, 1_000_000)


@lru_cache(maxsize=8192)
def exp_lower(x):
    """Degree-ten Taylor lower bound for exp(x), for x >= 0."""
    if x < 0:
        raise ValueError("negative exponential argument")
    s = ONE
    for i in range(10, 0, -1):
        s = ONE + x * s / i
    return s


@lru_cache(maxsize=8192)
def log_terms(x):
    """Shared atanh-series terms for log(1+x), for x >= 0."""
    if x < 0:
        raise ValueError("negative logarithm argument")
    y = x / (2 + x)
    z = y * y
    s = ZERO
    for i in range(31, 0, -2):
        s = Q(1, i) + z * s
    return y, z, s


@lru_cache(maxsize=8192)
def log_lower(x):
    """Truncation through degree 31 is a lower bound (all terms are nonnegative)."""
    y, _, s = log_terms(x)
    return 2 * y * s


@lru_cache(maxsize=8192)
def log_upper(x):
    """Bound the tail after degree 31 by its geometric majorant."""
    y, z, s = log_terms(x)
    return 2 * y * (s + z**16 / (33 * (1 - z)))


# Endpoint pairs are needed only for the radial expressions with no fixed
# monotonic direction. Every operation chooses the exact directing endpoints.
def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def sub(x, y):
    return x[0] - y[1], x[1] - y[0]


def mul(x, y):
    products = (x[0] * y[0], x[0] * y[1], x[1] * y[0], x[1] * y[1])
    return min(products), max(products)


def div(x, y):
    if y[0] <= 0:
        raise ArithmeticError("nonpositive interval denominator")
    return mul(x, (ONE / y[1], ONE / y[0]))


def product_lower(k_lo, k_hi, s_lo, s_hi):
    """Lower endpoint of K*S, collecting K before choosing its endpoint."""
    return min(k_lo * s_lo, k_lo * s_hi, k_hi * s_lo, k_hi * s_hi)


def check(box):
    """Return True exactly when this box is excluded or its sign is proved."""
    (a_lo, a_hi), (r_lo, r_hi), (u_lo, u_hi) = box

    # Feasible points have u <= A and u < 1.
    if u_lo > a_hi or u_lo >= 1:
        return True

    # exp(A-u)/(1-u) increases in u on the feasible slice. Its minimum
    # therefore uses u_lo and A=max(a_lo,u_lo); c and d lower-bound C and delta.
    t = exp_lower(max(ZERO, a_lo - u_lo)) / (ONE - u_lo)
    c = (ONE + r_lo) * t
    d = max(a_lo * a_lo / 2, (ONE + r_lo) * (t - ONE) - a_hi)

    # Strict activation delta < K*r and C <= K*(A+A^2/4), with K <= kappa.
    if d > KAPPA * r_hi or c > KAPPA * (a_hi + a_hi * a_hi / 4):
        return True

    # All subsequent directed divisions require these strict box interiors.
    if r_lo <= 0 or u_hi >= 1:
        return False

    R_lo = r_lo + u_lo
    R_hi = r_hi + u_hi

    # L=u/r+log((r+A)/R) <= H. The logarithm decreases in r and u,
    # and increases in A, giving these lower and upper arguments.
    log_arg_lo = max(ZERO, a_lo - u_hi) / R_hi
    log_arg_hi = (a_hi - u_lo) / R_lo
    L = u_lo / r_hi + log_lower(log_arg_lo)
    log_hi = log_upper(log_arg_hi)

    # The integral in g=A+integral is increasing in A, decreasing in
    # u, and decreasing in r. Evaluate its closed form at (a_hi,u_lo,r_lo).
    tail = ((a_hi * a_hi - u_lo * u_lo) / 4
            - r_lo * (a_hi - u_lo) / 2
            + r_lo * r_lo * log_hi / 2)
    g = a_hi + tail

    # K=(C+delta*H)/G >= (c+d*L)/g; exclude K>kappa.
    k_numerator = c + d * L
    if k_numerator > KAPPA * g:
        return True

    # A uniform upper B for L+(g-A)/r, followed by the three H bounds.
    B = u_hi / r_lo + log_hi + tail / r_lo
    h = min(
        a_hi / r_lo,
        (KAPPA * g - c) / d,
        B + max(ZERO, KAPPA * g - c - d * B)
        / (d + c * (ONE + B) * R_lo * R_lo),
    )
    if h < L:
        return True

    T = (KAPPA * g + (ONE + r_hi + a_hi) * h) / (ONE + r_lo)
    e = max(ZERO, a_lo - R_hi * h + u_lo * u_lo / r_hi)
    k_lo = k_numerator / g
    V = max(ZERO, h - u_lo / r_hi)

    # Q with the K term collected separately. Every substitute below is
    # directed: lower d,e and upper T,V,R where the proof requires them.
    base = d * V / R_hi - T
    root_first = d * (ONE + R_lo) / (r_hi * r_hi)
    excess = d * e * (ONE + 2 * u_lo) / (R_hi * R_hi)
    first = base + root_first - KAPPA * (ONE + V) + excess
    if first > 0:
        return True

    if k_lo > KAPPA:
        return True

    # Second bound: K*((1+e)/R-1-V), with the sign of the coefficient
    # deciding whether K_lo or kappa directs the product.
    s_lo = (ONE + e) / R_hi - ONE - V
    s_hi = (ONE + e) / R_lo - ONE - V
    second = (base + d * R_lo / (r_hi * r_hi) - T / (ONE - u_hi)
              + product_lower(k_lo, KAPPA, s_lo, s_hi))
    if second > 0:
        return True

    # Third bound: K*(1/R-V), plus the directed upper T fraction.
    s_lo = ONE / R_hi - V
    s_hi = ONE / R_lo - V
    third = (base
             - T * (ONE + R_hi) / ((ONE - u_hi) * (ONE + e))
             + product_lower(k_lo, KAPPA, s_lo, s_hi)
             + excess)
    if third > 0:
        return True

    # Radial rejection. Here g is the proved upper enclosure of G and
    # Z=kappa*g-1-r-A >= delta*(1+H).
    a = (a_lo, a_hi)
    r = (r_lo, r_hi)
    u = (u_lo, u_hi)
    R = (R_lo, R_hi)
    one = (ONE, ONE)
    g_interval = (g, g)
    Z = (KAPPA * g - ONE - r_hi - a_hi,
         KAPPA * g - ONE - r_lo - a_lo)

    slope = add(
        sub(div(one, R), div(div(mul(u, u), r), R)),
        div(one, add(r, a)),
    )
    J = add(
        sub(slope, div(mul(mul(u, u), add(one, g_interval)),
                       mul(mul(r, r), R))),
        div(a, mul(R, add(r, a))),
    )
    if Z[0] <= 0 or J[0] <= 0:
        return False

    z = mul(Z, J)
    y = div(a, add(one, r))
    lhs = sub(mul(Z, sub(slope, div(one, add(one, r)))), one)
    v = ONE + h

    # If z/y >= v^2 throughout, z/v+y*v decreases up to v=1+h;
    # otherwise use AM-GM via lhs^2 < 4*z*y.
    if z[0] - y[1] * v * v >= 0:
        return lhs[1] - z[0] / v - y[0] * v < 0
    return lhs[1] < 0 or lhs[1] * lhs[1] - 4 * z[0] * y[0] < 0


def main():
    initial = ((Q(1, 4), Q(2)), (ZERO, Q(4)), (ZERO, ONE))
    todo = [initial]
    count = 0

    while todo:
        box = todo.pop()
        count += 1
        if check(box):
            continue

        (a_lo, a_hi), (r_lo, r_hi), (u_lo, u_hi) = box
        widths = (a_hi - a_lo, 3 * (r_hi - r_lo), Q(3, 2) * (u_hi - u_lo))
        if max(widths) < TOL:
            print("FAIL", "box=", box, "visited=", count)
            return 1

        # Push right then left so traversal order agrees with the C++ recursion.
        if widths[0] >= widths[1] and widths[0] >= widths[2]:
            mid = (a_lo + a_hi) / 2
            todo.append(((mid, a_hi), (r_lo, r_hi), (u_lo, u_hi)))
            todo.append(((a_lo, mid), (r_lo, r_hi), (u_lo, u_hi)))
        elif widths[1] >= widths[2]:
            mid = (r_lo + r_hi) / 2
            todo.append(((a_lo, a_hi), (mid, r_hi), (u_lo, u_hi)))
            todo.append(((a_lo, a_hi), (r_lo, mid), (u_lo, u_hi)))
        else:
            mid = (u_lo + u_hi) / 2
            todo.append(((a_lo, a_hi), (r_lo, r_hi), (mid, u_hi)))
            todo.append(((a_lo, a_hi), (r_lo, r_hi), (u_lo, mid)))

    print("PASS", count)
    return 0


if __name__ == "__main__":
    sys.exit(main())
