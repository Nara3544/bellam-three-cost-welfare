#!/usr/bin/env python3
"""Polynomial construction and box geometry for eight-cost coarse localization.

Builds the A1 forced-majorant polynomial H_K at odds K = k_prime/t, converts
to an exact integer Bernstein tensor, and defines the exempted central box.

All arithmetic in the certificate path is exact integer.  Floats appear only
in diagnostic printouts.  Run with assertions enabled (python3 -B).
"""
import sys
from math import comb, prod

import numpy as np

sys.dont_write_bytecode = True

if not __debug__:
    raise RuntimeError("enable assertions; never run with -O")


# ---------------------------------------------------------------------------
# Sparse multivariate polynomial over unbounded integers (from a1_diagonal_lower.py)
# ---------------------------------------------------------------------------

class P:
    """Sparse multivariate polynomial over unbounded integers."""
    n = 8

    def __init__(self, value):
        if isinstance(value, int):
            self.d = {(0,) * self.n: value} if value else {}
        elif isinstance(value, dict):
            self.d = value
        else:
            self.d = value.d

    @classmethod
    def var(cls, i):
        return cls({tuple(int(j == i) for j in range(cls.n)): 1})

    def __mul__(self, other):
        d = {}
        for a, b in self.d.items():
            for x, y in P(other).d.items():
                k = tuple(u + v for u, v in zip(a, x))
                d[k] = d.get(k, 0) + b * y
        return P({k: v for k, v in d.items() if v})

    def __add__(self, other):
        d = self.d.copy()
        for k, v in P(other).d.items():
            d[k] = d.get(k, 0) + v
        return P({k: v for k, v in d.items() if v})

    def __sub__(self, other):
        return self + P(other) * (-1)

    def __rsub__(self, other):
        return P(other) - self

    __radd__ = __add__
    __rmul__ = __mul__


def build_diagonal(m, k_prime, t):
    """Build t * [1 - q*sum W_i*h(U_i)] * prod D_i as sparse polynomial.

    Identical to a1_diagonal_lower.build_diagonal.  Variables are
    (a_1, ..., a_m, s) with x = 1 - s.
    """
    P.n = m + 1
    a = [P.var(i) for i in range(m)]
    s = P.var(m)
    Y = 1 - s
    W, D, Z = [], [], []
    S = P(0)
    q = P(1)
    for j in range(m):
        D.append(1 - Y + S)
        W.append(a[j] * Y)
        S = S + W[-1]
        Z.append(1 - Y + S)
        q = q * (1 - a[j])
    M = 1 - q * (1 + S)
    L = t * M
    R = [W[0] * L]
    B = P(t)
    for j in range(m):
        B = B - q * k_prime * W[j] * (1 + sum(a[:j]))
        if j < m - 1:
            U = L * a[j] * sum(W[j + 1:])
            L = L * (1 - a[j]) + q * k_prime * a[j] * Z[j]
            R.append(U + W[j + 1] * L)
    H = B
    E = P(1)
    for j in range(m):
        H = H * D[j] + E * R[j]
        E = E * D[j]
    return H


# ---------------------------------------------------------------------------
# Exact Bernstein tensor conversion (from a1_diagonal_lower.py)
# ---------------------------------------------------------------------------

def exact_tensor(F, max_bits=60):
    """Convert sparse polynomial to normalized Bernstein tensor.

    Uses signed int64 arrays with pre-contraction row-sum guards.  Scaling
    and subdivision round downward (outward for lower bounds).  The parameter
    max_bits controls the scaling target: coefficients are scaled so the
    maximum magnitude is at most 2^max_bits.
    """
    deg = tuple(max(z) for z in zip(*F.d))
    if prod(max(comb(n, i) for i in range(n + 1)) for n in deg) >= 2**61:
        raise OverflowError("factors")
    X = np.zeros(tuple(d + 1 for d in deg), dtype=np.int64)
    K, V = zip(*F.d.items())
    if max(abs(y) for y in V) >= 2**62:
        raise OverflowError("coefficients")
    X[tuple(np.array(K).T)] = V
    factors = np.ones_like(X)
    for i, n in enumerate(deg):
        C = np.array(
            [[comb(n - j, k - j) if k >= j else 0
              for j in range(n + 1)] for k in range(n + 1)],
            dtype=np.int64,
        )
        if int(abs(X).max()) * int(C.sum(axis=1).max()) >= 2**63:
            raise OverflowError("basis conversion")
        X = np.moveaxis(np.tensordot(C, X, axes=(1, i)), 0, i)
        np.moveaxis(factors, i, -1)[:] *= np.array(
            [comb(n, j) for j in range(n + 1)], dtype=np.int64
        )
    target = 2**max_bits
    u = min(
        target // (int((abs(X) // factors).max()) + 1),
        (2 * target) // int(factors.max()),
    )
    if u <= 0:
        raise ArithmeticError("zero scale")
    Z = (X // factors) * u + ((X % factors) * u) // factors
    return Z


# ---------------------------------------------------------------------------
# Outward-rounded de Casteljau subdivision
# ---------------------------------------------------------------------------

def split(B, j):
    """Outward lower de Casteljau at one half, along axis j.

    Both children have the same shape as the parent.  All updates round
    downward (//2 on sums), so child coefficients are lower bounds for the
    polynomial on the respective half-box.
    """
    X = np.moveaxis(B, j, 0)
    L, R = X.copy(), X.copy()
    for k in range(1, len(X)):
        X = (X[1:] + X[:-1]) // 2
        L[k], R[-1 - k] = X[0], X[-1]
    return np.moveaxis(L, 0, j), np.moveaxis(R, 0, j)


# ---------------------------------------------------------------------------
# Box geometry: dyadic boxes tracked exactly
# ---------------------------------------------------------------------------

class BoxGeometry:
    """Tracks dyadic sub-boxes of [0,1]^n and the exempted central box.

    All box coordinates are integer numerators at a FIXED denominator
    2^grid_bits (the same grid for root, children, and exempted bounds).
    A split along an axis replaces [lo, hi] by [lo, mid] and [mid, hi]
    where mid = (lo+hi)/2; this requires lo+hi even (exact dyadic split).
    The recursion depth is tracked separately and is not tied to the grid.
    """

    def __init__(self, n, center, radius, grid_bits=40):
        """center, radius: sequences of n Fractions (physical coordinates)."""
        from fractions import Fraction as Q
        self.n = n
        self.grid_bits = grid_bits
        self.grid_den = 1 << grid_bits
        self.center = [Q(c) for c in center]
        self.radius = [Q(r) for r in radius]
        # Exempted box bounds on the grid (inward rounded: ceil lo, floor hi).
        self.exempt_lo = []
        self.exempt_hi = []
        for c, r in zip(self.center, self.radius):
            lo = c - r
            hi = c + r
            self.exempt_lo.append(
                -((-lo.numerator * self.grid_den) // lo.denominator)
            )
            self.exempt_hi.append(
                hi.numerator * self.grid_den // hi.denominator
            )
        # Clamp exempted box to [0, grid_den].
        self.exempt_lo = [max(0, v) for v in self.exempt_lo]
        self.exempt_hi = [min(self.grid_den, v) for v in self.exempt_hi]

    def root_box(self):
        """Return (lo, hi) for the root box [0,1]^n on the grid."""
        return ((0,) * self.n, (self.grid_den,) * self.n)

    def split_box(self, lo, hi, axis):
        """Split box along axis at the midpoint.

        Returns (lo_L, hi_L, lo_R, hi_R).  Raises ArithmeticError if the
        split is not exact on the grid (lo+hi odd along the split axis).
        """
        s = lo[axis] + hi[axis]
        if s % 2 != 0:
            raise ArithmeticError(
                f"inexact split axis {axis}: lo={lo[axis]} hi={hi[axis]}"
            )
        mid = s // 2
        lo_L = list(lo); hi_L = list(hi)
        lo_R = list(lo); hi_R = list(hi)
        hi_L[axis] = mid
        lo_R[axis] = mid
        return tuple(lo_L), tuple(hi_L), tuple(lo_R), tuple(hi_R)

    def box_contains_exempt(self, lo, hi):
        """True if the box is fully inside the exempted central box.

        All coordinates share the same grid denominator, so this is a
        direct integer comparison.
        """
        for i in range(self.n):
            if lo[i] < self.exempt_lo[i] or hi[i] > self.exempt_hi[i]:
                return False
        return True

    def box_intersects_exempt(self, lo, hi):
        """True if the box intersects the exempted central box."""
        for i in range(self.n):
            if hi[i] <= self.exempt_lo[i] or lo[i] >= self.exempt_hi[i]:
                return False
        return True

    def box_to_physical(self, lo, hi):
        """Convert grid box to physical coordinate pairs (for display)."""
        from fractions import Fraction as Q
        return tuple(
            (Q(lo[i], self.grid_den), Q(hi[i], self.grid_den))
            for i in range(self.n)
        )

    def max_split_depth(self, lo, hi):
        """Maximum number of further exact splits along any axis."""
        best = 0
        for i in range(self.n):
            w = hi[i] - lo[i]
            d = 0
            while w > 1 and w % 2 == 0:
                w //= 2
                d += 1
            best = max(best, d)
        return best


# ---------------------------------------------------------------------------
# A2 CENTER and default exempted box for the eight-cost diagonal
# ---------------------------------------------------------------------------

def default_center():
    """Return the A2 CENTER in (a_1..a_7, s) coordinates as Fractions."""
    from fractions import Fraction as Q
    from a2_hessian import CENTER
    # CENTER has 8 entries: 7 hazards + x.  Polynomial variable 8 is s = 1-x.
    result = [Q(v) for v in CENTER[:7]]
    result.append(1 - Q(CENTER[7]))
    return tuple(result)


def rounded_center_4dp():
    """The rounded center used by forced_limit.py (4 decimal places)."""
    from fractions import Fraction as Q
    from a2_hessian import CENTER
    result = [Q(round(v * 10000), 10000) for v in CENTER[:7]]
    result.append(1 - Q(round(CENTER[7] * 10000), 10000))
    return tuple(result)


def make_default_geometry(m=7, radius=None, grid_bits=40, center=None):
    """Create BoxGeometry for the eight-cost diagonal.

    Variables are (a_1, ..., a_m, s).  The exempted box is centered at the
    A2 CENTER (or the 4-dp rounded version) with the given per-coordinate
    radius (a single Fraction or a sequence of m+1 Fractions).
    """
    from fractions import Fraction as Q
    n = m + 1
    if center is None:
        center = rounded_center_4dp()
    if radius is None:
        radius = Q(1, 50)  # 0.02 per coordinate
    if isinstance(radius, Q):
        radius = [radius] * n
    return BoxGeometry(n, center, radius, grid_bits)
