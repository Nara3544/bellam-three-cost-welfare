#!/usr/bin/env python3
"""C1: Fixed-ratio subregion certificates via direct Fraction build.

Builds the polynomial directly with all profit ratios fixed to c = rn/rd,
using Fraction arithmetic during construction, then clears denominators
to obtain an integer polynomial for the Bernstein certificate.

This avoids the slow full 11-variable build + substitution approach.

Usage: python3 c1_verify_frac_ratio.py <r> <rn> <rd>
"""
import sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "seven-cost"))
from math import comb, prod, gcd
from fractions import Fraction
import numpy as np
import verify_inactive_multiple as vm

P = vm.P


class FP:
    """Sparse multivariate polynomial with Fraction coefficients."""
    def __init__(self, value):
        if isinstance(value, (int, Fraction)):
            self.d = {(0,) * FP.n: Fraction(value)} if value else {}
        elif isinstance(value, dict):
            self.d = value
        else:
            self.d = value.d

    @staticmethod
    def var(i):
        return FP({tuple(int(j == i) for j in range(FP.n)): Fraction(1)})

    def __mul__(self, other):
        d = {}
        for a, b in self.d.items():
            for x, y in FP(other).d.items():
                k = tuple(u + v for u, v in zip(a, x))
                d[k] = d.get(k, Fraction(0)) + b * y
        return FP({k: v for k, v in d.items() if v})

    def __add__(self, other):
        d = self.d.copy()
        for k, v in FP(other).d.items():
            d[k] = d.get(k, Fraction(0)) + v
        return FP({k: v for k, v in d.items() if v})

    def __sub__(self, other):
        return self + FP(other) * Fraction(-1)

    def __rsub__(self, other):
        return FP(other) - self

    __radd__ = __add__
    __rmul__ = __mul__


def build_frac(r, rn, rd, k=454362, t=100000, total_positive=7):
    """Build k=8 polynomial with all ratios = rn/rd using Fraction arithmetic.

    Variables: a_1..a_r (indices 0..r-1), s (index r), h (index r+1).
    Total: r+2 variables.
    """
    FP.n = r + 2
    c = Fraction(rn, rd)
    a = [FP.var(i) for i in range(r)]
    s = FP.var(r)
    h = FP.var(r + 1)
    Y, A, q, w = FP(1) - s, FP(0), FP(1), h * s
    Z = []
    for i in range(r):
        E = FP(1) - Y + A - w
        U = FP(1) - q * Y
        G = A - Y + q * Y
        Z.append((E, U, G, Y * a[i]))
        q = q * (FP(1) - a[i])
        A = A + a[i] * Y
        if i < r - 1:
            Y = Y * c
    M = FP(1) - q * (FP(1) + A - w)
    B = FP(t) - q * k * A
    j = total_positive - r
    num, den = j ** (j + 1), (j + 1) ** (j + 1)
    B = B * M * t * den
    D = B * prod(E for E, *_ in Z)
    for i, (E, U, G, W) in enumerate(Z):
        R = FP(t) * M - q * (k + t) * G
        R = R * M * t * den + num * q * w * k * (FP(t) * M - q * k * (FP(1) - h) * U)
        D = D + W * R * prod(row[0] for j2, row in enumerate(Z) if j2 != i)
    return D


def frac_to_int_poly(fp_poly):
    """Convert Fraction-coefficient polynomial to integer-coefficient P.

    Multiplies by LCM of all denominators to clear fractions.
    Returns (P_poly, scale_factor) where P_poly has integer coefficients.
    """
    # Find LCM of all denominators
    lcm = 1
    for v in fp_poly.d.values():
        lcm = lcm * v.denominator // gcd(lcm, v.denominator)
    # Convert to integer coefficients
    int_d = {}
    for mono, v in fp_poly.d.items():
        int_val = v * lcm
        assert int_val.denominator == 1, f"Non-integer after scaling: {int_val}"
        int_d[mono] = int_val.numerator
    P.n = FP.n
    result = P({})
    result.d = {m: v for m, v in int_d.items() if v}
    return result, lcm


def bernstein_lower_uniform(poly):
    """Bernstein lower-bound conversion via tensor contraction."""
    n_vars = P.n
    deg = tuple(max(m[j] for m in poly.d) for j in range(n_vars))
    shape = tuple(n + 1 for n in deg)
    scale = sum(abs(v) for v in poly.d.values())
    if scale <= 0:
        raise ArithmeticError("zero polynomial")
    basis = []
    for n in deg:
        basis.append(np.array([[comb(n - j, k - j) if k >= j else 0
                                for j in range(n + 1)]
                               for k in range(n + 1)], dtype=object))
    factors = [np.array([comb(deg[ax], k) for k in range(deg[ax] + 1)], dtype=object)
               for ax in range(n_vars)]
    x = np.zeros(shape, dtype=object)
    for mono, v in poly.d.items():
        x[mono] += v
    for ax in range(n_vars):
        x = np.moveaxis(np.tensordot(basis[ax], x, axes=(1, ax)), 0, ax)
    div = np.ones(shape, dtype=object)
    for ax in range(n_vars):
        f = factors[ax]
        shape_ax = [1] * n_vars
        shape_ax[ax] = len(f)
        div *= f.reshape(shape_ax)
    low = (x * (2**62 - 1)) // (div * scale)
    if low.min() < -(2**62) or low.max() > 2**62:
        raise OverflowError(f"coeff overflow: min={low.min()} max={low.max()}")
    return np.asarray(low, dtype=np.int64)


def split(B, j):
    X = np.moveaxis(B, j, 0)
    L, R = X.copy(), X.copy()
    for k in range(1, len(X)):
        X = (X[1:] + X[:-1]) // 2
        L[k], R[-1 - k] = X[0], X[-1]
    return np.moveaxis(L, 0, j), np.moveaxis(R, 0, j)


def proof(b, depth=0):
    if b.min() >= 0:
        return 1, depth
    if depth >= 200:
        raise ArithmeticError("undecided cube")
    opts = []
    for axis in range(b.ndim):
        l, r = split(b, axis)
        opts.append((int(min(0, l.min())) + int(min(0, r.min())),
                     -int(np.count_nonzero(l < 0) + np.count_nonzero(r < 0)),
                     axis, l, r))
    *_, axis, l, r = max(opts, key=lambda x: x[:3])
    n, d = proof(l, depth + 1)
    m, e = proof(r, depth + 1)
    return n + m, max(d, e)


def check_frac_ratio(r, rn, rd, k=454362, t=100000, total_positive=7):
    t0 = time.time()
    fp_poly = build_frac(r, rn, rd, k, t, total_positive)
    t1 = time.time()
    poly, lcm = frac_to_int_poly(fp_poly)
    t2 = time.time()
    deg = tuple(max(m[j] for m in poly.d) for j in range(P.n))
    print(f"r={r} ratio={rn}/{rd} k={k} j={total_positive-r}: "
          f"monomials={len(poly.d)} deg={deg} lcm={lcm} "
          f"build={t1-t0:.2f}s convert={t2-t1:.2f}s", flush=True)
    b = bernstein_lower_uniform(poly)
    t3 = time.time()
    print(f"  Bernstein shape={b.shape} min={b.min()} conv={t3-t2:.2f}s", flush=True)
    count, md = proof(b)
    t4 = time.time()
    print(f"  PASS r={r} ratio={rn}/{rd} leaves={count} maxdepth={md} "
          f"proof={t4-t3:.2f}s total={t4-t0:.2f}s", flush=True)
    return count, md


if __name__ == "__main__":
    r = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    rn = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    rd = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    check_frac_ratio(r, rn, rd)
