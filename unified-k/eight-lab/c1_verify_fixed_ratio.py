#!/usr/bin/env python3
"""C1: Fixed-ratio subregion certificates for k=8 INACTIVE-MULTIPLE.

Fixes ALL profit ratios to a common constant c = rn/rd, reducing the
polynomial from 2r+1 variables to r+2. c=1 is the flat/diagonal case.

Method: build the full polynomial with free ratio variables, then
substitute each ratio variable with rn/rd by scaling monomial coefficients
by rn^d * rd^(max_d - d) where d is the monomial's total ratio degree.
This clears all denominators while preserving nonnegativity (rd > 0).

Usage: python3 c1_verify_fixed_ratio.py <r> <rn> <rd>
  e.g. python3 c1_verify_fixed_ratio.py 5 1 1   (ratios = 1, flat)
       python3 c1_verify_fixed_ratio.py 5 3 4   (ratios = 3/4)
       python3 c1_verify_fixed_ratio.py 5 1 2   (ratios = 1/2)
"""
import sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "seven-cost"))
from math import comb, prod
import numpy as np
import verify_inactive_multiple as vm

P = vm.P


def build_full(r, k, t, total_positive):
    """Build the full 2r+1 variable polynomial (same as seven-cost build)."""
    P.n = 2 * r + 1
    a = [P.var(i) for i in range(r)]
    s = P.var(r)
    h = P.var(2 * r)
    Y, A, q, w = 1 - s, P(0), P(1), h * s
    Z = []
    for i in range(r):
        E = 1 - Y + A - w
        U = 1 - q * Y
        G = A - Y + q * Y
        Z.append((E, U, G, Y * a[i]))
        q *= 1 - a[i]
        A += a[i] * Y
        if i < r - 1:
            Y *= P.var(r + 1 + i)
    M = 1 - q * (1 + A - w)
    B = t - q * k * A
    j = total_positive - r
    num, den = j ** (j + 1), (j + 1) ** (j + 1)
    B = B * M * t * den
    D = B * prod(E for E, *_ in Z)
    for i, (E, U, G, W) in enumerate(Z):
        R = t * M - q * (k + t) * G
        R = R * M * t * den + num * q * w * k * (t * M - q * k * (1 - h) * U)
        D += W * R * prod(row[0] for j2, row in enumerate(Z) if j2 != i)
    return D


def substitute_ratios(poly, r, rn, rd):
    """Substitute all ratio variables (indices r+1..2r-1) with rn/rd.

    Returns a new polynomial in r+2 variables (a's, s, h) with integer
    coefficients, multiplied by rd^max_d to clear denominators.
    """
    ratio_axes = list(range(r + 1, 2 * r))
    # First pass: find max total ratio degree
    max_d = 0
    for mono in poly.d:
        d = sum(mono[ax] for ax in ratio_axes)
        max_d = max(max_d, d)
    # Second pass: substitute and clear denominators
    reduced = {}
    for mono, v in poly.d.items():
        d = sum(mono[ax] for ax in ratio_axes)
        coeff = v * (rn ** d) * (rd ** (max_d - d))
        if coeff == 0:
            continue
        # Map old indices to new: 0..r (a's+s), then h at old index 2r -> new r+1
        new_mono = tuple(list(mono[:r + 1]) + [mono[2 * r]])
        reduced[new_mono] = reduced.get(new_mono, 0) + coeff
    P.n = r + 2
    result = P({})
    result.d = {m: v for m, v in reduced.items() if v}
    return result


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


def check_fixed_ratio(r, rn, rd, k=454362, t=100000, total_positive=7):
    t0 = time.time()
    full = build_full(r, k, t, total_positive)
    poly = substitute_ratios(full, r, rn, rd)
    t1 = time.time()
    deg = tuple(max(m[j] for m in poly.d) for j in range(P.n))
    print(f"r={r} ratio={rn}/{rd} k={k} j={total_positive-r}: "
          f"monomials={len(poly.d)} deg={deg} build={t1-t0:.2f}s", flush=True)
    b = bernstein_lower_uniform(poly)
    t2 = time.time()
    print(f"  Bernstein shape={b.shape} min={b.min()} conv={t2-t1:.2f}s", flush=True)
    count, md = proof(b)
    t3 = time.time()
    print(f"  PASS r={r} ratio={rn}/{rd} leaves={count} maxdepth={md} "
          f"proof={t3-t2:.2f}s total={t3-t0:.2f}s", flush=True)
    return count, md


if __name__ == "__main__":
    r = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    rn = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    rd = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    check_fixed_ratio(r, rn, rd)
