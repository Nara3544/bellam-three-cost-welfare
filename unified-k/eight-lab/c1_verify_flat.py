#!/usr/bin/env python3
"""C1: Eight-cost INACTIVE-MULTIPLE certificate on the flat-profit subregion.

Subregion: all profit ratios Y_{i+1}/Y_i = 1 (the diagonal/flat case),
reducing the r=5 polynomial from 11 variables to 7 (a_1..a_5, s, h).

Eight-cost constants: K_+ = 454362/100000, j = 7 - r = 2 (exactly two
inactive positive costs), r = 5 active.

Method: identical to seven-cost verify_inactive_multiple.py — exact integer
Bernstein coefficient conversion with outward rounding (tensor contraction),
then de Casteljau bisection until all coefficients are nonnegative.
Pure stdlib + NumPy, zero floats in the certificate.
"""
import sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "seven-cost"))
from math import comb, prod
import numpy as np
import verify_inactive_multiple as vm

P = vm.P


def build_k8_flat(r, k=454362, t=100000, total_positive=7):
    """k=8 polynomial with all profit ratios fixed to 1 (flat/diagonal).

    Variables: a_1..a_r (indices 0..r-1), s (index r), h (index r+1).
    Total variables: r+2.
    """
    P.n = r + 2
    a = [P.var(i) for i in range(r)]
    s = P.var(r)
    h = P.var(r + 1)
    Y, A, q, w = 1 - s, P(0), P(1), h * s
    Z = []
    for i in range(r):
        E = 1 - Y + A - w
        U = 1 - q * Y
        G = A - Y + q * Y
        Z.append((E, U, G, Y * a[i]))
        q *= 1 - a[i]
        A += a[i] * Y
        # profit ratio fixed to 1: Y unchanged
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


def bernstein_lower_flat(poly):
    """Bernstein lower-bound conversion via tensor contraction.

    Same outward-rounding convention as seven-cost bernstein_lower:
    every normalized coefficient is bounded by the monomial scale,
    rounded down with a single positive scale (2^62-1)/scale.
    """
    n_vars = P.n
    deg = tuple(max(m[j] for m in poly.d) for j in range(n_vars))
    shape = tuple(n + 1 for n in deg)
    scale = sum(abs(v) for v in poly.d.values())
    if scale <= 0:
        raise ArithmeticError("zero polynomial")
    # basis[ax][k, j] = comb(n-j, k-j) if k>=j else 0  (n = deg[ax])
    basis = []
    for n in deg:
        basis.append(np.array([[comb(n - j, k - j) if k >= j else 0
                                for j in range(n + 1)]
                               for k in range(n + 1)], dtype=object))
    # factors[ax][k] = comb(deg[ax], k)
    factors = [np.array([comb(deg[ax], k) for k in range(deg[ax] + 1)], dtype=object)
               for ax in range(n_vars)]
    # Build monomial coefficient tensor
    x = np.zeros(shape, dtype=object)
    for mono, v in poly.d.items():
        x[mono] += v
    # Convert each axis from monomial to Bernstein basis via tensordot
    for ax in range(n_vars):
        x = np.moveaxis(np.tensordot(basis[ax], x, axes=(1, ax)), 0, ax)
    # Now x[idx] = sum_mono v * prod_ax basis[ax][idx[ax], mono[ax]]
    # Normalized Bernstein coefficient = x[idx] / prod_ax comb(deg[ax], idx[ax])
    # Lower bound: floor(x[idx] * (2^62-1) / (scale * prod_ax comb(deg[ax], idx[ax])))
    # Build the divisor tensor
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
    """Outward lower de Casteljau at one half, along axis j."""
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


def check_flat(r, k=454362, t=100000, total_positive=7):
    t0 = time.time()
    poly = build_k8_flat(r, k, t, total_positive)
    t1 = time.time()
    deg = tuple(max(m[j] for m in poly.d) for j in range(P.n))
    print(f"r={r} k={k} j={total_positive-r}: monomials={len(poly.d)} deg={deg} build={t1-t0:.2f}s", flush=True)
    b = bernstein_lower_flat(poly)
    t2 = time.time()
    print(f"  Bernstein shape={b.shape} min={b.min()} conv={t2-t1:.2f}s", flush=True)
    count, md = proof(b)
    t3 = time.time()
    print(f"  PASS r={r} leaves={count} maxdepth={md} proof={t3-t2:.2f}s total={t3-t0:.2f}s", flush=True)
    return count, md


if __name__ == "__main__":
    r = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    check_flat(r)
