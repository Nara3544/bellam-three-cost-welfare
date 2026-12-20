#!/usr/bin/env python3
"""C1: Eight-cost INACTIVE-MULTIPLE on intermediate subregions.

Subregion hierarchy for r=5 (11 variables total: a_1..a_5, s, ratios x4, h):
  - flat:    all 4 ratios = 1         -> 7 vars  (c1_verify_flat.py)
  - onefree: 3 ratios = 1, 1 free      -> 8 vars  (this script)
  - full:    all 4 ratios free         -> 11 vars (c1_verify_full_k8.py)

Eight-cost constants: K_+ = 454362/100000, j = 7 - r = 2.
"""
import sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "seven-cost"))
from math import comb, prod
import numpy as np
import verify_inactive_multiple as vm

P = vm.P


def build_k8_partial(r, free_ratios, k=454362, t=100000, total_positive=7):
    """k=8 polynomial with some profit ratios fixed to 1, others free.

    free_ratios: set of ratio indices (0 .. r-2) that remain free variables.
    Fixed ratios are set to constant 1.
    Variables: a_1..a_r (r), s (1), free ratios (|free_ratios|), h (1).
    """
    n_free = len(free_ratios)
    P.n = r + 1 + n_free + 1  # a's + s + free ratios + h
    a = [P.var(i) for i in range(r)]
    s = P.var(r)
    # free ratio variables start at index r+1
    ratio_vars = {ri: P.var(r + 1 + idx) for idx, ri in enumerate(sorted(free_ratios))}
    h = P.var(P.n - 1)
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
            if i in ratio_vars:
                Y *= ratio_vars[i]
            # else: ratio fixed to 1, Y unchanged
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


def bernstein_lower_uniform(poly):
    """Bernstein lower-bound conversion via tensor contraction (all axes uniform)."""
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


def check_partial(r, free_ratios, k=454362, t=100000, total_positive=7):
    t0 = time.time()
    poly = build_k8_partial(r, free_ratios, k, t, total_positive)
    t1 = time.time()
    deg = tuple(max(m[j] for m in poly.d) for j in range(P.n))
    fr_str = ",".join(str(x) for x in sorted(free_ratios)) or "none"
    print(f"r={r} free_ratios=[{fr_str}] k={k} j={total_positive-r}: "
          f"monomials={len(poly.d)} deg={deg} build={t1-t0:.2f}s", flush=True)
    b = bernstein_lower_uniform(poly)
    t2 = time.time()
    print(f"  Bernstein shape={b.shape} min={b.min()} conv={t2-t1:.2f}s", flush=True)
    count, md = proof(b)
    t3 = time.time()
    print(f"  PASS r={r} free=[{fr_str}] leaves={count} maxdepth={md} "
          f"proof={t3-t2:.2f}s total={t3-t0:.2f}s", flush=True)
    return count, md


if __name__ == "__main__":
    r = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    # free ratio indices from argv[2:], e.g. "0 2" means ratios 0 and 2 are free
    free = set(int(x) for x in sys.argv[2:]) if len(sys.argv) > 2 else {0}
    check_partial(r, free)
