"""T5: Eight-cost diagonal lower bound via forced-majorant polynomial.
Generalizes seven-cost/verify_diagonal_lower.py from m=6 to m=7.
Uses the same proof strategy: exact integer Bernstein subdivision with
depth guard (no grid tracking), matching seven-cost exactly.

Usage: python3 -B a1_diagonal_lower.py [k_prime] [t] [max_depth]
Default: k_prime=453, t=100, max_depth=80  (K_0 = 4.53)
"""
import sys
from math import comb, prod
import numpy as np

class P:
    """Sparse multivariate polynomial over unbounded integers."""
    n = 8

    def __init__(self, value):
        if isinstance(value, int):
            self.d = {(0,)*self.n: value} if value else {}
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
                k = tuple(u+v for u, v in zip(a, x))
                d[k] = d.get(k, 0) + b*y
        return P({k: v for k, v in d.items() if v})

    def __add__(self, other):
        d = self.d.copy()
        for k, v in P(other).d.items():
            d[k] = d.get(k, 0) + v
        return P({k: v for k, v in d.items() if v})

    def __sub__(self, other):
        return self + P(other)*(-1)

    def __rsub__(self, other):
        return P(other) - self

    __radd__ = __add__
    __rmul__ = __mul__


def build_diagonal(m, k_prime, t):
    """Build t * [1 - q*sum W_i*h(U_i)] * prod D_i as sparse polynomial.
    Verified identical to seven-cost/diagonal() for m=6."""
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
            U = L * a[j] * sum(W[j+1:])
            L = L * (1 - a[j]) + q * k_prime * a[j] * Z[j]
            R.append(U + W[j+1] * L)
    H = B
    E = P(1)
    for j in range(m):
        H = H * D[j] + E * R[j]
        E = E * D[j]
    return H


def exact_tensor(F):
    """Bernstein conversion matching seven-cost/exact_tensor exactly."""
    deg = tuple(max(z) for z in zip(*F.d))
    if prod(max(comb(n, i) for i in range(n+1)) for n in deg) >= 2**61:
        raise OverflowError('factors')
    X = np.zeros(tuple(d+1 for d in deg), dtype=np.int64)
    K, V = zip(*F.d.items())
    if max(abs(y) for y in V) >= 2**62:
        raise OverflowError('coefficients')
    X[tuple(np.array(K).T)] = V
    factors = np.ones_like(X)
    for i, n in enumerate(deg):
        C = np.array([[comb(n-j, k-j) if k >= j else 0
                       for j in range(n+1)] for k in range(n+1)], dtype=np.int64)
        if int(abs(X).max()) * int(C.sum(axis=1).max()) >= 2**63:
            raise OverflowError('basis conversion')
        X = np.moveaxis(np.tensordot(C, X, axes=(1, i)), 0, i)
        np.moveaxis(factors, i, -1)[:] *= np.array(
            [comb(n, j) for j in range(n+1)], dtype=np.int64)
    u = min((2**60) // (int((abs(X) // factors).max()) + 1),
            (2**61) // int(factors.max()))
    if u <= 0:
        raise ArithmeticError('zero scale')
    Z = (X // factors) * u + ((X % factors) * u) // factors
    return Z


def split(B, j):
    """Outward lower de Casteljau at one half, along axis j."""
    X = np.moveaxis(B, j, 0)
    L, R = X.copy(), X.copy()
    for k in range(1, len(X)):
        X = (X[1:] + X[:-1]) // 2
        L[k], R[-1-k] = X[0], X[-1]
    return np.moveaxis(L, 0, j), np.moveaxis(R, 0, j)


def proof(p, depth=0, max_depth=80):
    """Recursive Bernstein subdivision matching seven-cost/proof exactly."""
    if p.min() >= 0:
        return 1, depth
    if depth >= max_depth:
        raise ArithmeticError(f'undecided at depth {depth}')
    opts = []
    for axis in range(p.ndim):
        l, r = split(p, axis)
        vals = (int(min(0, l.min())) + int(min(0, r.min())),
                -int((l < 0).sum() + (r < 0).sum()))
        if vals == (0, 0):
            return 2, depth + 1
        opts.append((vals, axis, l, r))
    _, idx, l, r = max(opts, key=lambda q: q[:2])
    n, d = proof(l, depth + 1, max_depth)
    m, e = proof(r, depth + 1, max_depth)
    return n + m, max(d, e)


if __name__ == '__main__':
    k_prime = int(sys.argv[1]) if len(sys.argv) > 1 else 453
    t = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    max_depth = int(sys.argv[3]) if len(sys.argv) > 3 else 80
    m = 7

    print(f"Building diagonal polynomial for m={m}, K_0={k_prime}/{t}={k_prime/t:.6f}...", flush=True)
    F = build_diagonal(m, k_prime, t)
    if (k_prime, t) == (453, 100):
        # Evaluate at hazards 1/2 and s=0, clearing the power of two.
        degree = max(map(sum, F.d))
        face = sum(v << (degree-sum(e)) for e, v in F.d.items() if e[-1] == 0)
        if 512*face != 277875*(1 << degree):
            raise ArithmeticError("boundary regression")
    deg = tuple(max(u) for u in zip(*F.d)) if F.d else (0,)*8
    print(f"  monomials: {len(F.d)}", flush=True)
    print(f"  degrees: {deg}", flush=True)

    print("Converting to Bernstein tensor...", flush=True)
    B = exact_tensor(F)
    print(f"  tensor shape: {B.shape}", flush=True)
    print(f"  coefficient range: [{B.min()}, {B.max()}]", flush=True)
    print(f"  negative entries: {np.count_nonzero(B < 0)}", flush=True)

    print(f"Certifying nonnegativity (max_depth={max_depth})...", flush=True)
    leaves, depth = proof(B, 0, max_depth)
    print(f"PASS K_D^(8) >= {k_prime}/{t} = {k_prime/t:.10f}: "
          f"{leaves} leaves, max depth {depth}", flush=True)
