"""Recompute the four compact polynomial inequalities for the k=5 lower bound.
Run with Python >=3.9 and NumPy. No solver, cache or external input is used.
"""
from math import comb, prod
import numpy as np


class P:
    """Sparse multivariate polynomials with unbounded integer coefficients."""
    def __init__(self, value):
        if isinstance(value, int):
            self.d = {(0,)*P.n: value} if value else {}
        elif isinstance(value, dict):
            self.d = value
        else:
            self.d = value.d

    @staticmethod
    def var(i):
        return P({tuple(int(j == i) for j in range(P.n)): 1})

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

    def bernstein_lower(self):
        # First obtain exact Bernstein coefficients multiplied by the product
        # of binomial(degree,j) over the axes. Use plain Python integers.
        deg = tuple(max(u) for u in zip(*self.d))
        x = np.zeros(tuple(i+1 for i in deg), dtype=object)
        for k, v in self.d.items():
            x[k] = v
        divisor = np.ones(x.shape, dtype=object)
        for i, n in enumerate(deg):
            C = [[comb(n-j, k-j) if k >= j else 0 for j in range(n+1)]
                 for k in range(n+1)]
            x = np.moveaxis(np.tensordot(np.array(C, dtype=object), x,
                                         axes=(1, i)), 0, i)
            y = np.moveaxis(divisor, i, -1)
            y *= np.array([comb(n, k) for k in range(n+1)], dtype=object)
        # Global positive rescaling and downward integer rounding. This
        # is the only change to fixed-width arithmetic; all subsequent
        # intermediate sums have absolute value <= 2^61.
        scale = max(-x.min(), x.max())
        if scale <= 0:
            raise ValueError("unexpected zero polynomial")
        low = (x*2**60)//(divisor*scale)
        if low.min() < -(2**60) or low.max() > 2**60:
            raise OverflowError()
        return np.array(low, dtype=np.int64)


def build(r):
    # K=k/t. Variables: a[0:r], s, r-1 successive profit ratios, h if r<4.
    k, t = 24, 5
    P.n = 2*r + int(r < 4)
    a = [P.var(i) for i in range(r)]
    s = P.var(r)
    h = P.var(2*r) if r < 4 else P(0)
    Y, A, q, w = 1-s, P(0), P(1), h*s
    Z = []
    for i in range(r):
        E = 1-Y+A-w
        U = 1-q*Y
        G = A-Y+q*Y
        Z.append((E, U, G, Y*a[i]))
        q *= 1-a[i]
        A += a[i]*Y
        if i < r-1:
            Y *= P.var(r+1+i)
    M = 1-q*(1+A-w)
    B = t-q*k*A
    if r < 4:
        B = B*M*t*8
    D = B*prod(E for E, *_ in Z)
    for i, (E, U, G, W) in enumerate(Z):
        R = t*M-q*(k+t)*G
        if r < 4:
            d = {3: 2, 2: 3, 1: 4}[r]
            R = R*M*t*8 + d*q*w*k*(t*M-q*k*(1-h)*U)
        D += W*R*prod(row[0] for j, row in enumerate(Z) if j != i)
    return D


def split(B, j):
    """Outward lower de Casteljau at one half, along axis j."""
    X = np.moveaxis(B, j, 0)
    L, R = X.copy(), X.copy()
    for k in range(1, len(X)):
        X = (X[1:]+X[:-1])//2
        L[k], R[-1-k] = X[0], X[-1]
    return np.moveaxis(L, 0, j), np.moveaxis(R, 0, j)


def certify(B, depth):
    if B.min() >= 0:
        return 1
    if max(depth) > 30:
        raise ArithmeticError("undecided box")
    # Axis heuristic affects speed only. Both children must certify.
    scores = []
    for j in range(B.ndim):
        L, R = split(B, j)
        negs = sum(min(0, int(x.min())) for x in [L, R])
        bads = np.count_nonzero(L < 0) + np.count_nonzero(R < 0)
        scores.append((negs, -bads, -depth[j], j, L, R))
    j, L, R = max(scores, key=lambda z: z[:4])[-3:]
    depth[j] += 1
    count = certify(L, depth) + certify(R, depth)
    depth[j] -= 1
    return count


def fibers(B, r):
    # Subdivide in profit-ratio axes; certify all Bernstein indices
    # in those axes as polynomials in the remaining variables.
    axes = {1: [], 2: [], 3: [4], 4: [5, 6, 7, 5, 6]}[r]
    for ax in axes:
        L, B = split(B, ax)
        yield L
    yield B


if __name__ == '__main__':
    for r in range(1, 5):
        C = build(r).bernstein_lower()
        count = 0
        for B in fibers(C, r):
            for idx in np.ndindex(B.shape[r+1:2*r]):
                T = B[(slice(None),)*(r+1) + idx]
                count += certify(T, [0]*T.ndim)
        print("r =", r, "certified leaves:", count, flush=True)
    print("All four polynomials are nonnegative.")

