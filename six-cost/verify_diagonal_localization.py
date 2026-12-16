"""Six costs: certify diagonal localization for the forced upper score.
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
        scale = int((abs(x)//divisor).max()) + 1
        if scale <= 0:
            raise ValueError("unexpected zero polynomial")
        low = (x*2**60)//(divisor*scale)
        if low.min() < -(2**60) or low.max() > 2**60:
            raise OverflowError()
        return np.array(low, dtype=np.int64)


def build_diagonal():
    """Return t times the forced slack, cleared by multiplying the D_i."""
    m, k, t = 5, 236953, 50000
    P.n = m+1
    a = [P.var(i) for i in range(m)]
    s = P.var(m)
    y = 1-s
    w = [b*y for b in a]
    q = prod(1-b for b in a)
    d = [s+sum(w[:i]) for i in range(m)]
    M = 1-q*(1+sum(w))
    # L denotes t*q times the state in the proof.
    L = t*M
    numerators = [w[0]*L]
    B = P(t)
    for j in range(m):
        B -= q*k*w[j]*(1+sum(a[:j]))
        if j < m-1:
            U = L*a[j]*sum(w[j+1:])
            L = L*(1-a[j])+q*k*a[j]*d[j+1]
            numerators.append(U+w[j+1]*L)
    H, E = B, P(1)
    for i in range(m):
        H = H*d[i]+E*numerators[i]
        E *= d[i]
    return H


def split(B, j):
    """Outward lower de Casteljau at one half, along axis j."""
    X = np.moveaxis(B, j, 0)
    L, R = X.copy(), X.copy()
    for k in range(1, len(X)):
        X = (X[1:]+X[:-1])//2
        L[k], R[-1-k] = X[0], X[-1]
    return np.moveaxis(L, 0, j), np.moveaxis(R, 0, j)


GRID = 2**32
center = (6864979, 8810284, 10139344, 11094941, 11901826, 9129608)
low = tuple((i-2000000)*GRID//10**8 for i in center)
high = tuple((i+2000000)*GRID//10**8 for i in center)


def certify(B, bounds):
    if B.min() >= 0:
        return 1, 0
    if all(l <= x and y <= h for (x, y), l, h in zip(bounds, low, high)):
        return 0, 1
    if min(y-x for x, y in bounds) < 2:
        raise ArithmeticError("undecided box")
    scores = []
    for j, (x, y) in enumerate(bounds):
        L, R = split(B, j)
        negs = sum(min(0, int(z.min())) for z in [L, R])
        bads = np.count_nonzero(L < 0) + np.count_nonzero(R < 0)
        scores.append((negs, -bads, y-x, j, L, R))
    j, L, R = max(scores, key=lambda z: z[:4])[-3:]
    x, y = bounds[j]
    mid = (x+y)//2
    bounds[j] = (x, mid)
    a, b = certify(L, bounds)
    bounds[j] = (mid, y)
    c, d = certify(R, bounds)
    bounds[j] = (x, y)
    return a+c, b+d


if __name__ == '__main__':
    C = build_diagonal().bernstein_lower()
    a, b = certify(C, [(0, GRID)]*6)
    print('Diagonal localization:', a, 'certified leaves;', b, 'inner leaves.')

