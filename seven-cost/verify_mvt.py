"""Seven costs: Bernstein tensor for the forced component of the diagonal slack.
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
        # of binomial(degree,j) and den^degree over the axes.
        # All pre-rounding operations are on plain Python integers.
        deg = tuple(max(u) for u in zip(*self.d))
        x = np.zeros(tuple(i+1 for i in deg), dtype=object)
        for k, v in self.d.items():
            x[k] = v
        divisor = np.ones(x.shape, dtype=object)
        for i, n in enumerate(deg):
            u = [5630308,7157420,8265670,9060784,9686575,10241737,8667352][i]
            lo, hi, den = u-2600100, u+2600100, 10**8
            C = [[sum(comb(n-b,k-b)*comb(j,b)*lo**(j-b)*(hi-lo)**b*den**(n-j)
                      for b in range(min(k,j)+1)) for j in range(n+1)]
                 for k in range(n+1)]
            x = np.moveaxis(np.tensordot(np.array(C, dtype=object), x,
                                         axes=(1, i)), 0, i)
            y = np.moveaxis(divisor, i, -1)
            y *= np.array([comb(n, k) for k in range(n+1)], dtype=object)
        # Global positive rescaling and downward integer rounding. This
        # is the only change to fixed-width arithmetic; all subsequent
        # intermediate sums have absolute value <= 2^61.
        scale = 2**60
        low = (x*scale)//(divisor*10**13*den**sum(deg))
        if low.min() < -(2**60) or low.max() > 2**60:
            raise OverflowError()
        return np.array(low, dtype=np.int64)


def build_diagonal():
    """Return t times the forced slack, cleared by multiplying the D_i."""
    m, k, t = 6, 46257295580142, 10**13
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


if __name__ == '__main__':
    import sys
    C = build_diagonal().bernstein_lower()
    if C.shape != (9,8,7,6,5,4,8):
        raise ValueError("unexpected degrees")
    sys.stdout.buffer.write(C.tobytes())
