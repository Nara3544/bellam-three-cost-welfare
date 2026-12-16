"""Recompute the k=5 exclusion inequalities and certify localization.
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
        # intermediate sums have absolute value < 2^63.
        scale = (abs(x)//divisor).max() + 1
        if scale <= 0:
            raise ValueError("unexpected zero polynomial")
        low = (x*(2**62-1))//(divisor*scale)
        if low.min() < -(2**62) or low.max() > 2**62:
            raise OverflowError()
        return np.array(low, dtype=np.int64)


def build(r):
    # K=k/t. Variables: a[0:r], s, r-1 successive profit ratios, h if r<4.
    k, t = 490502, 100000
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



def active(bypass):
    """Fully active: one retained bypass equality, or ordered (bypass=0)."""
    k, t = 490502, 100000
    P.n = 8 - int(bypass > 0)
    a = [P.var(i) for i in range(4)]
    s = P.var(4)
    y, S, q = 1-s, P(0), P(1)
    Z, Y = [], []
    axis = 5
    for i in range(4):
        E, G = 1-y+S, S-y+q*y
        Y.append(y)
        if bypass and i == bypass:
            E, G, _ = Z[-1]  # use the preceding threshold twice
        Z.append((E, G, y*a[i]))
        q *= 1-a[i]
        S += a[i]*y
        if i < 3 and bypass != i+1:
            y *= P.var(axis)
            axis += 1
    M = 1-q*(1+S)

    def gain(i, j, post):
        # Normalized gain of cost j at U_i (post=0) or c_i (post=1).
        return a[j]*(Y[j]-Y[i]*prod(1-a[g] for g in range(j+1, i+post)))

    den, ds = P(1), []
    if not bypass:
        # Encode t q [(K+1)-H(c_j)] with a common denominator.
        for i in range(2):
            E = Z[i][0]+a[i]*Y[i]
            G = Z[i][1]+a[i]*(1-prod(1-a[g] for g in range(i)))*Y[i]
            val = (t*(q*E+M)-q*(k+t)*G)*den
            for j in range(i):
                val += gain(i, j, 1)*ds[j]
            den *= E
            ds = [d*E for d in ds]+[val]
    D = (t-q*k*S)*den*prod(z[0] for z in Z)
    for i, (E, G, W) in enumerate(Z):
        R = (t*M-q*(k+t)*G)*den
        for j in range(min(i, len(ds))):
            R += gain(i, j, 0)*ds[j]
        D += W*R*prod(row[0] for j, row in enumerate(Z) if j != i)
    return D


GRID = 1 << 32
INNER_LOW = (GRID//16,)*5
INNER_HIGH = tuple(v*GRID//16 for v in (2, 3, 3, 3, 2))


def certify(B, bounds, ordered=False, local=False):
    """Returns (#certified leaves, #leaves deferred to inner argument)."""
    if B.min() >= 0:
        return (1, 0)
    if ordered:
        # Extra physical-domain pruning, independent of all profit ratios.
        # q * sum(a_i Y_i) <= q * (1-s) * sum(a_i).
        num = (prod(GRID-x for x, _ in bounds[:4]) *
               sum(y for _, y in bounds[:4]) * (GRID-bounds[4][0]))
        if 1000*num <= 169*GRID**6:
            return (1, 0)
    if local and all(l <= x and y <= h for (x, y), l, h in
                     zip(bounds, INNER_LOW, INNER_HIGH)):
        return (0, 1)
    if min(y-x for x, y in bounds) < 2:
        raise ArithmeticError("undecided box")
    # This heuristic affects only speed. Certify both child cells.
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
    a, b = certify(L, bounds, ordered, local)
    bounds[j] = (mid, y)
    c, d = certify(R, bounds, ordered, local)
    bounds[j] = (x, y)
    return (a+c, b+d)


def test(name, polynomial, axes, ratio_start, ratio_count, ordered=False):
    B = polynomial.bernstein_lower()
    count = deferred = 0
    for ax in axes + [None]:
        if ax is not None:
            L, B = split(B, ax)
        else:
            L = B
        local = ordered and ax is None
        for idx in np.ndindex(L.shape[ratio_start:ratio_start+ratio_count]):
            T = L[(slice(None),)*ratio_start + idx]
            a, b = certify(T, [(0, GRID)]*T.ndim, ordered, local)
            count += a
            deferred += b
    print(name, 'certified:', count, 'inner:', deferred, flush=True)


if __name__ == '__main__':
    for r in range(1, 4):
        test('inactive r='+str(r), build(r), [4] if r == 3 else [], r+1, r-1)
    for i in range(1, 4):
        test('bypass i='+str(i), active(i), [5, 6]*3, 5, 2)
    # In the last fiber only, each profit ratio is in [63/64,1].
    test('ordered', active(0), [5, 6, 7]*6, 5, 3, ordered=True)
    print('Outer localization passed. Inner argument still required.')

