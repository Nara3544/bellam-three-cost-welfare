"""C4: five-variable structure preservation for the k=8 l=2 branch (j,r)=(2,5).

Builds the INACTIVE-ONE cone polynomials (seven-cost/verify_inactive_one.py
build1(), r=5 active costs => ten cube axes a_1..a_5, s, Y_2/Y_1..Y_5/Y_4)
at two K_* values:
  k=7 reference:  K_* = 462573/100000  (seven-cost INACTIVE-ONE)
  k=8 band:      K_* = 454361/100000   (C2 placeholder below the k=8 witness)
and verifies the monomial SUPPORTS and multidegrees are identical (K_* enters
only through integer coefficients), so the Bernstein tensor shapes
(38,102,400 controls per polynomial, multidegree (8,7,6,5,4,6,5,4,3,2))
are preserved verbatim for the l=2 branch at k=8.  Only the coefficients
change, plus the low-atom elimination derived in C4.md.

Run:  python3 -B c4_structure.py
"""
from math import prod


class P:
    """Sparse multivariate polynomials with unbounded integer coefficients."""
    def __init__(self, value):
        if isinstance(value, int):
            self.d = {(0,) * P.n: value} if value else {}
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


def build(r, k, t):
    """The three cone polynomials X, Y, T (verify_inactive_one.py build1())."""
    P.n = 2 * r
    a = [P.var(i) for i in range(r)]
    s = P.var(r)
    Y = [1 - s]
    for i in range(1, r):
        Y.append(Y[-1] * P.var(r + i))
    W = [v * y for v, y in zip(a, Y)]
    p = [P(1)]
    for v in a:
        p.append(p[-1] * (1 - v))
    q = p[-1]
    M = 1 - q * (1 + sum(W))
    D = [1 - Y[i] + sum(W[:i]) for i in range(r)]
    U = [1 - p[i] * Y[i] for i in range(r)]
    Z = prod(D)
    G = sum(W[i] * U[i] * prod(d for j, d in enumerate(D) if j != i)
            for i in range(r))
    L = sum(W[i] * prod(d for j, d in enumerate(D) if j != i)
            for i in range(r))
    B = (t - (2 * k + t) * q * sum(W)) * Z + t * q * G
    F = B + k * q * G + t * M * L
    polyX = 48 * F
    polyY = 48 * t * M * (Z + L) + 19 * k * q * (M * L)
    polyT = -((12 * k * k + t - 1) // t) * (q * (q * G))
    return [polyX, polyY, polyT]


def multidegree(poly):
    deg = [0] * P.n
    for mono in poly.d:
        for i, v in enumerate(mono):
            if v > deg[i]:
                deg[i] = v
    return tuple(deg)


def main():
    print('=== C4 structure: r=5 cone polynomials at k=7 vs k=8 band ===')
    known = (8, 7, 6, 5, 4, 6, 5, 4, 3, 2)
    results = {}
    for label, (k, t) in [('k=7 (462573/100000)', (462573, 100000)),
                          ('k=8 band (454361/100000)', (454361, 100000))]:
        polys = build(5, k, t)
        info = []
        for name, poly in zip(('X', 'Y', 'T'), polys):
            deg = multidegree(poly)
            controls = prod(d + 1 for d in deg)
            info.append((name, len(poly.d), deg, controls, set(poly.d)))
            print(f'  {label} poly {name}: {len(poly.d)} monomials, '
                  f'multidegree {deg}, controls {controls:,}, '
                  f'matches known {known}: {deg == known}')
        results[label] = info
    print()
    a, b = results['k=7 (462573/100000)'], results['k=8 band (454361/100000)']
    same_support = all(x[4] == y[4] for x, y in zip(a, b))
    same_deg = all(x[2] == y[2] for x, y in zip(a, b))
    print(f'  monomial supports identical across K_*: {same_support}')
    print(f'  multidegrees identical across K_*:      {same_deg}')
    print(f'  controls per polynomial (X, Y, T): {[x[3] for x in a]}')
    assert same_support and same_deg
    # Y attains the known common tensor multidegree; X, T are within it
    # (verify_inactive_one.py exact_tensor allocates all three at `deg`
    # and asserts componentwise <=).  Matches C2.md's scaling table.
    assert a[1][2] == known and b[1][2] == known
    assert all(all(v <= n for v, n in zip(x[2], known)) for x in a + b)
    assert [x[3] for x in a] == [16934400, 38102400, 16934400]
    print()
    print('  => the l=2 branch (j,r)=(2,5) at k=8 keeps the ten-axis structure;')
    print('     only coefficients (K_*) and the low-atom elimination change.')
    print('PASS c4_structure')


if __name__ == '__main__':
    main()
