#!/usr/bin/env python3
"""Conditional, exact local eight-cost diagonal value and uniqueness.
The separate global-to-local step is NOT established by this file.
Uses Python 3.10+ (standard library only).

Modelled on seven-cost/verify_diagonal_hessian.py with N=8 (7 hazards + x).
"""
import sys
from fractions import Fraction as Q
from math import prod

SCALE = 1 << 224


class I:
    """Closed dyadic interval with outward exact integers."""
    def __init__(self, lo, hi=None):
        if isinstance(lo, I):
            self.lo, self.hi = lo.lo, lo.hi
        elif hi is None:
            self.lo = self.hi = lo * SCALE
        else:
            assert lo <= hi
            self.lo, self.hi = lo, hi

    @classmethod
    def bounds(cls, lo, hi):
        def fl(x):
            return x.numerator * SCALE // x.denominator
        return cls(fl(lo), -fl(-hi))

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, other):
        other = I(other)
        return I(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return self + -I(other)

    def __rsub__(self, other):
        return I(other) + -self

    def __mul__(self, other):
        other = I(other)
        cand = (self.lo * other.lo, self.lo * other.hi,
                self.hi * other.lo, self.hi * other.hi)
        return I(min(cand) // SCALE, -(-max(cand) // SCALE))

    def inv(self):
        if self.lo <= 0:
            raise ArithmeticError("nonpositive interval denominator")
        return I(SCALE * SCALE // self.hi, -(-SCALE * SCALE // self.lo))

    def __truediv__(self, other):
        return self * I(other).inv()

    def __repr__(self):
        from fractions import Fraction
        return repr(tuple(float(Fraction(x, SCALE)) for x in (self.lo, self.hi)))

    __radd__ = __add__
    __rmul__ = __mul__


N = 8


class AD:
    """Enclose values, gradients and Hessians on a common box."""
    def __init__(self, v, g=None, H=None):
        if isinstance(v, AD):
            self.v, self.g, self.H = v.v, v.g, v.H
        else:
            self.v = I(v)
            self.g = [I(0)] * N if g is None else g
            self.H = [[I(0)] * N for _ in range(N)] if H is None else H

    @classmethod
    def var(cls, j, interval):
        return cls(interval, [I(int(i == j)) for i in range(N)])

    def __neg__(self):
        return AD(-self.v, [-a for a in self.g],
                  [[-a for a in row] for row in self.H])

    def __add__(self, other):
        B = AD(other)
        return AD(self.v + B.v, [a + b for a, b in zip(self.g, B.g)],
                  [[a + b for a, b in zip(r, s)] for r, s in zip(self.H, B.H)])

    def __sub__(self, other):
        return self + -AD(other)

    def __rsub__(self, other):
        return AD(other) + -self

    def __mul__(self, other):
        A, B = self, AD(other)
        return AD(A.v * B.v, [A.v * b + B.v * a for a, b in zip(A.g, B.g)],
                  [[A.v * B.H[i][j] + B.v * A.H[i][j] + A.g[i] * B.g[j] + A.g[j] * B.g[i]
                    for j in range(N)] for i in range(N)])

    def inv(self):
        v = self.v.inv()
        vv = v * v
        vvv = 2 * vv * v
        return AD(v, [-vv * g for g in self.g],
                  [[vvv * self.g[i] * self.g[j] - vv * self.H[i][j]
                    for j in range(N)] for i in range(N)])

    def __truediv__(self, other):
        return self * AD(other).inv()

    __radd__ = __add__
    __rmul__ = __mul__


def ratio(al, x):
    """F = B/(B+L) for the equal-profit staircase with k-1=7 hazards.

    al: 7 hazards, x: common Y coordinate. Tree root is (j=7, z=1).
    """
    q = prod(1 - a for a in al)
    M = 1 - q * (1 + x * sum(al))
    SM = 0 * al[0]
    SG = 0 * al[0]

    def tree(j, z, w):
        nonlocal SM, SG
        for i in range(j):
            s = prod(1 - al[u] for u in range(i + 1, j)) * (1 - z)
            g = al[i] * x * (1 - s)
            zz = al[i] * s
            E = 1 + x * (sum(al[:i]) - 1 + zz)
            wg = w * g
            W = wg / E
            SM += W
            SG += q * wg
            tree(i, zz, W)

    tree(7, 1, 1 + 0 * al[0])
    B = 1 + M * SM
    return B / (B + SG)


CENTER = tuple(map(Q, (
    '0.04760680601235336993403193155470573947982452657457338534282866027029448316821010',
    '0.05984306365801384237711443183349987983283051267990064144031538621726455640851668',
    '0.06920035735860929881978327989488299392907512171385979978487202605376687168994172',
    '0.07606150911247396395480320815169809582288738226819876890202072175332623724332783',
    '0.08134556283793387625061568204450063072385105735294863968850572595702850741344920',
    '0.08576519534704255890621621142056194963099159491042021233709759512340496639037022',
    '0.08980632879611125687473566688754181109119417890645173517049951944100252684159181',
    '0.91667995119086908174210234181542153474387375314111543669820450766502142833911921',
)))

# Integer congruence matrix: A ≈ 100 * L^{-T} where H = L L^T at CENTER,
# with local perturbation search to maximize min diagonal-dominance margin.
A = [
    [64, -15, -18, -15, -13, -12, -10, -19],
    [0, 76, -23, -21, -18, -16, -14, -14],
    [0, 0, 89, -25, -22, -19, -17, -9],
    [0, 0, 0, 98, -24, -21, -19, -6],
    [0, 0, 0, 0, 107, -22, -20, -3],
    [0, 0, 0, 0, 0, 114, -21, -3],
    [0, 0, 0, 0, 0, 0, 120, -2],
    [0, 0, 0, 0, 0, 0, 0, 66],
]

# Strong convexity constant: we prove nabla^2 F > I/CONST on the box.
# h=18 gives box half-width 5/2^18 ≈ 1.9e-5 with CONST=16.
# (h=17 would need CONST=96; h=19 allows CONST=12.)
CONST = 16
BOX_H = 18


def bounds(h):
    return tuple((int(c * 2**h) - 1, int(c * 2**h) + 2, h) for c in CENTER)


def margins(H):
    G = [[sum(A[u][i] * H[u][v] * A[v][j] for u in range(N) for v in range(N))
          for j in range(N)] for i in range(N)]
    return [G[i][i].lo - sum(max(-G[i][j].lo, G[i][j].hi) for j in range(N) if j != i)
            for i in range(N)]


def test(h, ext):
    box = bounds(h)
    v = [AD.var(j, I.bounds(Q(l - ext, 2**h), Q(r + ext, 2**h)))
         for j, (l, r, h) in enumerate(box)]
    H = ratio(v[:7], v[7]).H
    g = margins(H)
    Fro2 = sum(t * t for row in A for t in row)
    print(box, 'margin', min(g) * 10**6 // SCALE, 'Fro2', Fro2,
          'pass', CONST * min(g) > Fro2 * SCALE)
    return box, CONST * min(g) > Fro2 * SCALE


def check_witness(box):
    """Verify the rational witness from unified-k/breaker lies below K/(1+K)."""
    # 8-cost witness: a = (4760681,...,8980633)/10^8, x = 91667995/10^8
    witness = tuple(Q(v, 10**8) for v in (
        4760681, 5984306, 6920037, 7606151, 8134557, 8576518, 8980633, 91667995))
    wr = ratio(witness[:7], witness[7])
    # tau_upper_hi from witnesses_k8_9_10.json
    assert Q(819612280863820575, 10**18) < wr < Q(819612280863820576, 10**18)
    # K_upper_hi = 45436146362329342/10^16
    K_hi = Q(45436146362329342, 10**16)
    assert wr < K_hi / (1 + K_hi)
    print('PASS: strict rational witness below K_hi/(1+K_hi)')
    # Check CENTER is strictly inside the box
    for c, (l, r, h) in zip(CENTER, box):
        assert Q(l, 2**h) < c < Q(r, 2**h), f"CENTER {float(c)} not in [{l/2**h},{r/2**h}]"
    print('PASS: CENTER strictly inside box')


def tighten():
    """Enclose the local minimum value using strong convexity."""
    v = [AD.var(j, I.bounds(c, c)) for j, c in enumerate(CENTER)]
    R = ratio(v[:7], v[7])
    qg = sum(max(-z.lo, z.hi)**2 for z in R.g)
    # Gradient bound: CONST * ||grad F(c)|| < 10^-53 ensures the unique
    # stationary point in the strong-convexity box lies within 10^-53 of c.
    assert (CONST * 10**53)**2 * qg < SCALE * SCALE, \
        f"gradient too large: CONST*||grad||={float(Q(CONST * 10**53, 1) * Q(qg, SCALE**2) ** Q(1, 2)):.3e}"
    print(f"PASS: {CONST}*||grad F(c)|| < 10^-53")
    # For all z in Hessian-positive box, F(z) >= F(c) - (CONST/2)*||grad F(c)||^2
    # (since F(z) >= F(c) + grad·(z-c) + (1/(2*CONST))||z-c||^2
    #  >= F(c) - (CONST/2)||grad||^2 by minimizing the quadratic in (z-c))
    lo = (R.v.lo * SCALE - (CONST // 2) * qg) * 10**50 // SCALE**2
    hi = -(-R.v.hi * 10**50 // SCALE)
    print('range', lo, hi)
    return lo, hi


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable exact proof assertions")
    box, ok = test(BOX_H, 1)
    assert ok, f"Hessian certificate failed at h={BOX_H}"
    print(f"PASS: nabla^2 F > I/{CONST} on box (h={BOX_H}, ext=1)")

    # Verify CENTER is interior with margin > 10^-6
    for g, (l, r, h) in zip(CENTER, box):
        assert min(g - Q(l, 2**h), Q(r, 2**h) - g) > Q(1, 10**6)
    print('PASS: CENTER interior with margin > 10^-6')
    check_witness(box)
    tighten()
