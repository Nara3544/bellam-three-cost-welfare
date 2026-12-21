#!/usr/bin/env python3
"""Certified local stationary minimizer of the true nine-cost equal-profit ratio.

This isolates a feasible witness, not a global nine-cost lower bound.
"""
from fractions import Fraction as Q
from math import prod

SCALE = 1 << 384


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

    __radd__ = __add__
    __rmul__ = __mul__


N = 9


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
    """F = B/(B+L) for the equal-profit staircase with k-1=8 hazards.

    al: 8 hazards, x: common positive-profit coordinate. Root has z=1.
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

    tree(len(al), 1, 1 + 0 * al[0])
    B = 1 + M * SM
    return B / (B + SG)



if not __debug__:
    raise RuntimeError("Enable exact proof assertions")

CENTER = tuple(map(Q, ["0.041180361674201526149586991653785940754173616631912542269150993186390655796398573511766", "0.051168171183488069367165735624458768132153997988345119368928157608205788855541091219851", "0.059139445527946961261978019224369178148983889831629129439462489474342182180946586796106", "0.065153658880152120997573552999215066631937013746628996229249736224554998314156109174973", "0.069786544369037756586140502577561039306106287589483264128253616701753391134156320602610", "0.073562307535173828825995904530682047376872164479373119756005061024392135199002297221851", "0.076851589573854511372023262413510112013184638411277402725473283355516284238049551095684", "0.079919282997401891502002970788331454189995833982674014723121475847951476996693610854439", "0.919212067108201961434549678154440268203272336506199220182747406658677933548172136325190"]))
A = [[62, -13, -15, -14, -12, -11, -10, -9, -17],
     [0, 73, -21, -19, -17, -15, -14, -12, -13],
     [0, 0, 85, -23, -21, -18, -16, -14, -9],
     [0, 0, 0, 95, -23, -20, -18, -16, -6],
     [0, 0, 0, 0, 103, -21, -19, -17, -4],
     [0, 0, 0, 0, 0, 110, -20, -18, -3],
     [0, 0, 0, 0, 0, 0, 116, -19, -2],
     [0, 0, 0, 0, 0, 0, 0, 122, -2],
     [0, 0, 0, 0, 0, 0, 0, 0, 65]]
FRO2 = sum(ui**2 for u in A for ui in u)
def domain(h, ticks=1):
    return tuple((int(c * 2**h) - ticks, int(c * 2**h) + ticks + 1, h)
                 for c in CENTER)
def margin(H, i):
    def G(j):
        return sum(A[u][i] * H[u][v] * A[v][j] for u in range(N) for v in range(N))
    dd = G(i).lo
    ee = [G(j) for j in range(N) if i != j]
    return dd - sum(max(-g.lo, g.hi) for g in ee)

def val(box):
    v=tuple(AD.var(j,I.bounds(l,h)) for j,(l,h) in enumerate(box))
    return ratio(v[:-1],v[-1])


# The displayed unexpanded box has endpoints lo and lo+3 over 2^17.
H_GRID = 17
CELL_LO = [5396,6705,7750,8538,9146,9640,10072,10474,120481]
CONVEX_CONST = 32
VALUE_LO = 8175668239069014854613409629559547932914478684938624341724290736013254
VALUE_HI = 8175668239069014854613409629559547932914478684938624341724290736013255
BASE_WITNESS = tuple(Q(z, 10000000) for z in [411804,511682,591394,651537,697865,735623,768516,799193,9192121])


def main():
    ids = domain(H_GRID, 1)
    assert tuple(l for l, _, _ in ids) == tuple(CELL_LO)
    assert all(h-l == 3 for l, h, _ in ids)
    box = [(Q(l, 2**j), Q(h, 2**j)) for l, h, j in ids]
    assert all(0 < l < h < 1 for l,h in box)
    assert all(box[j][1] < box[j+1][0] for j in range(N-2))
    # The ratio is smooth throughout the physical rectangle. The interval
    # reciprocal operations fail closed if they cannot certify denominators.
    jet = val(box)
    m = min(margin(jet.H, i) for i in range(N))
    assert m*10**6//SCALE == 3114318423 and FRO2 == 89428
    assert CONVEX_CONST*m > FRO2*SCALE
    print("PASS strict Hessian > I/32 throughout rational isolator")

    # Strict radius from c to faces; used to force an interior minimum.
    assert all(min(c-l,h-c)>Q(1,10**6) for c,(l,h) in zip(CENTER,box))
    f = val([(c,c) for c in CENTER])
    g2 = sum(max(-g.lo,g.hi)**2 for g in f.g)
    assert (CONVEX_CONST*10**76)**2*g2 < SCALE**2
    print("PASS 32*gradient norm < 10^-76 at stated center")
    denom = 10**70
    lo = ((f.v.lo*SCALE - (CONVEX_CONST//2)*g2)*denom)//(SCALE**2)
    hi = -(-f.v.hi*denom//SCALE)
    assert (lo,hi)==(VALUE_LO,VALUE_HI) and hi-lo==1
    print("PASS local welfare interval",lo,hi,"over",denom)

    # Rational center is a concrete feasible witness, independent of any
    # assertion about global optimization or algebraic root extraction.
    old = val([(v,v) for v in BASE_WITNESS]).v
    assert Q(f.v.hi,SCALE) < Q(VALUE_HI,denom)
    assert Q(VALUE_HI,denom) < Q(old.lo,SCALE)
    assert Q(old.hi,SCALE) < Q(817566823906909671,10**18)
    print("PASS explicit rational center beats prior verified rational upper witness")
    print("PASS nine-cost local and feasible upper; NOT global optimum")


if __name__ == "__main__":
    main()
