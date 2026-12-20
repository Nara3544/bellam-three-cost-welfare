#!/usr/bin/env python3
"""AD-based Newton refinement for 8-cost diagonal center.

Uses forward-mode automatic differentiation with Decimal (200 digits)
to compute exact gradients and Hessians without finite-difference error.
"""
from decimal import Decimal, getcontext

getcontext().prec = 200

N = 8


class AD:
    """Value + gradient + Hessian with Decimal arithmetic."""
    def __init__(self, v, g=None, H=None):
        if isinstance(v, AD):
            self.v, self.g, self.H = v.v, v.g, v.H
        else:
            self.v = v
            self.g = [Decimal(0)] * N if g is None else g
            self.H = [[Decimal(0)] * N for _ in range(N)] if H is None else H

    @classmethod
    def var(cls, j, val):
        return cls(val, [Decimal(int(i == j)) for i in range(N)])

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
        v = 1 / self.v
        vv = v * v
        vvv = 2 * vv * v
        return AD(v, [-vv * g for g in self.g],
                  [[vvv * self.g[i] * self.g[j] - vv * self.H[i][j]
                    for j in range(N)] for i in range(N)])

    def __truediv__(self, other):
        return self * AD(other).inv()

    __radd__ = __add__
    __rmul__ = __mul__


def ratio_ad(al, x):
    """AD evaluation of F = B/(B+L). al: list of 7 AD hazards, x: AD scalar."""
    q = AD(Decimal(1))
    for a in al:
        q = q * (1 - a)
    M = 1 - q * (1 + x * sum(al))
    SM = AD(Decimal(0))
    SG = AD(Decimal(0))

    def tree(j, z, w):
        nonlocal SM, SG
        for i in range(j):
            s = AD(Decimal(1))
            for u in range(i + 1, j):
                s = s * (1 - al[u])
            s = s * (1 - z)
            g = al[i] * x * (1 - s)
            zz = al[i] * s
            E = 1 + x * (sum(al[:i]) - 1 + zz)
            wg = w * g
            W = wg / E
            SM = SM + W
            SG = SG + q * wg
            tree(i, zz, W)

    tree(7, AD(Decimal(1)), AD(Decimal(1)))
    B = 1 + M * SM
    return B / (B + SG)


def eval_ad(pt):
    """Evaluate F, gradient, Hessian at point pt (list of 8 Decimals)."""
    vars_ = [AD.var(j, pt[j]) for j in range(N)]
    R = ratio_ad(vars_[:7], vars_[7])
    return R.v, R.g, R.H


def solve_linear(M, b):
    n = len(M)
    A = [row[:] + [b[i]] for i, row in enumerate(M)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(A[r][col]))
        A[col], A[piv] = A[piv], A[col]
        for r in range(col + 1, n):
            fac = A[r][col] / A[col][col]
            for c in range(col, n + 1):
                A[r][c] -= fac * A[col][c]
    x = [Decimal(0)] * n
    for r in range(n - 1, -1, -1):
        x[r] = (A[r][n] - sum(A[r][c] * x[c] for c in range(r + 1, n))) / A[r][r]
    return x


if __name__ == "__main__":
    # Start from previous refinement result
    pt = [
        Decimal('0.04760680601235336993403193155470573947982452657456996610043081837667488250634793'),
        Decimal('0.05984306365801384237711443183349987983283051267988871218759732509836585072614001'),
        Decimal('0.06920035735860929881978327989488299392907512171385211677845995612072246610249508'),
        Decimal('0.07606150911247396395480320815169809582288738226821106394205495337714511868989858'),
        Decimal('0.08134556283793387625061568204450063072385105735297013381649570161110318170870585'),
        Decimal('0.08576519534704255890621621142056194963099159491040394302367333124782819669776541'),
        Decimal('0.08980632879611125687473566688754181109119417890644117068710656483765420629671835'),
        Decimal('0.91667995119086908174210234181542153474387375314111986680964035926623557457933662'),
    ]

    for it in range(20):
        f, g, H = eval_ad(pt)
        gn = max(abs(v) for v in g)
        print(f"iter {it}: F={float(f):.20f} |g|={float(gn):.3e}")
        if gn < Decimal(10) ** -120:
            print("Converged!")
            break
        d = solve_linear(H, [-v for v in g])
        # Full Newton step (should be safe near minimum)
        pt = [pt[i] + d[i] for i in range(N)]

    f, g, H = eval_ad(pt)
    print(f"\nFinal F = {float(f):.20f}")
    print(f"|grad| = {float(max(abs(v) for v in g)):.3e}")
    print("\nCENTER = (")
    for v in pt:
        print(f"    '{v}',")
    print(")")
