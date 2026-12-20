#!/usr/bin/env python3
"""High-precision Newton refinement of the 8-cost diagonal local minimum.

Uses Python decimal with 100 digits. Not a proof artifact -- the output
CENTER feeds the interval certificate a2_hessian.py.
"""
from decimal import Decimal, getcontext
from math import prod

getcontext().prec = 100

N = 8


def D(x):
    return Decimal(str(x)) if not isinstance(x, Decimal) else x


def ratio_dec(al, x):
    q = Decimal(1)
    for a in al:
        q *= (1 - a)
    M = 1 - q * (1 + x * sum(al))
    SM = Decimal(0)
    SG = Decimal(0)

    def tree(j, z, w):
        nonlocal SM, SG
        for i in range(j):
            s = Decimal(1)
            for u in range(i + 1, j):
                s *= (1 - al[u])
            s *= (1 - z)
            g = al[i] * x * (1 - s)
            zz = al[i] * s
            E = 1 + x * (sum(al[:i]) - 1 + zz)
            wg = w * g
            W = wg / E
            SM += W
            SG += q * wg
            tree(i, zz, W)

    tree(len(al), Decimal(1), Decimal(1))
    B = 1 + M * SM
    return B / (B + SG)


def grad_dec(al, x, h):
    n = len(al) + 1
    pt = list(al) + [x]
    g = []
    for i in range(n):
        pp = list(pt); pp[i] += h
        pm = list(pt); pm[i] -= h
        fp = ratio_dec(pp[:n-1], pp[n-1])
        fm = ratio_dec(pm[:n-1], pm[n-1])
        g.append((fp - fm) / (2 * h))
    return g


def hess_dec(al, x, h):
    n = len(al) + 1
    pt = list(al) + [x]
    H = [[Decimal(0)] * n for _ in range(n)]
    f0 = ratio_dec(al, x)
    for i in range(n):
        pp = list(pt); pp[i] += h
        pm = list(pt); pm[i] -= h
        fp = ratio_dec(pp[:n-1], pp[n-1])
        fm = ratio_dec(pm[:n-1], pm[n-1])
        H[i][i] = (fp - 2 * f0 + fm) / (h * h)
        for j in range(i + 1, n):
            ppp = list(pt); ppp[i] += h; ppp[j] += h
            ppm = list(pt); ppm[i] += h; ppm[j] -= h
            pmp = list(pt); pmp[i] -= h; pmp[j] += h
            pmm = list(pt); pmm[i] -= h; pmm[j] -= h
            fpp = ratio_dec(ppp[:n-1], ppp[n-1])
            fpm = ratio_dec(ppm[:n-1], ppm[n-1])
            fmp = ratio_dec(pmp[:n-1], pmp[n-1])
            fmm = ratio_dec(pmm[:n-1], pmm[n-1])
            H[i][j] = H[j][i] = (fpp - fpm - fmp + fmm) / (4 * h * h)
    return H


def solve_linear(M, b):
    """Solve M x = b by Gaussian elimination with partial pivoting."""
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


def newton_dec(al, x, iters=20):
    pt = list(al) + [x]
    n = len(pt)
    h_g = Decimal(10) ** -50
    h_H = Decimal(10) ** -25
    for it in range(iters):
        f = ratio_dec(pt[:n-1], pt[n-1])
        g = grad_dec(pt[:n-1], pt[n-1], h_g)
        gn = max(abs(v) for v in g)
        print(f"  iter {it}: F={float(f):.18f} |g|={float(gn):.3e}")
        if gn < Decimal(10) ** -80:
            break
        H = hess_dec(pt[:n-1], pt[n-1], h_H)
        d = solve_linear(H, [-v for v in g])
        step = Decimal(1)
        for _ in range(30):
            trial = [pt[i] + step * d[i] for i in range(n)]
            if all(0 < v < 1 for v in trial):
                ft = ratio_dec(trial[:n-1], trial[n-1])
                if ft < f:
                    pt = trial
                    break
            step *= Decimal("0.5")
        else:
            print("  line search failed")
            break
    return pt[:n-1], pt[n-1]


if __name__ == "__main__":
    a0 = [D(4760681) / D(10**8), D(5984306) / D(10**8), D(6920037) / D(10**8),
          D(7606151) / D(10**8), D(8134557) / D(10**8), D(8576518) / D(10**8),
          D(8980633) / D(10**8)]
    x0 = D(91667995) / D(10**8)
    print(f"witness F={float(ratio_dec(a0, x0)):.18f}")
    al, x = newton_dec(a0, x0, iters=10)
    f = ratio_dec(al, x)
    print(f"\nRefined F={float(f):.20f}")
    print("CENTER = (")
    for v in al:
        print(f"  '{v:.80f}',")
    print(f"  '{x:.80f}',")
    print(")")
    g = grad_dec(al, x, Decimal(10) ** -50)
    print(f"|grad| = {float(max(abs(v) for v in g)):.3e}")
