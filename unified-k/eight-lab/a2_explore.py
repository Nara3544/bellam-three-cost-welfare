#!/usr/bin/env python3
"""Explore the 8-cost equal-profit diagonal landscape. Float64, for search only.

Not a proof artifact. Used to locate the approximate local minimum that the
interval Hessian certificate (a2_hessian.py) will rigorously enclose.
"""
import sys
from math import prod

N = 8  # 7 hazards + x


def ratio_float(al, x):
    """Float64 evaluation of F = B/(B+L) for the equal-profit staircase.

    al: list of k-1 hazards, x: the common Y coordinate (x = 1-s).
    Mirrors the recursion in seven-cost/verify_diagonal_hessian.py `ratio`.
    """
    q = prod(1.0 - a for a in al)
    M = 1.0 - q * (1.0 + x * sum(al))
    SM = 0.0
    SG = 0.0

    def tree(j, z, w):
        nonlocal SM, SG
        for i in range(j):
            s = prod(1.0 - al[u] for u in range(i + 1, j)) * (1.0 - z)
            g = al[i] * x * (1.0 - s)
            zz = al[i] * s
            E = 1.0 + x * (sum(al[:i]) - 1.0 + zz)
            wg = w * g
            W = wg / E
            SM += W
            SG += q * wg
            tree(i, zz, W)

    tree(len(al), 1.0, 1.0)
    B = 1.0 + M * SM
    return B / (B + SG)


def grad_float(al, x, h=1e-7):
    """Central finite-difference gradient."""
    n = len(al) + 1
    pt = list(al) + [x]
    g = [0.0] * n
    for i in range(n):
        pp = list(pt); pp[i] += h
        pm = list(pt); pm[i] -= h
        fp = ratio_float(pp[:n-1], pp[n-1])
        fm = ratio_float(pm[:n-1], pm[n-1])
        g[i] = (fp - fm) / (2 * h)
    return g


def hess_float(al, x, h=1e-5):
    """Central finite-difference Hessian."""
    n = len(al) + 1
    pt = list(al) + [x]
    H = [[0.0] * n for _ in range(n)]
    f0 = ratio_float(al, x)
    for i in range(n):
        pp = list(pt); pp[i] += h
        pm = list(pt); pm[i] -= h
        fp = ratio_float(pp[:n-1], pp[n-1])
        fm = ratio_float(pm[:n-1], pm[n-1])
        H[i][i] = (fp - 2 * f0 + fm) / (h * h)
        for j in range(i + 1, n):
            ppp = list(pt); ppp[i] += h; ppp[j] += h
            ppm = list(pt); ppm[i] += h; ppm[j] -= h
            pmp = list(pt); pmp[i] -= h; pmp[j] += h
            pmm = list(pt); pmm[i] -= h; pmm[j] -= h
            fpp = ratio_float(ppp[:n-1], ppp[n-1])
            fpm = ratio_float(ppm[:n-1], ppm[n-1])
            fmp = ratio_float(pmp[:n-1], pmp[n-1])
            fmm = ratio_float(pmm[:n-1], pmm[n-1])
            H[i][j] = H[j][i] = (fpp - fpm - fmp + fmm) / (4 * h * h)
    return H


def newton(al, x, iters=50, tol=1e-14):
    """Newton iteration with numerical gradient/Hessian."""
    pt = list(al) + [x]
    n = len(pt)
    for it in range(iters):
        f = ratio_float(pt[:n-1], pt[n-1])
        g = grad_float(pt[:n-1], pt[n-1])
        gn = max(abs(v) for v in g)
        print(f"  iter {it}: F={f:.18f} |g|={gn:.3e}")
        if gn < tol:
            break
        H = hess_float(pt[:n-1], pt[n-1])
        # Solve H d = -g via Gaussian elimination
        M = [row[:] + [-g[i]] for i, row in enumerate(H)]
        for col in range(n):
            piv = max(range(col, n), key=lambda r: abs(M[r][col]))
            M[col], M[piv] = M[piv], M[col]
            for r in range(col + 1, n):
                fac = M[r][col] / M[col][col]
                for c in range(col, n + 1):
                    M[r][c] -= fac * M[col][c]
        d = [0.0] * n
        for r in range(n - 1, -1, -1):
            d[r] = (M[r][n] - sum(M[r][c] * d[c] for c in range(r + 1, n))) / M[r][r]
        # Damped step
        step = 1.0
        for _ in range(20):
            trial = [pt[i] + step * d[i] for i in range(n)]
            if all(0 < v < 1 for v in trial):
                ft = ratio_float(trial[:n-1], trial[n-1])
                if ft < f:
                    pt = trial
                    break
            step *= 0.5
        else:
            print("  line search failed")
            break
    return pt[:n-1], pt[n-1]


if __name__ == "__main__":
    # 8-cost witness from unified-k/breaker/witnesses_k8_9_10.json
    a0 = [4760681 / 10**8, 5984306 / 10**8, 6920037 / 10**8, 7606151 / 10**8,
          8134557 / 10**8, 8576518 / 10**8, 8980633 / 10**8]
    x0 = 91667995 / 10**8
    print(f"witness: F={ratio_float(a0, x0):.18f}")
    g0 = grad_float(a0, x0)
    print(f"witness |grad|={max(abs(v) for v in g0):.3e}")
    print("grad:", [f"{v:.3e}" for v in g0])

    print("\nRunning Newton from witness...")
    al, x = newton(a0, x0, iters=30)
    print(f"\nRefined: F={ratio_float(al, x):.18f}")
    print("a =", [f"{v:.18f}" for v in al])
    print(f"x = {x:.18f}")
    g = grad_float(al, x)
    print(f"|grad|={max(abs(v) for v in g):.3e}")
