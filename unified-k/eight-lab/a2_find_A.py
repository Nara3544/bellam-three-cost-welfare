#!/usr/bin/env python3
"""Search for a good small integer congruence matrix A for the 8-cost Hessian.

Tries scale=100 rounding of L^{-T}, then local perturbation search to maximize
the minimum diagonal-dominance margin of A^T H A at the center point.
"""
from decimal import Decimal, getcontext
import itertools

getcontext().prec = 100

N = 8

CENTER_STR = (
    '0.04760680601235336993403193155470573947982452657456996610043081837667488250634793',
    '0.05984306365801384237711443183349987983283051267988871218759732509836585072614001',
    '0.06920035735860929881978327989488299392907512171385211677845995612072246610249508',
    '0.07606150911247396395480320815169809582288738226821106394205495337714511868989858',
    '0.08134556283793387625061568204450063072385105735297013381649570161110318170870585',
    '0.08576519534704255890621621142056194963099159491040394302367333124782819669776541',
    '0.08980632879611125687473566688754181109119417890644117068710656483765420629671835',
    '0.91667995119086908174210234181542153474387375314111986680964035926623557457933662',
)
CENTER = tuple(Decimal(s) for s in CENTER_STR)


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


def cholesky(H):
    n = len(H)
    L = [[Decimal(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            s = sum(L[i][k] * L[j][k] for k in range(j))
            if i == j:
                L[i][j] = (H[i][i] - s).sqrt()
            else:
                L[i][j] = (H[i][j] - s) / L[j][j]
    return L


def invert_upper_triangular(U):
    n = len(U)
    Inv = [[Decimal(0)] * n for _ in range(n)]
    for i in range(n - 1, -1, -1):
        Inv[i][i] = 1 / U[i][i]
        for j in range(i + 1, n):
            s = sum(U[i][k] * Inv[k][j] for k in range(i + 1, j + 1))
            Inv[i][j] = -s / U[i][i]
    return Inv


def transpose(M):
    n = len(M)
    return [[M[j][i] for j in range(n)] for i in range(n)]


def margins_float(H_float, A_int):
    """Compute diagonal dominance margins of G = A^T H A in float."""
    n = len(A_int)
    A = [[float(v) for v in row] for row in A_int]
    At = transpose(A)
    # G = At @ H @ A
    tmp = [[sum(At[i][k] * H_float[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    G = [[sum(tmp[i][k] * A[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    margins = []
    for i in range(n):
        m = G[i][i] - sum(abs(G[i][j]) for j in range(n) if j != i)
        margins.append(m)
    return margins, G


if __name__ == "__main__":
    al = list(CENTER[:7])
    x = CENTER[7]
    h = Decimal(10) ** -25
    H = hess_dec(al, x, h)
    H_float = [[float(v) for v in row] for row in H]

    L = cholesky(H)
    Lt = transpose(L)
    A_exact = invert_upper_triangular(Lt)

    # Start from scale=100 rounding
    scale = Decimal(100)
    A_base = [[int((A_exact[i][j] * scale).to_integral_value(rounding="ROUND_HALF_EVEN"))
               for j in range(N)] for i in range(N)]
    for i in range(N):
        for j in range(i):
            A_base[i][j] = 0

    print("Base A (scale=100):")
    for row in A_base:
        print("  ", row)
    m, _ = margins_float(H_float, A_base)
    print(f"  margins: {[f'{v:.4f}' for v in m]}")
    print(f"  min margin: {min(m):.6f}")
    fro2 = sum(v * v for row in A_base for v in row)
    print(f"  Fro2: {fro2}, ratio: {min(m)/fro2:.6f}")

    # Local search: try perturbing each entry by ±1, ±2
    print("\nLocal search...")
    best_A = [row[:] for row in A_base]
    best_min = min(m)
    improved = True
    round_num = 0
    while improved and round_num < 20:
        improved = False
        round_num += 1
        for i in range(N):
            for j in range(i, N):
                if i == j and A_base[i][j] == 0:
                    continue
                for delta in (-2, -1, 1, 2):
                    trial = [row[:] for row in best_A]
                    trial[i][j] += delta
                    if i == j and trial[i][j] <= 0:
                        continue
                    m_trial, _ = margins_float(H_float, trial)
                    if min(m_trial) > best_min + 1e-6:
                        best_A = trial
                        best_min = min(m_trial)
                        improved = True
                        print(f"  round {round_num}: A[{i}][{j}] += {delta}, min margin = {best_min:.6f}")

    print("\nBest A:")
    for row in best_A:
        print("  ", row)
    m, G = margins_float(H_float, best_A)
    print(f"  margins: {[f'{v:.4f}' for v in m]}")
    print(f"  min margin: {min(m):.6f}")
    fro2 = sum(v * v for row in best_A for v in row)
    print(f"  Fro2: {fro2}, ratio: {min(m)/fro2:.6f}")
    print(f"  => H > I/{fro2/min(m):.2f} at center")
