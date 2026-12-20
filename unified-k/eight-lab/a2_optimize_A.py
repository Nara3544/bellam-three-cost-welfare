#!/usr/bin/env python3
"""Aggressive optimization of integer congruence matrix A for 8-cost Hessian.

Uses simulated annealing / coordinate descent on integer entries to maximize
min margin of A^T H A at the center point. Goal: enable larger box (smaller h).
"""
from decimal import Decimal, getcontext
import random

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


def margins_float(H_float, A_int):
    n = len(A_int)
    A = [[float(v) for v in row] for row in A_int]
    # G = A^T H A
    # tmp = H @ A
    tmp = [[sum(H_float[i][k] * A[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    # G = A^T @ tmp
    G = [[sum(A[k][i] * tmp[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    margins = []
    for i in range(n):
        m = G[i][i] - sum(abs(G[i][j]) for j in range(n) if j != i)
        margins.append(m)
    return margins


def score(A_int, H_float):
    m = margins_float(H_float, A_int)
    fro2 = sum(v * v for row in A_int for v in row)
    return min(m) / fro2, min(m), fro2


if __name__ == "__main__":
    al = list(CENTER[:7])
    x = CENTER[7]
    h = Decimal(10) ** -25
    H = hess_dec(al, x, h)
    H_float = [[float(v) for v in row] for row in H]

    # Start from current best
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

    best_ratio, best_min, best_fro2 = score(A, H_float)
    print(f"Start: ratio={best_ratio:.6f}, min={best_min:.2f}, fro2={best_fro2}")

    rng = random.Random(42)
    improved = True
    round_num = 0
    while improved and round_num < 50:
        improved = False
        round_num += 1
        # Try all single-entry perturbations
        for i in range(N):
            for j in range(i, N):
                for delta in (-3, -2, -1, 1, 2, 3):
                    trial = [row[:] for row in A]
                    trial[i][j] += delta
                    if i == j and trial[i][j] <= 0:
                        continue
                    r, m, f = score(trial, H_float)
                    if r > best_ratio + 1e-8:
                        A = trial
                        best_ratio, best_min, best_fro2 = r, m, f
                        improved = True
                        print(f"  r{round_num}: A[{i}][{j}]+={delta}, ratio={r:.6f}")

    # Try pair perturbations on off-diagonal entries
    print("\nPair perturbations...")
    improved = True
    round_num = 0
    while improved and round_num < 20:
        improved = False
        round_num += 1
        for i in range(N):
            for j in range(i + 1, N):
                for di in (-2, -1, 1, 2):
                    for dj in (-2, -1, 1, 2):
                        trial = [row[:] for row in A]
                        trial[i][j] += di
                        # Also perturb the symmetric position in the same column
                        # (since A is upper triangular, entry (i,j) affects column j)
                        r, m, f = score(trial, H_float)
                        if r > best_ratio + 1e-8:
                            A = trial
                            best_ratio, best_min, best_fro2 = r, m, f
                            improved = True
                            print(f"  r{round_num}: A[{i}][{j}]+={di}, ratio={r:.6f}")

    print("\nFinal A:")
    for row in A:
        print("  ", row)
    print(f"ratio={best_ratio:.6f}, min={best_min:.2f}, fro2={best_fro2}")
    print(f"=> H > I/{1/best_ratio:.4f} at center")
    print(f"=> max CONST = {int(1/best_ratio)}")
