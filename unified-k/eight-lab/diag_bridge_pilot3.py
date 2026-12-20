#!/usr/bin/env python3
"""Pilot 3: orthant-wise curvature on arbitrary boxes + H_K* boundary map.

Part A: Orthant method on boxes at CENTER and shifted positions.
Part B: Map H_K* negative set boundary along each axis (binary search).
Part C: Compare 1-F vs 1-F+cut2 vs R along axes.
"""
import sys
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions")

from fractions import Fraction as Q
from math import prod
from itertools import product
from a2_hessian import AD, I, SCALE, CENTER

N = 8
K_STAR = Q(204903, 45097)
K_454 = Q(227, 50)


def direct_residual_ad(al, x):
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

    tree(7, 1 + 0 * al[0], 1 + 0 * al[0])
    B = 1 + M * SM
    return 180388 * B - 819612 * SG


def eval_box(lo, hi):
    v = [AD.var(i, I.bounds(lo[i], hi[i])) for i in range(N)]
    return direct_residual_ad(v[:7], v[7])


def eval_mid(lo, hi):
    mid = [(lo[i] + hi[i]) / 2 for i in range(N)]
    v = [AD.var(i, I.bounds(mid[i], mid[i])) for i in range(N)]
    return direct_residual_ad(v[:7], v[7])


def norm(v):
    return max(-v.lo, v.hi)


def positive(M):
    prev = 1
    for k in range(8):
        pivot = M[k][k]
        if pivot <= 0:
            return False
        for i in range(k + 1, 8):
            for j in range(i, 8):
                M[i][j], rem = divmod(pivot * M[i][j] - M[k][i] * M[k][j], prev)
                assert rem == 0
        prev = pivot
    return True


def symmetrize(H):
    """Take union of H[i][j] and H[j][i] intervals for symmetry."""
    S = [[None] * N for _ in range(N)]
    for i in range(N):
        for j in range(N):
            lo = min(H[i][j].lo, H[j][i].lo)
            hi = max(H[i][j].hi, H[j][i].hi)
            S[i][j] = I(lo, hi)
    return S


def orthant_bound(lo, hi):
    """curvature.py-style orthant-wise lower bound on R over [lo,hi]."""
    try:
        mid = eval_mid(lo, hi)
        box = eval_box(lo, hi)
    except ArithmeticError:
        return None, False, "denom"

    r = max((hi[i] - lo[i]) / 2 for i in range(N))
    H = symmetrize(box.H)

    available = mid.v.lo - r * sum(norm(g) for g in mid.g)
    if available <= 0:
        return Q(available, SCALE), False, "available<=0"

    shift = int(available * 9 / (40 * r * r))
    if shift <= 0:
        return Q(available, SCALE), False, "shift<=0"

    for tail in product([-1, 1], repeat=7):
        sign = (1,) + tail
        M = [[(H[i][j].lo if sign[i] == sign[j] else H[i][j].hi)
              + (shift if i == j else 0) for j in range(N)] for i in range(N)]
        if not positive(M):
            return None, False, "not PD"

    bound = Q(available - 4 * shift * r * r, SCALE)
    return bound, bound > 0, "ok"


def forced_residual(al, x, K):
    q = prod(1 - a for a in al)
    A, L, D = Q(0), 1/q - 1 - x*sum(al), 1 - x
    total = Q(0)
    for u in al:
        total += q * x * u * (K + A - L/D)
        D += x * u
        A += u * (K - L/D)
        L = (1 - u)*L + u * K * D
    return 1 - total


def direct_residual_exact(al, x):
    """Exact Fraction direct residual."""
    q = prod(1 - a for a in al)
    M = 1 - q * (1 + x * sum(al))
    SM = Q(0)
    SG = Q(0)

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

    tree(7, Q(1), Q(1))
    B = 1 + M * SM
    return 180388 * B - 819612 * SG


def main():
    c = list(CENTER)

    print("=== Part A: Orthant method on boxes at CENTER ===")
    print(f"{'r':>12} {'bound':>14} {'ok':>5} {'reason':>12}")
    for n in [500, 1000, 1200, 1500, 2000, 3000, 5000, 10000]:
        r = Q(1, n)
        lo = [max(Q(0), ci - r) for ci in c]
        hi = [min(Q(1), ci + r) for ci in c]
        bound, ok, reason = orthant_bound(lo, hi)
        bstr = f"{float(bound):>14.3e}" if bound is not None else f"{'FAIL':>14}"
        print(f"1/{n:<8} {bstr} {str(ok):>5} {reason:>12}")

    print()
    print("=== Part A2: Orthant on shifted boxes (r=1/500) ===")
    print(f"{'axis':>4} {'offset':>10} {'bound':>14} {'ok':>5} {'reason':>12}")
    r = Q(1, 500)
    for axis in range(8):
        for off in [Q(1, 200), Q(1, 100), Q(1, 50), Q(-1, 200), Q(-1, 100), Q(-1, 50)]:
            lo = [max(Q(0), ci - r) for ci in c]
            hi = [min(Q(1), ci + r) for ci in c]
            lo[axis] = max(Q(0), lo[axis] + off)
            hi[axis] = min(Q(1), hi[axis] + off)
            if lo[axis] >= hi[axis]:
                continue
            bound, ok, reason = orthant_bound(lo, hi)
            bstr = f"{float(bound):>14.3e}" if bound is not None else f"{'FAIL':>14}"
            print(f"{axis:>4} {float(off):>10.4f} {bstr} {str(ok):>5} {reason:>12}")

    print()
    print("=== Part B: H_K* negative-set boundary along each axis ===")
    print(f"{'axis':>4} {'dir':>4} {'boundary':>12}")
    boundaries = {}
    for axis in range(8):
        for direction in [1, -1]:
            lo_d = Q(0)
            hi_d = Q(1, 2)
            for _ in range(40):
                mid_d = (lo_d + hi_d) / 2
                al = list(c[:7])
                x = c[7]
                if axis < 7:
                    al[axis] = al[axis] + direction * mid_d
                    if not (0 < al[axis] < 1):
                        hi_d = mid_d
                        continue
                else:
                    x = x + direction * mid_d
                    if not (0 < x < 1):
                        hi_d = mid_d
                        continue
                f = forced_residual(al, x, K_STAR)
                if f < 0:
                    lo_d = mid_d
                else:
                    hi_d = mid_d
            boundary = float((lo_d + hi_d) / 2)
            boundaries[(axis, direction)] = boundary
            print(f"{axis:>4} {'+' if direction>0 else '-':>4} {boundary:>12.8f}")

    # Summary: max boundary over all axes
    max_boundary = max(boundaries.values())
    print(f"\nMax boundary: {max_boundary:.8f} (approx box radius containing negative set)")

    print()
    print("=== Part C: 1-F vs R along axes at K* ===")
    print(f"{'axis':>4} {'dir':>4} {'disp':>10} {'1-F@K*':>12} {'R':>12}")
    for axis in range(8):
        for direction in [1, -1]:
            for disp in [Q(1, 2000), Q(1, 1000), Q(1, 500), Q(1, 200), Q(1, 100)]:
                al = list(c[:7])
                x = c[7]
                if axis < 7:
                    al[axis] = al[axis] + direction * disp
                    if not (0 < al[axis] < 1):
                        continue
                else:
                    x = x + direction * disp
                    if not (0 < x < 1):
                        continue
                f = forced_residual(al, x, K_STAR)
                R = direct_residual_exact(al, x)
                print(f"{axis:>4} {'+' if direction>0 else '-':>4} {float(disp):>10.6f} {float(f):>12.3e} {float(R):>12.3e}")


if __name__ == "__main__":
    main()
