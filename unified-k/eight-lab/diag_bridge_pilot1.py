#!/usr/bin/env python3
"""Pilot 1: map forced residual (1-F) and direct residual R around CENTER.

Evaluates pointwise (exact Fraction) on a grid of displacement patterns
to characterize:
  - {H_4.54 < 0}  (forced residual negative at K=4.54)
  - {H_K* < 0}    (forced residual negative at milestone odds)
  - {R <= 0}      (direct residual nonpositive at milestone)
  - welfare landscape

Sign of H_K = sign of (1-F) since H_K = t*(1-F)*prod D_i with t*prod D_i > 0
on the open cube.  No polynomial expansion needed for pointwise evaluation.
"""
import sys
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions")

from fractions import Fraction as Q
from math import prod
from a2_hessian import CENTER

# Milestone odds
K_STAR = Q(204903, 45097)
K_454 = Q(227, 50)


def forced_residual(al, x, K):
    """1 - F where F = q * sum W_i h(U_i) is the forced score."""
    q = prod(1 - a for a in al)
    A, L, D = Q(0), 1/q - 1 - x*sum(al), 1 - x
    total = Q(0)
    for u in al:
        total += q * x * u * (K + A - L/D)
        D += x * u
        A += u * (K - L/D)
        L = (1 - u)*L + u * K * D
    return 1 - total


def direct_residual(al, x):
    """R = 180388*B - 819612*SG from the actual diagonal tree."""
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
    return 180388 * B - 819612 * SG, B, SG


def welfare(al, x):
    _, B, SG = direct_residual(al, x)
    return B / (B + SG)


def main():
    # Convert CENTER to (a_1..a_7, x) — CENTER has 7 hazards + x
    c_al = list(CENTER[:7])
    c_x = CENTER[7]

    print(f"CENTER a: {[float(v) for v in c_al]}")
    print(f"CENTER x: {float(c_x)}")
    print(f"K* = {float(K_STAR):.10f}  K_4.54 = {float(K_454):.10f}")
    print()

    # At CENTER itself
    f454 = forced_residual(c_al, c_x, K_454)
    fstar = forced_residual(c_al, c_x, K_STAR)
    R, B, SG = direct_residual(c_al, c_x)
    w = B / (B + SG)
    print(f"At CENTER:")
    print(f"  1-F at K=4.54:  {float(f454):+.6e}")
    print(f"  1-F at K*:      {float(fstar):+.6e}")
    print(f"  R (direct):     {float(R):+.6e}")
    print(f"  welfare:        {float(w):.10f}  (target 0.819612)")
    print(f"  B={float(B):.6f}  SG={float(SG):.6f}")
    print()

    # Grid scan: scale displacements along each axis independently
    # and along the diagonal direction
    print("=== Axis-aligned scans (one coordinate displaced, others at CENTER) ===")
    print(f"{'axis':>4} {'disp':>10} {'1-F@4.54':>12} {'1-F@K*':>12} {'R':>12} {'welfare':>12}")
    for axis in range(8):
        for disp in [Q(1, 10000), Q(1, 1000), Q(1, 100), Q(1, 50), Q(-1, 10000), Q(-1, 1000), Q(-1, 100), Q(-1, 50)]:
            al = list(c_al)
            x = c_x
            if axis < 7:
                al[axis] = al[axis] + disp
            else:
                x = x + disp
            # Keep in (0,1)
            if axis < 7 and not (0 < al[axis] < 1):
                continue
            if axis == 7 and not (0 < x < 1):
                continue
            f454 = forced_residual(al, x, K_454)
            fstar = forced_residual(al, x, K_STAR)
            R, B, SG = direct_residual(al, x)
            w = B / (B + SG)
            print(f"{axis:>4} {float(disp):>10.6f} {float(f454):>12.3e} {float(fstar):>12.3e} {float(R):>12.3e} {float(w):>12.8f}")

    print()
    print("=== Uniform scaling: all coordinates displaced by same relative amount ===")
    print(f"{'scale':>10} {'1-F@4.54':>12} {'1-F@K*':>12} {'R':>12} {'welfare':>12}")
    for scale in [Q(1, 10000), Q(1, 1000), Q(1, 500), Q(1, 200), Q(1, 100), Q(1, 50),
                   Q(-1, 10000), Q(-1, 1000), Q(-1, 500), Q(-1, 200), Q(-1, 100), Q(-1, 50)]:
        al = [a * (1 + scale) for a in c_al]
        x = c_x * (1 + scale)
        if not all(0 < a < 1 for a in al) or not (0 < x < 1):
            continue
        f454 = forced_residual(al, x, K_454)
        fstar = forced_residual(al, x, K_STAR)
        R, B, SG = direct_residual(al, x)
        w = B / (B + SG)
        print(f"{float(scale):>10.6f} {float(f454):>12.3e} {float(fstar):>12.3e} {float(R):>12.3e} {float(w):>12.8f}")

    print()
    print("=== Additive displacement: all coordinates += d ===")
    print(f"{'d':>10} {'1-F@4.54':>12} {'1-F@K*':>12} {'R':>12} {'welfare':>12}")
    for d in [Q(1, 10000), Q(1, 1000), Q(1, 500), Q(1, 200), Q(1, 100), Q(1, 50),
               Q(-1, 10000), Q(-1, 1000), Q(-1, 500), Q(-1, 200), Q(-1, 100), Q(-1, 50)]:
        al = [a + d for a in c_al]
        x = c_x + d
        if not all(0 < a < 1 for a in al) or not (0 < x < 1):
            continue
        f454 = forced_residual(al, x, K_454)
        fstar = forced_residual(al, x, K_STAR)
        R, B, SG = direct_residual(al, x)
        w = B / (B + SG)
        print(f"{float(d):>10.6f} {float(f454):>12.3e} {float(fstar):>12.3e} {float(R):>12.3e} {float(w):>12.8f}")


if __name__ == "__main__":
    main()
