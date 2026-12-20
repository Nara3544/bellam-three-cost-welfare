#!/usr/bin/env python3
"""Pilot 4: negative set of improved residual (1-F+cut2) at K* vs (1-F).

Key question: is the negative set of (1-F+cut2) smaller than that of (1-F)?
If so, the SLACK improved bound could shrink the exterior box enough for
the direct checker to cover the interior.
"""
import sys
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions")

from fractions import Fraction as Q
from math import prod
from a2_hessian import CENTER
from slack_check import Profile, Evaluation

N = 8
K_STAR = Q(204903, 45097)
K_454 = Q(227, 50)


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


def main():
    c = list(CENTER)
    c_al = list(c[:7])
    c_x = c[7]

    print("=== Improved residual (1-F+cut2) at CENTER ===")
    for K, name in [(K_454, "4.54"), (K_STAR, "K*")]:
        f = forced_residual(c_al, c_x, K)
        ev = Evaluation(Profile(c_al, c_x), K)
        margin = ev.margin  # = cut2 + (1-F) = 1-F+cut2
        print(f"  K={name}: 1-F={float(f):+.3e}  1-F+cut2={float(margin):+.3e}")

    print()
    print("=== Boundary of {1-F+cut2 < 0} at K* along each axis ===")
    print(f"{'axis':>4} {'dir':>4} {'boundary_1F':>14} {'boundary_1Fcut2':>14} {'ratio':>8}")
    for axis in range(8):
        for direction in [1, -1]:
            # Boundary for 1-F
            lo_d, hi_d = Q(0), Q(1, 2)
            for _ in range(40):
                mid_d = (lo_d + hi_d) / 2
                al = list(c_al)
                x = c_x
                if axis < 7:
                    al[axis] = al[axis] + direction * mid_d
                    if not (0 < al[axis] < 1):
                        hi_d = mid_d; continue
                else:
                    x = x + direction * mid_d
                    if not (0 < x < 1):
                        hi_d = mid_d; continue
                if forced_residual(al, x, K_STAR) < 0:
                    lo_d = mid_d
                else:
                    hi_d = mid_d
            b_1f = float((lo_d + hi_d) / 2)

            # Boundary for 1-F+cut2
            lo_d, hi_d = Q(0), Q(1, 2)
            for _ in range(40):
                mid_d = (lo_d + hi_d) / 2
                al = list(c_al)
                x = c_x
                if axis < 7:
                    al[axis] = al[axis] + direction * mid_d
                    if not (0 < al[axis] < 1):
                        hi_d = mid_d; continue
                else:
                    x = x + direction * mid_d
                    if not (0 < x < 1):
                        hi_d = mid_d; continue
                ev = Evaluation(Profile(al, x), K_STAR)
                if ev.margin < 0:
                    lo_d = mid_d
                else:
                    hi_d = mid_d
            b_1fcut2 = float((lo_d + hi_d) / 2)

            ratio = b_1fcut2 / b_1f if b_1f > 0 else float('inf')
            print(f"{axis:>4} {'+' if direction>0 else '-':>4} {b_1f:>14.8f} {b_1fcut2:>14.8f} {ratio:>8.4f}")

    print()
    print("=== Values along axis 0 (a_1) at K* ===")
    print(f"{'disp':>10} {'1-F':>12} {'1-F+cut2':>12} {'R':>12}")
    from diag_bridge_pilot3 import direct_residual_exact
    for disp in [Q(0), Q(1, 10000), Q(1, 5000), Q(1, 2000), Q(1, 1000), Q(1, 500), Q(1, 200), Q(1, 100), Q(1, 50)]:
        for direction in [1, -1]:
            if disp == 0 and direction == -1:
                continue
            al = list(c_al)
            x = c_x
            al[0] = al[0] + direction * disp
            if not (0 < al[0] < 1):
                continue
            f = forced_residual(al, x, K_STAR)
            ev = Evaluation(Profile(al, x), K_STAR)
            R = direct_residual_exact(al, x)
            print(f"{float(direction*disp):>10.6f} {float(f):>12.3e} {float(ev.margin):>12.3e} {float(R):>12.3e}")

    print()
    print("=== Summary: max boundary comparison ===")
    max_1f = 0.0
    max_1fcut2 = 0.0
    for axis in range(8):
        for direction in [1, -1]:
            lo_d, hi_d = Q(0), Q(1, 2)
            for _ in range(40):
                mid_d = (lo_d + hi_d) / 2
                al = list(c_al)
                x = c_x
                if axis < 7:
                    al[axis] = al[axis] + direction * mid_d
                    if not (0 < al[axis] < 1):
                        hi_d = mid_d; continue
                else:
                    x = x + direction * mid_d
                    if not (0 < x < 1):
                        hi_d = mid_d; continue
                if forced_residual(al, x, K_STAR) < 0:
                    lo_d = mid_d
                else:
                    hi_d = mid_d
            max_1f = max(max_1f, float((lo_d + hi_d) / 2))

            lo_d, hi_d = Q(0), Q(1, 2)
            for _ in range(40):
                mid_d = (lo_d + hi_d) / 2
                al = list(c_al)
                x = c_x
                if axis < 7:
                    al[axis] = al[axis] + direction * mid_d
                    if not (0 < al[axis] < 1):
                        hi_d = mid_d; continue
                else:
                    x = x + direction * mid_d
                    if not (0 < x < 1):
                        hi_d = mid_d; continue
                ev = Evaluation(Profile(al, x), K_STAR)
                if ev.margin < 0:
                    lo_d = mid_d
                else:
                    hi_d = mid_d
            max_1fcut2 = max(max_1fcut2, float((lo_d + hi_d) / 2))

    print(f"  Max {1-F < 0} boundary:     {max_1f:.8f}")
    print(f"  Max {{1-F+cut2 < 0}} boundary: {max_1fcut2:.8f}")
    print(f"  Ratio: {max_1fcut2/max_1f:.4f}")
    print(f"  Orthant certified radius:  {1/1200:.8f}")
    print(f"  Gap ratio (1-F+cut2 / orthant): {max_1fcut2/(1/1200):.1f}x")


if __name__ == "__main__":
    main()
