#!/usr/bin/env python3
"""Pilot 5: broad search for negative (1-F+cut2) at K* + interval AD test.

Part A: Random/diagonal search for negative (1-F+cut2) values.
Part B: Interval AD evaluation of (1-F+cut2) on boxes around CENTER.
Part C: If (1-F+cut2) > 0 everywhere, estimate certification feasibility.
"""
import sys
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions")

from fractions import Fraction as Q
from math import prod
import random
from a2_hessian import CENTER, AD, I, SCALE
from slack_check import Profile, Evaluation

N = 8
K_STAR = Q(204903, 45097)

random.seed(42)


def margin_ad(a, x, K):
    """cut2 margin (1-F+cut2) using AD arithmetic.  From slack_box.py."""
    q = prod(1 - u for u in a)
    L = [(1 - q * (1 + x * sum(a))) / q]
    D = [1 - x + x * sum(a[:i]) for i in range(8)]
    A = 0 * x
    out = 1 + 0 * x
    for i in range(7):
        h = K + A - L[i] / D[i]
        correction = 0 * x
        for j in range(i - 1):
            z = a[j] * (1 - prod(1 - u for u in a[j + 1:i]))
            B = x * z
            E = D[j + 1] - B
            child = 0 * x
            for l in range(j):
                C = a[l] * x * (1 - prod(1 - u for u in a[l + 1:j]) * (1 - a[j] + z))
                child += L[l] * C * C / (D[l + 1] * D[l + 1])
            correction += B * (L[j] * B / D[j + 1] + child) / E
        out -= q * x * a[i] * (h - correction / D[i])
        A += a[i] * (K - L[i] / D[i + 1])
        L.append((1 - a[i]) * L[i] + a[i] * K * D[i + 1])
    return out


def margin_exact(al, x, K):
    """Exact Fraction margin via slack_check.Evaluation."""
    return Evaluation(Profile(al, x), K).margin


def main():
    c = list(CENTER)
    c_al = list(c[:7])
    c_x = c[7]

    print("=== Part A: Broad search for negative (1-F+cut2) at K* ===")
    min_margin = float('inf')
    min_point = None
    neg_count = 0
    total = 0

    # Test CENTER and nearby points
    test_points = []

    # 1. CENTER itself
    test_points.append((c_al, c_x, "CENTER"))

    # 2. Random points in the cube
    for _ in range(200):
        al = [Q(random.random()) for _ in range(7)]
        x = Q(random.random())
        test_points.append((al, x, "random"))

    # 3. Points near CENTER with random displacements
    for _ in range(200):
        scale = random.choice([0.001, 0.005, 0.01, 0.02, 0.05])
        al = [c_al[i] + Q(random.uniform(-scale, scale)) for i in range(7)]
        x = c_x + Q(random.uniform(-scale, scale))
        if all(0 < a < 1 for a in al) and 0 < x < 1:
            test_points.append((al, x, f"near(±{scale})"))

    # 4. Corner-ish points
    for _ in range(50):
        al = [Q(random.choice([0.001, 0.01, 0.1, 0.5, 0.9, 0.99])) for _ in range(7)]
        x = Q(random.choice([0.001, 0.01, 0.1, 0.5, 0.9, 0.99]))
        test_points.append((al, x, "corner-ish"))

    # 5. Diagonal directions from CENTER
    for direction in range(256):
        for scale in [0.001, 0.005, 0.01, 0.02, 0.05, 0.1]:
            signs = [(direction >> i) & 1 for i in range(8)]
            al = list(c_al)
            x = c_x
            for i in range(7):
                d = scale if signs[i] else -scale
                al[i] = al[i] + Q(d).limit_denominator(10**9)
                if not (0 < al[i] < 1):
                    break
            else:
                d = scale if signs[7] else -scale
                x = x + Q(d).limit_denominator(10**9)
                if 0 < x < 1:
                    test_points.append((al, x, f"diag({scale})"))

    for al, x, label in test_points:
        total += 1
        try:
            m = margin_exact(al, x, K_STAR)
            fm = float(m)
            if fm < min_margin:
                min_margin = fm
                min_point = (al, x, label)
            if fm < 0:
                neg_count += 1
                print(f"  NEGATIVE: {fm:.3e} at {label}")
                print(f"    al={[float(a) for a in al]}")
                print(f"    x={float(x)}")
        except Exception as e:
            pass  # Skip points where evaluation fails

    print(f"  Total points tested: {total}")
    print(f"  Negative margins: {neg_count}")
    print(f"  Minimum margin: {min_margin:.6e}")
    if min_point:
        print(f"  At: {min_point[2]}")
        print(f"    al={[float(a) for a in min_point[0]]}")
        print(f"    x={float(min_point[1])}")

    print()
    print("=== Part B: Interval AD evaluation of margin on boxes ===")
    print(f"{'r':>12} {'AD lower bound':>16} {'AD upper bound':>16}")

    for n in [100, 200, 500, 1000, 2000, 5000, 10000]:
        r = Q(1, n)
        try:
            v = [AD.var(i, I.bounds(c[i] - r, c[i] + r)) for i in range(N)]
            result = margin_ad(v[:7], v[7], AD(I.bounds(K_STAR, K_STAR)))
            lo = Q(result.v.lo, SCALE)
            hi = Q(result.v.hi, SCALE)
            print(f"1/{n:<8} {float(lo):>16.3e} {float(hi):>16.3e}")
        except ArithmeticError as e:
            print(f"1/{n:<8} {'DENOM_FAIL':>16} {str(e)[:30]:>16}")

    print()
    print("=== Part C: Midpoint value + gradient at CENTER ===")
    v = [AD.var(i, I.bounds(c[i], c[i])) for i in range(N)]
    result = margin_ad(v[:7], v[7], AD(I.bounds(K_STAR, K_STAR)))
    print(f"  value: [{Q(result.v.lo, SCALE)}, {Q(result.v.hi, SCALE)}]")
    print(f"  float: {float(Q(result.v.lo, SCALE)):.6e}")
    grad_norm = sum(max(-g.lo, g.hi) for g in result.g)
    print(f"  sum|grad| (scaled): {float(Q(grad_norm, SCALE)):.6e}")
    hess_norm = sum(max(-result.H[i][j].lo, result.H[i][j].hi) for i in range(N) for j in range(N))
    print(f"  sum|Hessian| (scaled): {float(Q(hess_norm, SCALE)):.6e}")


if __name__ == "__main__":
    main()
