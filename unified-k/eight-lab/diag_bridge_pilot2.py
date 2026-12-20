#!/usr/bin/env python3
"""Pilot 2: test cheap interval/Taylor checker on direct residual R.

For boxes at varying positions and sizes, compute rigorous lower bounds on
R = 180388*B - 819612*SG using interval AD.  Handles denominator
positivity failures gracefully.
"""
import sys
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions")

from fractions import Fraction as Q
from math import prod
from a2_hessian import AD, I, SCALE, CENTER

N = 8


def direct_residual_ad(al, x):
    """R = 180388*B - 819612*SG using AD arithmetic."""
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
    """Evaluate R on box [lo,hi] with full AD.  Raises ArithmeticError if
    any denominator interval is nonpositive."""
    v = [AD.var(i, I.bounds(lo[i], hi[i])) for i in range(N)]
    return direct_residual_ad(v[:7], v[7])


def eval_midpoint(lo, hi):
    """Evaluate R at midpoint with full AD."""
    mid = [(lo[i] + hi[i]) / 2 for i in range(N)]
    v = [AD.var(i, I.bounds(mid[i], mid[i])) for i in range(N)]
    return direct_residual_ad(v[:7], v[7])


def norm(v):
    return max(-v.lo, v.hi)


def try_bound(lo, hi, method):
    """Try to compute a lower bound; return None on denominator failure."""
    try:
        if method == "interval":
            J = eval_box(lo, hi)
            return Q(J.v.lo, SCALE)
        elif method == "taylor1":
            mid = [(lo[i] + hi[i]) / 2 for i in range(N)]
            r = max((hi[i] - lo[i]) / 2 for i in range(N))
            Jmid = eval_midpoint(lo, hi)
            Jbox = eval_box(lo, hi)
            grad_bound = sum(norm(g) for g in Jbox.g)
            return Q(Jmid.v.lo, SCALE) - Q(r * grad_bound, SCALE)
        elif method == "taylor2":
            mid = [(lo[i] + hi[i]) / 2 for i in range(N)]
            r = max((hi[i] - lo[i]) / 2 for i in range(N))
            Jmid = eval_midpoint(lo, hi)
            Jbox = eval_box(lo, hi)
            grad_mid = sum(norm(g) for g in Jmid.g)
            hess_box = sum(norm(Jbox.H[i][j]) for i in range(N) for j in range(N))
            return (Q(Jmid.v.lo, SCALE)
                    - Q(r * grad_mid, SCALE)
                    - Q(r * r * hess_box, 2 * SCALE))
        elif method == "taylor2c":
            mid = [(lo[i] + hi[i]) / 2 for i in range(N)]
            r = max((hi[i] - lo[i]) / 2 for i in range(N))
            Jmid = eval_midpoint(lo, hi)
            Jbox = eval_box(lo, hi)
            grad_mid = sum(norm(g) for g in Jmid.g)
            err = sum(norm(Jbox.H[i][j] - Jmid.H[i][j]) for i in range(N) for j in range(N))
            return (Q(Jmid.v.lo, SCALE)
                    - Q(r * grad_mid, SCALE)
                    - Q(r * r * err, 2 * SCALE))
    except ArithmeticError:
        return None


def fmt(v):
    if v is None:
        return "DENOM_FAIL"
    return f"{float(v):>14.3e}"


def main():
    c = list(CENTER)

    print("=== Box size scan at CENTER ===")
    print(f"{'r':>12} {'interval':>14} {'taylor1':>14} {'taylor2':>14} {'taylor2c':>14}")
    for n in [100, 200, 500, 1000, 1200, 2000, 3000, 5000, 10000, 20000]:
        r = Q(1, n)
        lo = [max(Q(0), ci - r) for ci in c]
        hi = [min(Q(1), ci + r) for ci in c]
        b0 = try_bound(lo, hi, "interval")
        b1 = try_bound(lo, hi, "taylor1")
        b2 = try_bound(lo, hi, "taylor2")
        b2c = try_bound(lo, hi, "taylor2c")
        print(f"1/{n:<8} {fmt(b0)} {fmt(b1)} {fmt(b2)} {fmt(b2c)}")

    print()
    print("=== Boxes shifted from CENTER (r=1/200, various offsets) ===")
    print(f"{'axis':>4} {'offset':>10} {'interval':>14} {'taylor1':>14} {'taylor2':>14} {'taylor2c':>14}")
    r = Q(1, 200)
    for axis in range(8):
        for off in [Q(1, 50), Q(1, 20), Q(1, 10), Q(1, 5), Q(-1, 50), Q(-1, 20), Q(-1, 10), Q(-1, 5)]:
            lo = [max(Q(0), ci - r) for ci in c]
            hi = [min(Q(1), ci + r) for ci in c]
            lo[axis] = max(Q(0), lo[axis] + off)
            hi[axis] = min(Q(1), hi[axis] + off)
            if lo[axis] >= hi[axis]:
                continue
            b0 = try_bound(lo, hi, "interval")
            b1 = try_bound(lo, hi, "taylor1")
            b2 = try_bound(lo, hi, "taylor2")
            b2c = try_bound(lo, hi, "taylor2c")
            print(f"{axis:>4} {float(off):>10.4f} {fmt(b0)} {fmt(b1)} {fmt(b2)} {fmt(b2c)}")

    print()
    print("=== Corner and edge boxes (large regions far from CENTER) ===")
    print(f"{'description':>30} {'interval':>14} {'taylor1':>14} {'taylor2':>14}")
    # Test boxes of size 1/4 at various positions
    r = Q(1, 4)
    positions = [
        ("corner (0,...,0)", [Q(0)]*N, [r]*N),
        ("corner (1,...,1)", [1-r]*N, [Q(1)]*N),
        ("edge a1=0, rest mid", None, None),
        ("CENTER box r=1/4", [max(Q(0),ci-r) for ci in c], [min(Q(1),ci+r) for ci in c]),
    ]
    # Edge: a1 near 0, others spread
    lo_edge = [Q(0)] + [max(Q(0), ci - r) for ci in c[1:]]
    hi_edge = [r] + [min(Q(1), ci + r) for ci in c[1:]]
    positions[2] = ("edge a1=0", lo_edge, hi_edge)

    for desc, lo, hi in positions:
        if lo is None:
            continue
        b0 = try_bound(lo, hi, "interval")
        b1 = try_bound(lo, hi, "taylor1")
        b2 = try_bound(lo, hi, "taylor2")
        print(f"{desc:>30} {fmt(b0)} {fmt(b1)} {fmt(b2)}")

    print()
    print("=== Systematic grid: 2^8 = 256 boxes of size 1/2 ===")
    print("Testing if pure interval evaluation certifies R>0 on half-cube boxes...")
    r = Q(1, 2)
    certified = 0
    failed = 0
    denom_fail = 0
    for mask in range(256):
        lo = [Q(0) if (mask >> i) & 1 == 0 else Q(1, 2) for i in range(N)]
        hi = [Q(1, 2) if (mask >> i) & 1 == 0 else Q(1) for i in range(N)]
        b0 = try_bound(lo, hi, "interval")
        if b0 is None:
            denom_fail += 1
        elif b0 > 0:
            certified += 1
        else:
            failed += 1
    print(f"  certified R>0: {certified}/256")
    print(f"  failed (R<=0 possible): {failed}/256")
    print(f"  denominator failure: {denom_fail}/256")


if __name__ == "__main__":
    main()
