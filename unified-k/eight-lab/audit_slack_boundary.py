#!/usr/bin/env python3
"""Probe boundary behavior and domain assumptions for global certificate."""
from fractions import Fraction as Q
import sys

sys.path.insert(0, ".")
from audit_slack_independent import (make_profile, forced_val, raw_val,
                                      der1_closed, cut1_closed, cut2_closed,
                                      build_L, e_val, cutoff, M)


def probe_boundary():
    """Sign of 1-F+der1 near faces of the cube."""
    print("=== Boundary probes: sign of 1-F+der1 at K=454/100 ===")
    K = Q(454, 100)

    # Face s -> 0 (x -> 1): D_1 = s -> 0
    print("-- x -> 1 (s -> 0), moderate a --")
    for x_num in (90, 99, 999, 9999, 99999):
        x = Q(x_num, x_num + 1) if x_num < 1000 else Q(x_num, 100000)
        a = [Q(v, 20) for v in (1, 2, 3, 4, 5, 6, 7)]
        try:
            p = make_profile(a, x)
            if p["d"] <= 0:
                print(f"  x={float(x):.6f}: d<=0, skip")
                continue
            F = forced_val(p, K)
            d1 = der1_closed(p, K)
            r = 1 - F + d1
            print(f"  x={float(x):.6f} s={float(p['s']):.2e}: "
                  f"1-F+der1={float(r):.6e}  d={float(p['d']):.6e}")
        except Exception as ex:
            print(f"  x={float(x):.6f}: {type(ex).__name__}: {ex}")

    # Face a_1 -> 0: q -> prod_{i>=2}(1-a_i), still positive
    print("-- a_1 -> 0 --")
    for a1_num in (10, 1, 0):
        a = [Q(a1_num, 100)] + [Q(v, 20) for v in (2, 3, 4, 5, 6, 7)]
        x = Q(1, 2)
        try:
            p = make_profile(a, x)
            F = forced_val(p, K)
            d1 = der1_closed(p, K)
            r = 1 - F + d1
            print(f"  a1={float(a[0]):.6f}: 1-F+der1={float(r):.6e} "
                  f"d={float(p['d']):.6e}")
        except Exception as ex:
            print(f"  a1={float(a[0]):.6f}: {type(ex).__name__}: {ex}")

    # Corner a -> 0 (all hazards zero): d -> 0
    print("-- all a -> 0 (corner) --")
    for scale in (10, 100, 1000):
        a = [Q(v, scale) for v in (1, 2, 3, 4, 5, 6, 7)]
        x = Q(1, 2)
        try:
            p = make_profile(a, x)
            F = forced_val(p, K)
            d1 = der1_closed(p, K)
            r = 1 - F + d1
            print(f"  a~1/{scale}: 1-F+der1={float(r):.6e} "
                  f"d={float(p['d']):.6e}")
        except Exception as ex:
            print(f"  a~1/{scale}: {type(ex).__name__}: {ex}")

    # Face a_m -> 1: q -> 0
    print("-- a_7 -> 1 (q -> 0) --")
    for a7 in (Q(9, 10), Q(99, 100), Q(999, 1000)):
        a = [Q(v, 20) for v in (1, 2, 3, 4, 5, 6)] + [a7]
        x = Q(1, 2)
        try:
            p = make_profile(a, x)
            if p["d"] <= 0:
                print(f"  a7={float(a7):.6f}: d<=0, skip")
                continue
            F = forced_val(p, K)
            d1 = der1_closed(p, K)
            r = 1 - F + d1
            print(f"  a7={float(a7):.6f}: 1-F+der1={float(r):.6e} "
                  f"d={float(p['d']):.6e} q={float(p['q']):.6e}")
        except Exception as ex:
            print(f"  a7={float(a7):.6f}: {type(ex).__name__}: {ex}")


def probe_d_positivity():
    """Can d <= 0 on the open cube?"""
    print("\n=== Can d <= 0 on (0,1)^7 x (0,1)? ===")
    import random
    random.seed(42)
    worst = None
    for trial in range(2000):
        a = [Q(random.randint(1, 999), 1000) for _ in range(M)]
        x = Q(random.randint(1, 999), 1000)
        p = make_profile(a, x)
        if worst is None or p["d"] < worst[0]:
            worst = (p["d"], a, x)
    print(f"  min d over 2000 random points: {float(worst[0]):.6e}")
    print(f"  at a={[float(v) for v in worst[1]]}, x={float(worst[2])}")

    # systematic: equal a_i = t, vary t and x
    print("  equal-a scan:")
    for t_num in range(1, 100, 10):
        t = Q(t_num, 100)
        for x_num in (10, 50, 90, 99):
            x = Q(x_num, 100)
            a = [t] * M
            p = make_profile(a, x)
            if p["d"] <= 0:
                print(f"    a={float(t):.2f} x={float(x):.2f}: "
                      f"d={float(p['d']):.6e}  *** NONPOSITIVE ***")
    print("  (no output above = all positive)")


def probe_min_margin():
    """How small does the cut2 margin get near the center?"""
    print("\n=== cut2 margin landscape near rounded center ===")
    from a2_hessian import CENTER
    a_rc = [Q(round(v * 10000), 10000) for v in CENTER[:7]]
    x_rc = Q(round(CENTER[7] * 10000), 10000)

    # perturb each coordinate by +/- delta and compute cut2 margin at
    # K = 4.54361 (where margin is only +6.15e-8)
    K = Q(454361, 100000)
    base = make_profile(a_rc, x_rc)
    F0 = forced_val(base, K)
    c2_0 = cut2_closed(base, K)
    m0 = 1 - F0 + c2_0
    print(f"  center margin: {float(m0):.6e}")

    for delta in (Q(1, 1000), Q(1, 100), Q(1, 10)):
        worst = None
        for coord in range(8):
            for sign in (-1, 1):
                a = list(a_rc)
                x = x_rc
                if coord < 7:
                    a[coord] = a[coord] + sign * delta
                    if not (0 < a[coord] < 1):
                        continue
                else:
                    x = x + sign * delta
                    if not (0 < x < 1):
                        continue
                try:
                    p = make_profile(a, x)
                    if p["d"] <= 0:
                        continue
                    F = forced_val(p, K)
                    c2 = cut2_closed(p, K)
                    m = 1 - F + c2
                    if worst is None or m < worst[0]:
                        worst = (m, coord, sign)
                except Exception:
                    continue
        if worst:
            print(f"  delta={float(delta):.4f}: worst margin "
                  f"{float(worst[0]):.6e} at coord {worst[1]} sign {worst[2]}")


if __name__ == "__main__":
    probe_boundary()
    probe_d_positivity()
    probe_min_margin()
