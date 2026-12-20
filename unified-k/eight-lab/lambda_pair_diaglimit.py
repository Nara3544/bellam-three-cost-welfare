#!/usr/bin/env python3
"""Exact near-diagonal limit of R(t) = Delta_h(t)/(t*root_dec) as u -> v (FIRST_PAIR_WEIGHT §6.1).

From the exact factored form (lambda_pair_poly.py)

    Delta_h(t)/(u-v) = [t(r+uv)-r]/D1(t) + (1-t) N2(t)/D2(t),

the limit u -> v = c (r fixed) exists and equals, with C = r+c, w = c^2,

    dDelta(t; c, r) = [t(r+c^2)-r]/(r+c(1-c)t)^2
                      + (1-t)[C^2(r+2c) - C^2 c^2 t + c^4 t^2]
                        / [(C+ct)^2 (C-c^2 t)^2],

and since root_dec ~ (u-v) c^2/(r C^2),

    L(t; c, r) := lim_{u->c} R(t; u, c, r)
               = r C^2/(c^2 t) * dDelta(t; c, r).

This script verifies the limit exactly (R(t; c+eps, c, r) - L(t; c, r) -> 0
for eps = 10^-k, all in Fraction arithmetic) and computes exact grid maxima
of L over t, giving a rigorous lower bound for the infimum of any valid
constant envelope Lambda on D'.

Modes (single core, standard library only, run with -B, assertions on):
  limit     Verify the limit identity at exact points; write
            lambda_pair_diaglimit.json with grid maxima.
"""
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions")

from first_pair_weight import delta_h, root_decrease
from adjacent_gate import A_CAP, R_LO, R_HI

def dDelta(t, c, r):
    """lim_{u->c} Delta_h(t; u, c, r)/(u-c), exact."""
    C = r + c
    w = c * c
    D1 = (r + c * (1 - c) * t) ** 2
    D2 = (C + c * t) ** 2 * (C - w * t) ** 2
    N2 = C * C * (r + 2 * c) - C * C * w * t + w * w * t * t
    return (t * (r + w) - r) / D1 + (1 - t) * N2 / D2

def L_limit(t, c, r):
    """lim_{u->c} R(t; u, c, r) = lim Delta_h/(t*root_dec), exact."""
    C = r + c
    return dDelta(t, c, r) * r * C * C / (c * c * t)

def R_exact(u, v, r, t):
    return delta_h(u, v, r, t) / (t * root_decrease(u, v, r))

def mode_limit(out_path):
    # 1) verify the limit at exact points: R(c+eps) - L -> 0
    print("limit verification (exact Fractions; differences shown as floats):")
    checks = [
        (Q(3, 10), Q(15, 64), Q(27, 50)),
        (Q(1, 10), Q(1, 10), Q(1, 2)),
        (Q(1, 20), Q(19, 1000) + Q(1, 10**6), Q(1, 5)),
        (Q(29, 100), R_HI, Q(3, 5)),
    ]
    worst = None
    for (c, r, t) in checks:
        L = L_limit(t, c, r)
        row = []
        for k in range(2, 8):
            eps = Q(1, 10 ** k)
            diff = R_exact(c + eps, c, r, t) - L
            row.append(float(diff))
            if worst is None or abs(diff) < abs(worst[0]):
                worst = (diff, c, r, t, k)
        print(f"  c={float(c):.4f} r={float(r):.4f} t={float(t):.3f}: "
              f"L={float(L):.8f}  diffs eps=1e-2..1e-7: "
              + " ".join(f"{d:.2e}" for d in row))
        # monotone shrink toward 0
        assert all(abs(row[i + 1]) < abs(row[i]) for i in range(len(row) - 1))
        assert abs(row[-1]) < Q(1, 10 ** 5)
    print("LIMIT PASS: R(c+eps) -> L exactly as eps -> 0")

    # 2) exact grid maxima of L over t for a (c, r) grid
    cs = [Q(1, 1000), Q(1, 100), Q(1, 20), Q(1, 10), Q(3, 20), Q(1, 5),
          Q(1, 4), Q(29, 100), Q(3, 10)]
    rs = [R_LO + Q(1, 10**6), Q(1, 20), Q(1, 10), Q(1, 5), R_HI]
    grid = []
    for c in cs:
        for r in rs:
            best = None
            bt = None
            for k in range(1, 2001):
                t = Q(k, 2000)
                val = L_limit(t, c, r)
                if best is None or val > best:
                    best, bt = val, t
            grid.append({"c": str(c), "r": str(r), "max_L": str(best),
                         "argmax_t": str(bt), "max_L_float": float(best)})
    grid.sort(key=lambda g: -g["max_L_float"])
    print("\nexact grid maxima of L(t;c,r) over t (top 8):")
    for g in grid[:8]:
        print(f"  c={g['c']:>12} r={g['r']:>14}: max_t L = {g['max_L_float']:.6f} "
              f"at t={g['argmax_t']}")

    # 3) fine grid at the D' corner c = 3/10, r = 15/64
    c, r = A_CAP, R_HI
    best = None
    bt = None
    N = 20000
    for k in range(1, N + 1):
        t = Q(k, N)
        val = L_limit(t, c, r)
        if best is None or val > best:
            best, bt = val, t
    # R(1) at the corner for comparison
    A = r + c
    w = c * c
    R1 = r * A * A / ((A - w) * (A - w))
    print(f"\ncorner c=3/10, r=15/64: max over t-grid ({N} pts) of L = "
          f"{float(best):.8f} at t={bt} (= {float(bt):.5f})")
    print(f"  exact value: {best}")
    print(f"  R(1) at corner = {float(R1):.6f}; ratio maxL/R(1) = {float(best / R1):.4f}")
    print(f"  => any constant Lambda valid on all of D' must be >= {float(best):.6f} "
          f"(near-diagonal configs approach this)")

    out = {
        "limit_formula": "L(t;c,r) = r(r+c)^2/(c^2 t) * dDelta(t;c,r) with dDelta "
                         "= [t(r+c^2)-r]/(r+c(1-c)t)^2 + (1-t)[C^2(r+2c)-C^2c^2 t+c^4 t^2]/[(C+ct)^2(C-c^2 t)^2], C=r+c",
        "limit_checks": "R(c+eps,c,r,t) - L(t;c,r) -> 0 exactly for eps=1e-2..1e-7",
        "grid": grid,
        "corner": {
            "c": str(c), "r": str(r), "t_grid": N,
            "max_L": str(best), "max_L_float": float(best),
            "argmax_t": str(bt),
            "R1_at_corner": str(R1), "R1_float": float(R1),
            "ratio": str(best / R1),
        },
    }
    if out_path:
        Path(out_path).write_text(json.dumps(out, indent=1))
        print(f"wrote {out_path}")
    print("DIAGLIMIT PASS", flush=True)

def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "limit"
    out = sys.argv[2] if len(sys.argv) > 2 else "lambda_pair_diaglimit.json"
    assert mode == "limit"
    mode_limit(out)

if __name__ == "__main__":
    main()
