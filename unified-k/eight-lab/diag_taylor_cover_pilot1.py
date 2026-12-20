#!/usr/bin/env python3
"""Pilot 1 for DIAG_TAYLOR_COVER: pointwise residual landscape on the ray.

Sector under study (rigorous specification, exact rationals throughout):
  c     = rounded CENTER in polynomial coordinates (a_1..a_7, s), s = 1 - x
  P     = the DIAG_BRIDGE section 2.2 mixed-direction probe, converted from
          (a, x) to (a, s) coordinates: P_s = 1 - P_x
  Delta = P - c
  gamma(t) = c + t*Delta, t in [0, 1]
  Inner box B0 = {u : |u_i - c_i| <= 1/550 for all i}  (certified by
          diag_taylor_dag.py at order 5, DIAG_TAYLOR_DAG.md)
  t_exit = the exact parameter where gamma leaves B0:
          t_exit = (1/550) / max_i |Delta_i|
  Sector S = { gamma(t) : t in [t_exit, 1] }  (closed segment from the
          inner-box boundary to the probe)

This pilot only measures POINTWISE exact residuals along gamma; it
certifies nothing.  For each sample t it reports:
  true      = 1 - raw          (the milestone residual B - K* L)
  cut2      = 1 - F + cut2     (two-generation corrected residual)
  tan_fixed = 1 - F + cut2_tan with the FIXED cap-20 anchors at c
  tan_exact = same with per-point EXACT anchors (tangent error zero at t)
  tan_cap20 = same with per-point anchors rounded to denominator <= 20
and the tangent error of the fixed anchors.  Run from eight-lab:

    python3 -B diag_taylor_cover_pilot1.py
"""
import sys
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions; never run with -O")

import json
import time
from fractions import Fraction as Q
from pathlib import Path

from slack_check import Profile, rounded_center
from diag_tangent_cut2 import KSTAR, PAIRS, center_e_map, tangent_eval

OUTDIR = Path(__file__).resolve().parent
INNER_RADIUS = Q(1, 550)
PROBE_AX = tuple(Q(n, 10**8) for n in (
    4628405, 5774758, 6655780, 7304271,
    7801693, 8212345, 11112145, 91693281,
))


def ray_data():
    p = rounded_center()
    c = tuple(p.a) + (p.s,)
    probe = PROBE_AX[:7] + (1 - PROBE_AX[7],)  # (a, s) coordinates
    delta = tuple(pv - cv for pv, cv in zip(probe, c))
    t_exit = INNER_RADIUS / max(abs(d) for d in delta)
    return c, probe, delta, t_exit


def profile_at(c, delta, t):
    vals = tuple(cv + t * dv for cv, dv in zip(c, delta))
    return Profile(vals[:7], 1 - vals[7]), vals


def main():
    start = time.monotonic()
    c, probe, delta, t_exit = ray_data()
    print(f"c (a,s) = {[float(v) for v in c]}", flush=True)
    print(f"P (a,s) = {[float(v) for v in probe]}", flush=True)
    print(f"Delta   = {[float(v) for v in delta]}", flush=True)
    print(f"max|Delta| = {float(max(abs(d) for d in delta)):.12f} "
          f"= {max(abs(d) for d in delta)}", flush=True)
    print(f"t_exit = {float(t_exit):.12f} = {t_exit}", flush=True)
    dist = max(abs(d) for d in delta)
    assert dist > Q(1, 50), "probe must lie outside radius 1/50"
    # The whole ray stays inside the open cube.
    for t in (Q(0), Q(1)):
        _, vals = profile_at(c, delta, t)
        assert all(0 < v < 1 for v in vals)

    fixed_anchors = {pair: e.limit_denominator(20)
                     for pair, e in center_e_map(rounded_center()).items()}

    rows = []
    grid = [Q(i, 20) for i in range(21)] + [t_exit]
    for t in sorted(set(grid)):
        p, vals = profile_at(c, delta, t)
        exact_e = center_e_map(p)
        cap20_e = {pair: e.limit_denominator(20) for pair, e in exact_e.items()}
        r_true = tangent_eval(p, KSTAR, exact_e)
        r_fixed = tangent_eval(p, KSTAR, fixed_anchors)
        r_cap20 = tangent_eval(p, KSTAR, cap20_e)
        row = {
            "t": t,
            "point_as": vals,
            "true_residual": r_true["true_residual"],
            "cut2_residual": r_true["cut2_residual"],
            "forced_residual": r_true["forced_residual"],
            "tan_fixed_residual": r_fixed["residual"],
            "tan_fixed_error": r_fixed["error"],
            "tan_exact_residual": r_true["residual"],
            "tan_cap20_residual": r_cap20["residual"],
            "tan_cap20_error": r_cap20["error"],
            "min_T_fixed": r_fixed["min_T"],
            "negative_T_fixed": len(r_fixed["negative_T"]),
            "max_abs_E_drift": max(abs(exact_e[pair] - fixed_anchors[pair])
                                   for pair in PAIRS),
        }
        # Per-point exact anchors must give zero tangent error at the point.
        assert r_true["error"] == 0
        assert r_true["residual"] == r_true["cut2_residual"]
        rows.append(row)
        print(f"t={float(t):.4f} true={float(row['true_residual']):+.3e} "
              f"cut2={float(row['cut2_residual']):+.3e} "
              f"tanFix={float(row['tan_fixed_residual']):+.3e} "
              f"(err={float(row['tan_fixed_error']):.2e}, "
              f"negT={row['negative_T_fixed']}) "
              f"tanCap20={float(row['tan_cap20_residual']):+.3e} "
              f"Edrift={float(row['max_abs_E_drift']):.2e}", flush=True)

    def jsonable(v):
        if isinstance(v, Q):
            return str(v)
        if isinstance(v, tuple):
            return [jsonable(x) for x in v]
        if isinstance(v, list):
            return [jsonable(x) for x in v]
        if isinstance(v, dict):
            return {str(k): jsonable(x) for k, x in v.items()}
        return v

    out = {
        "center_as": c, "probe_as": probe, "delta": delta,
        "t_exit": t_exit, "inner_radius": INNER_RADIUS,
        "sup_norm_distance": max(abs(d) for d in delta),
        "rows": rows,
        "elapsed_seconds": time.monotonic() - start,
    }
    (OUTDIR / "diag_taylor_cover_pilot1.json").write_text(
        json.dumps(jsonable(out), indent=2, sort_keys=True) + "\n")
    print(f"DONE pilot1 elapsed={time.monotonic()-start:.2f}s", flush=True)


if __name__ == "__main__":
    main()
