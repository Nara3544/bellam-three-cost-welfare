#!/usr/bin/env python3
"""Pilot 2 for DIAG_TAYLOR_COVER: box-certification landscape on the ray.

Uses the exact Taylor DAG checker of diag_taylor_dag.py (imported, not
copied) on moving boxes centered on the segment gamma(t) = c + t*Delta
from rounded CENTER c to the DIAG_BRIDGE section 2.2 probe, in polynomial
coordinates (a_1..a_7, s).  The tangent anchors are the FIXED cap-20 map at
rounded CENTER (pilot 1 measured its pointwise error <= 2.8e-8 along the
whole ray, far below every pointwise margin, so one model serves all boxes).

For each sample t and each candidate radius vector (isotropic, proportional
to |Delta|, proportional plus a uniform floor) this pilot escalates the
Taylor order 2,3,4,5 until the box passes and records, per attempt:
  - expansion seconds and floor seconds,
  - the exact uniform remainder bound (error),
  - the debited-quadratic floor before the remainder (quad_floor),
  - the failure classification:
      pass         final floor > 0
      remainder    quad_floor > 0 but quad_floor - error <= 0
      quad_nonpos  some orthant's debited quadratic minimum <= 0
      pd_fail      some orthant's debited Hessian is not positive definite
  - whether the cheap sufficient sign test (strict diagonal dominance of
    every debited Hessian, giving floor >= constant - sum|gradient|)
    already passes, and on how many of the 256 orthants.
The instrumented floor mirrors diag_taylor_dag.quadratic_floor exactly and
cross-checks against it whenever the original does not raise.

Run from eight-lab:  python3 -B diag_taylor_cover_pilot2.py
Writes diag_taylor_cover_pilot2.json.  Certifies nothing by itself.
"""
import sys
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions; never run with -O")

import json
import time
from fractions import Fraction as Q
from math import comb
from pathlib import Path

from slack_check import Profile, rounded_center
from diag_tangent_cut2 import (KSTAR, build_model, center_e_map, interval_eval,
                               tangent_eval)
from diag_taylor_dag import (N, ZERO, Taylor, add_powers, completed_square,
                             evaluate_dag, quadratic_floor, unit)

OUTDIR = Path(__file__).resolve().parent
INNER_RADIUS = Q(1, 550)
PROBE_AX = tuple(Q(n, 10**8) for n in (
    4628405, 5774758, 6655780, 7304271,
    7801693, 8212345, 11112145, 91693281,
))


def ray_data():
    p = rounded_center()
    c = tuple(p.a) + (p.s,)
    probe = PROBE_AX[:7] + (1 - PROBE_AX[7],)
    delta = tuple(pv - cv for pv, cv in zip(probe, c))
    t_exit = INNER_RADIUS / max(abs(d) for d in delta)
    return c, probe, delta, t_exit


def profile_at(c, delta, t):
    vals = tuple(cv + t * dv for cv, dv in zip(c, delta))
    return Profile(vals[:7], 1 - vals[7]), vals


def debits_of(model):
    """Exact copy of the debit grouping in diag_taylor_dag.quadratic_floor."""
    debits = {}
    for powers, coefficient in model.c.items():
        degree = sum(powers)
        if degree <= 2:
            continue
        odd_powers = sum(1 << i for i, exponent in enumerate(powers)
                         if exponent % 2)
        amounts = debits.setdefault((odd_powers, coefficient < 0), {})
        coefficient_per_pair = abs(coefficient) / comb(degree, 2)
        for i, exponent in enumerate(powers):
            if exponent > 1:
                amounts[i, i] = (amounts.get((i, i), Q(0))
                                 + 2 * comb(exponent, 2) * coefficient_per_pair)
            if exponent:
                for j in range(i + 1, N):
                    if powers[j]:
                        amounts[i, j] = (amounts.get((i, j), Q(0))
                                         + exponent * powers[j] * coefficient_per_pair)
    return debits


def orthant_hessian(model, debits, negative_coordinates):
    hessian = [[(1 + (i == j)) * model.c.get(add_powers(unit(i), unit(j)), Q(0))
                for j in range(N)] for i in range(N)]
    h = [row.copy() for row in hessian]
    signs = [(-1 if (negative_coordinates >> i) & 1 else 1) for i in range(N)]
    for (mask, negative), amounts in debits.items():
        odd = bin(mask & negative_coordinates).count("1") % 2
        if bool(odd) != negative:
            for (i, j), value in amounts.items():
                term = signs[i] * signs[j] * value
                h[i][j] -= term
                if i != j:
                    h[j][i] -= term
    return h


def floor_diag(model, cross_check=True):
    """Instrumented mirror of diag_taylor_dag.quadratic_floor.

    Returns a dict with the exact same final floor when the original does
    not raise, plus per-orthant diagnostics and the cheap pre-filter result.
    """
    gradient = [model.c.get(unit(i), Q(0)) for i in range(N)]
    constant = model.c.get(ZERO, Q(0))
    debits = debits_of(model)
    abs_grad_sum = sum(abs(g) for g in gradient)
    cheap_floor = constant - abs_grad_sum
    floors = []
    pd_fail = []
    cheap_ok = 0
    worst = None
    for negative_coordinates in range(1 << N):
        h = orthant_hessian(model, debits, negative_coordinates)
        dominant = all(h[i][i] > sum(abs(h[i][j]) for j in range(N) if j != i)
                       for i in range(N))
        if dominant:
            cheap_ok += 1
        try:
            value = completed_square(h, gradient.copy(), constant)
        except ArithmeticError:
            pd_fail.append(negative_coordinates)
            floors.append(None)
            continue
        floors.append(value)
        if worst is None or value < floors[worst]:
            worst = negative_coordinates
    good = [f for f in floors if f is not None]
    quad_floor = min(good) if good else None
    result = {
        "quad_floor": quad_floor,
        "error": model.error,
        "floor": (quad_floor - model.error) if quad_floor is not None else None,
        "pd_fail_orthants": pd_fail,
        "worst_orthant": worst,
        "cheap_floor": cheap_floor,
        "cheap_orthants_ok": cheap_ok,
        "cheap_pass": cheap_ok == (1 << N) and cheap_floor - model.error > 0,
    }
    if cross_check and not pd_fail:
        reference = quadratic_floor(model)
        assert reference == result["floor"], (reference, result["floor"])
        result["cross_check"] = "match"
    return result


def classify(fd):
    if fd["floor"] is not None and fd["floor"] > 0:
        return "pass"
    if fd["pd_fail_orthants"]:
        return "pd_fail"
    if fd["quad_floor"] is not None and fd["quad_floor"] <= 0:
        return "quad_nonpos"
    return "remainder"


def try_box(poly, qpoly, center, radii, order, do_identity=False, model=None,
            anchors=None):
    """One exact Taylor DAG attempt on one anisotropic box."""
    for i in range(N):
        assert 0 < radii[i] < min(center[i], 1 - center[i]), (i, radii[i], center[i])
    start = time.monotonic()
    expansion = evaluate_dag(poly, center, radii, order)
    t_expand = time.monotonic() - start
    assert expansion.c[ZERO] == poly.eval(center)
    for pattern in (unit(0), (Q(-1), Q(1)) * 4):
        physical = tuple(x + r * t for x, r, t in zip(center, radii, pattern))
        assert abs(poly.eval(physical) - expansion.at(pattern)) <= expansion.error
    start = time.monotonic()
    fd = floor_diag(expansion, cross_check=False)
    t_floor = time.monotonic() - start
    bounds = tuple((c - r, c + r) for c, r in zip(center, radii))
    qint = interval_eval(qpoly, bounds)
    row = {
        "order": order,
        "radii": radii,
        "error": expansion.error,
        "quad_floor": fd["quad_floor"],
        "floor": fd["floor"],
        "classification": classify(fd),
        "pd_fail_count": len(fd["pd_fail_orthants"]),
        "worst_orthant": fd["worst_orthant"],
        "cheap_pass": fd["cheap_pass"],
        "cheap_orthants_ok": fd["cheap_orthants_ok"],
        "cheap_floor": fd["cheap_floor"],
        "Q_interval_lo": qint.lo,
        "Q_positive_on_box": qint.lo > 0,
        "expand_seconds": t_expand,
        "floor_seconds": t_floor,
        "coefficient_count": len(expansion.c),
    }
    if do_identity:
        p, vals = None, center
        prof = Profile(center[:7], 1 - center[7])
        replay = tangent_eval(prof, KSTAR, anchors)
        nval = poly.eval(center)
        qval = qpoly.eval(center)
        assert nval == qval * replay["residual"]
        row["identity_replay_residual"] = replay["residual"]
        row["identity_replay"] = "pass"
    return row


def main():
    start_all = time.monotonic()
    c, probe, delta, t_exit = ray_data()
    p0 = rounded_center()
    anchors = {pair: e.limit_denominator(20)
               for pair, e in center_e_map(p0).items()}
    t0 = time.monotonic()
    model = build_model(KSTAR.numerator, KSTAR.denominator, anchors)
    build_seconds = time.monotonic() - t0
    poly = model["N"]
    qpoly = model["Q"]
    print(f"model built in {build_seconds:.2f}s", flush=True)

    maxd = max(abs(d) for d in delta)
    # Short scan: three ray points, three radius shapes, orders escalating.
    # The full landscape is superseded by diag_taylor_cover.py's failure
    # table; this pilot only records the instrumented-floor behavior.
    samples = [t_exit, Q(1, 2), Q(1)]
    radius_candidates = [
        ("iso 1/550", (Q(1, 550),) * N),
        ("prop rho=1/10", tuple(Q(1, 10) * abs(d) for d in delta)),
        ("prop rho=1/5", tuple(Q(1, 5) * abs(d) for d in delta)),
    ]

    rows = []
    for t in samples:
        prof, center = profile_at(c, delta, t)
        print(f"--- t={float(t):.4f} center={[float(v) for v in center]}",
              flush=True)
        for label, radii in radius_candidates:
            attempts = []
            for order in (2, 3, 4, 5):
                row = try_box(poly, qpoly, center, radii, order,
                              do_identity=False, anchors=anchors)
                row["radius_label"] = label
                attempts.append(row)
                print(f"  {label:>22} order={order} "
                      f"{row['classification']:<11} "
                      f"floor={float(row['floor']) if row['floor'] is not None else float('nan'):+.3e} "
                      f"quad={float(row['quad_floor']) if row['quad_floor'] is not None else float('nan'):+.3e} "
                      f"err={float(row['error']):.3e} "
                      f"pd_fail={row['pd_fail_count']} "
                      f"cheap={row['cheap_orthants_ok']}/256 "
                      f"Qlo>0={row['Q_positive_on_box']} "
                      f"({row['expand_seconds']:.1f}+{row['floor_seconds']:.1f}s)",
                      flush=True)
                if row["classification"] == "pass":
                    break
            rows.append({"t": t, "center": center, "radius_label": label,
                         "radii": radii, "attempts": attempts})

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
        "center_as": c, "probe_as": probe, "delta": delta, "t_exit": t_exit,
        "max_abs_delta": maxd, "build_seconds": build_seconds,
        "anchors": {f"{i},{j}": v for (i, j), v in anchors.items()},
        "rows": rows,
        "elapsed_seconds": time.monotonic() - start_all,
    }
    (OUTDIR / "diag_taylor_cover_pilot2.json").write_text(
        json.dumps(jsonable(out), indent=2, sort_keys=True) + "\n")
    print(f"DONE pilot2 elapsed={time.monotonic()-start_all:.2f}s", flush=True)


if __name__ == "__main__":
    main()
