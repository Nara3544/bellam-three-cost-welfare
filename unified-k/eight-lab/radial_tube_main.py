#!/usr/bin/env python3
"""Certify an all-scale seven-hazard tube on the CENTER--mixed segment.

The ten closed t-intervals are [k/10,(k+1)/10].  On interval k, the
seven-hazard box contains every point within ETA of the ray, and the scale
interval is [x_mid-XI,x_mid+XI].  Uniform X signs at those two scale
endpoints put the unique fixed-hazard radial minimizer inside the same
Taylor-certified box.  Thus N>0 at that minimizer proves the milestone at
every scale, not merely at the ray scale.

All proof paths use exact Fraction arithmetic and assertions.  The affine
x_mid rule is only a deterministic search choice; no root location is
assumed.  Run from eight-lab with assertions enabled:

    python3 -B radial_tube_main.py

The only file written by this program is radial_tube_results.json.
"""
import sys
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions; never run this checker with -O")

import json
import time
from fractions import Fraction as Q
from pathlib import Path

from slack_check import Profile, rounded_center
from diag_tangent_cut2 import (KSTAR, build_model, center_e_map, interval_eval,
                               tangent_eval)
from diag_taylor_dag import N, ZERO, evaluate_dag, quadratic_floor, unit
from diag_taylor_cover import gamma, order2_tests, ray_data
from diag_radial_bracket import (box_flow_mean, interval_sign, point_flow)

OUTDIR = Path(__file__).resolve().parent
RESULT = OUTDIR / "radial_tube_results.json"
ETA = Q(1, 100000)                 # requested seven-hazard tube radius
HALF = Q(1, 20)                   # half-length of each t interval
XI = Q(1, 1000)                   # scale halfwidth in x (and in s)
X_GUESS_0 = Q(916688931, 10**9)   # search center only, not a root certificate
X_GUESS_1 = Q(915895544, 10**9)   # search center only, not a root certificate
TARGET_WELFARE = Q(819612, 1000000)


def qs(value):
    """Exact JSON representation of a rational."""
    return str(Q(value))


def interval_data(value):
    """Keep exact endpoints; floats are explicitly diagnostic."""
    return {
        "lo": qs(value.lo), "hi": qs(value.hi),
        "width": qs(value.hi - value.lo),
        "diagnostic_float_lo": float(value.lo),
        "diagnostic_float_hi": float(value.hi),
    }


def anchors_data(anchors):
    return {f"{i},{j}": qs(value) for (i, j), value in sorted(anchors.items())}


def load_anchors(data):
    return {tuple(map(int, key.split(","))): Q(value)
            for key, value in data.items()}


def taylor_attempts(poly, center, radii):
    """Try cube-aware order 2, then the original orthant checker.

    Every returned floor is a lower bound for N on the whole closed box.
    In particular, a failed order-2 attempt is retained in the record and
    is never silently treated as a pass.
    """
    attempts = []
    for order in (2, 3, 4, 5):
        started = time.monotonic()
        expansion = evaluate_dag(poly, center, radii, order)
        assert expansion.c[ZERO] == poly.eval(center)
        row = {"order": order, "remainder": qs(expansion.error),
               "diagnostic_float_remainder": float(expansion.error)}
        try:
            if order == 2:
                tests, pd, _g, _c0, _h = order2_tests(expansion)
                best_name = max(tests, key=tests.get)
                floor = tests[best_name] - expansion.error
                row.update({
                    "kind": "cube_aware_quadratic",
                    "best_test": best_name,
                    "pd": pd,
                    "tests": {name: qs(value) for name, value in tests.items()},
                    "floor": qs(floor),
                    "diagnostic_float_floor": float(floor),
                })
            else:
                floor = quadratic_floor(expansion)
                row.update({
                    "kind": "original_orthant_quadratic_floor",
                    "best_test": "original_quadratic_floor",
                    "floor": qs(floor),
                    "diagnostic_float_floor": float(floor),
                })
        except ArithmeticError as error:
            row.update({"kind": "unresolved", "error": str(error),
                        "floor": None})
            attempts.append(row)
            continue
        row["seconds"] = time.monotonic() - started
        attempts.append(row)
        if floor > 0:
            # These are validation samples, not the proof of the remainder.
            for pattern in (unit(0), (Q(-1), Q(1)) * 4, (Q(1, 3),) * N):
                physical = tuple(x + r * u for x, r, u in zip(center, radii, pattern))
                assert abs(poly.eval(physical) - expansion.at(pattern)) <= expansion.error
            return order, floor, expansion, attempts
    raise RuntimeError("no positive Taylor certificate for box")


def make_box(k, c, delta, poly, qpoly, anchors):
    """Build and fully check one of the ten closed t-subinterval boxes."""
    assert 0 <= k < 10
    claim_lo, claim_hi = Q(k, 10), Q(k + 1, 10)
    t = (claim_lo + claim_hi) / 2
    ray = gamma(c, delta, t)
    x_mid = (1 - t) * X_GUESS_0 + t * X_GUESS_1
    # Polynomial coordinates are (a_1,...,a_7,s), s=1-x.
    center = ray[:7] + (1 - x_mid,)
    radii = tuple(ETA + abs(delta[i]) * HALF for i in range(7)) + (XI,)
    lower = tuple(center[i] - radii[i] for i in range(N))
    upper = tuple(center[i] + radii[i] for i in range(N))
    bounds = tuple(zip(lower, upper))
    assert all(0 < lo < hi < 1 for lo, hi in bounds)

    x_low, x_high = x_mid - XI, x_mid + XI
    assert 0 < x_low < x_high < 1
    assert center[7] - radii[7] == 1 - x_high
    assert center[7] + radii[7] == 1 - x_low
    r_at_x_high = (1 - x_high) / x_high
    r_at_x_low = (1 - x_low) / x_low
    assert 0 < r_at_x_high < r_at_x_low

    # For an affine ray, the largest deviation on a closed interval occurs
    # at an endpoint.  These exact checks therefore cover every t in the
    # interval, not just the two displayed endpoints.
    containment_slack = []
    for i in range(7):
        deviation = max(abs(gamma(c, delta, claim_lo)[i] - center[i]),
                        abs(gamma(c, delta, claim_hi)[i] - center[i]))
        assert deviation == abs(delta[i]) * HALF
        slack = radii[i] - deviation - ETA
        assert slack >= 0
        containment_slack.append(slack)

    started = time.monotonic()
    order, floor, expansion, attempts = taylor_attempts(poly, center, radii)
    qint = interval_eval(qpoly, bounds)
    assert qint.lo > 0

    # The profile identity links the cleared polynomial to the tangent
    # residual at the box center; the global inequality chain is cited in
    # RADIAL_TUBE.md and is not inferred from this pointwise identity.
    profile = Profile(center[:7], 1 - center[7])
    replay = tangent_eval(profile, KSTAR, anchors)
    n_center = poly.eval(center)
    assert n_center == qpoly.eval(center) * replay["residual"]

    hazard_lower, hazard_upper = lower[:7], upper[:7]
    high_x_flow = box_flow_mean(hazard_lower, hazard_upper, r_at_x_high)
    low_x_flow = box_flow_mean(hazard_lower, hazard_upper, r_at_x_low)
    high_x_sign = interval_sign(high_x_flow["X"])
    low_x_sign = interval_sign(low_x_flow["X"])
    assert high_x_sign == -1
    assert low_x_sign == 1
    # X=G^2 K' at the exact center is an independent point identity check.
    for flow, r in ((high_x_flow, r_at_x_high), (low_x_flow, r_at_x_low)):
        point = point_flow(center[:7], r)
        assert point["X"] == point["G"] ** 2 * point["Kp"]
        assert flow["X"].lo <= point["X"] <= flow["X"].hi

    record = {
        "k": k,
        "claim_lo": qs(claim_lo), "claim_hi": qs(claim_hi),
        "t_center": qs(t),
        "ray_center_as": [qs(v) for v in ray],
        "x_mid_search_only": qs(x_mid),
        "center_as": [qs(v) for v in center],
        "radii": [qs(v) for v in radii],
        "lower_as": [qs(v) for v in lower],
        "upper_as": [qs(v) for v in upper],
        "hazard_lower": [qs(v) for v in hazard_lower],
        "hazard_upper": [qs(v) for v in hazard_upper],
        "x_low": qs(x_low), "x_high": qs(x_high),
        "r_at_x_low": qs(r_at_x_low), "r_at_x_high": qs(r_at_x_high),
        "containment_slack": [qs(v) for v in containment_slack],
        "selected_order": order,
        "floor": qs(floor),
        "diagnostic_float_floor": float(floor),
        "remainder": qs(expansion.error),
        "taylor_attempts": attempts,
        "Q_interval": interval_data(qint),
        "N_at_center": qs(n_center),
        "identity_residual_at_center": qs(replay["residual"]),
        "X_at_x_high": interval_data(high_x_flow["X"]),
        "X_at_x_low": interval_data(low_x_flow["X"]),
        "X_direct_at_x_high": interval_data(high_x_flow["X_direct"]),
        "X_direct_at_x_low": interval_data(low_x_flow["X_direct"]),
        "X_mean_at_x_high": interval_data(high_x_flow["X_mean"]),
        "X_mean_at_x_low": interval_data(low_x_flow["X_mean"]),
        "X_center_at_x_high": interval_data(high_x_flow["X_center"]),
        "X_center_at_x_low": interval_data(low_x_flow["X_center"]),
        "sign_at_x_high": high_x_sign,
        "sign_at_x_low": low_x_sign,
        "seconds": time.monotonic() - started,
    }
    print(
        f"BOX {k}: t={float(t):.3f} order={order} "
        f"floor={float(floor):+.3e} Qlo={float(qint.lo):+.3e} "
        f"X signs={high_x_sign},{low_x_sign} "
        f"margins=({float(-high_x_flow['X'].hi):.3e},"
        f"{float(low_x_flow['X'].lo):.3e}) "
        f"seconds={record['seconds']:.2f}", flush=True)
    return record


def main():
    started = time.monotonic()
    c, probe, delta, t_exit = ray_data()
    p0 = rounded_center()
    assert tuple(p0.a) + (p0.s,) == c
    anchors = {pair: e.limit_denominator(20)
               for pair, e in center_e_map(p0).items()}
    model = build_model(KSTAR.numerator, KSTAR.denominator, anchors)
    poly, qpoly = model["N"], model["Q"]
    boxes = [make_box(k, c, delta, poly, qpoly, anchors) for k in range(10)]
    assert Q(boxes[0]["claim_lo"]) == 0
    assert Q(boxes[-1]["claim_hi"]) == 1
    for left, right in zip(boxes, boxes[1:]):
        assert Q(left["claim_hi"]) == Q(right["claim_lo"])
    result = {
        "format": "radial-tube-exact-v1",
        "target_odds": qs(KSTAR),
        "target_welfare": qs(TARGET_WELFARE),
        "tube_radius": qs(ETA),
        "t_half_length": qs(HALF),
        "scale_halfwidth": qs(XI),
        "x_guess_0_search_only": qs(X_GUESS_0),
        "x_guess_1_search_only": qs(X_GUESS_1),
        "center_as": [qs(v) for v in c],
        "probe_as": [qs(v) for v in probe],
        "delta_as": [qs(v) for v in delta],
        "t_exit_diagnostic": qs(t_exit),
        "anchors": anchors_data(anchors),
        "boxes": boxes,
        "elapsed_seconds": time.monotonic() - started,
    }
    RESULT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(f"PASS all-scale seven-hazard tube radius {ETA} on [0,1]; "
          f"10 boxes; exact results {RESULT}", flush=True)
    print(f"elapsed={time.monotonic() - started:.2f}s", flush=True)


if __name__ == "__main__":
    main()
