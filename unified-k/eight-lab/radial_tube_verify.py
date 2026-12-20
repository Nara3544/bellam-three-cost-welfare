#!/usr/bin/env python3
"""Exact replay of radial_tube_results.json.

Run from eight-lab with assertions enabled:

    python3 -B radial_tube_verify.py

The verifier rebuilds the geometry from the recorded t values and search
constants, recomputes every Taylor attempt and radial enclosure, and checks
the exact recorded rationals.  Corner samples are diagnostics only; the
proof uses the outward interval enclosures and the analytic containment and
unique-radial-minimum arguments documented in RADIAL_TUBE.md.
"""
import sys
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions; never run this checker with -O")

import hashlib
import json
import time
from fractions import Fraction as Q
from pathlib import Path

from slack_check import Profile, rounded_center
from diag_tangent_cut2 import (KSTAR, build_model, center_e_map, interval_eval,
                               tangent_eval)
from diag_taylor_dag import N, ZERO, evaluate_dag, quadratic_floor, unit
from diag_taylor_cover import gamma, order2_tests, ray_data
from diag_radial_bracket import box_flow_mean, interval_sign, point_flow

OUTDIR = Path(__file__).resolve().parent
RESULT = OUTDIR / "radial_tube_results.json"


def q(value):
    return Q(value)


def proof_payload(value):
    """Drop timings and diagnostic floats from the deterministic proof hash."""
    if isinstance(value, dict):
        return {key: proof_payload(item) for key, item in sorted(value.items())
                if key not in ("seconds", "elapsed_seconds")
                and not key.startswith("diagnostic_float_")}
    if isinstance(value, list):
        return [proof_payload(item) for item in value]
    return value


def check_interval(record, value):
    assert q(record["lo"]) == value.lo
    assert q(record["hi"]) == value.hi
    assert q(record["width"]) == value.hi - value.lo


def check_attempt(attempt, expansion):
    """Recompute one recorded Taylor attempt and compare exact fields."""
    order = attempt["order"]
    assert q(attempt["remainder"]) == expansion.error
    try:
        if order == 2:
            tests, pd, _g, _c0, _h = order2_tests(expansion)
            best_name = max(tests, key=tests.get)
            floor = tests[best_name] - expansion.error
            assert attempt["kind"] == "cube_aware_quadratic"
            assert attempt["best_test"] == best_name
            assert attempt["pd"] == pd
            assert {name: q(value) for name, value in attempt["tests"].items()} == tests
        else:
            floor = quadratic_floor(expansion)
            assert attempt["kind"] == "original_orthant_quadratic_floor"
        assert q(attempt["floor"]) == floor
        return floor, None
    except ArithmeticError as error:
        assert attempt["kind"] == "unresolved"
        assert attempt["floor"] is None
        assert attempt["error"] == str(error)
        return None, str(error)


def check_certificate(data):
    """Pin the published proof while allowing new timing measurements."""
    assert q(data["tube_radius"]) == Q(1, 100000)
    assert q(data["t_half_length"]) == Q(1, 20)
    assert q(data["scale_halfwidth"]) == Q(1, 1000)
    assert q(data["x_guess_0_search_only"]) == Q(916688931, 10**9)
    assert q(data["x_guess_1_search_only"]) == Q(915895544, 10**9)
    assert len(data["boxes"]) == 10
    for index, box in enumerate(data["boxes"]):
        orders = [attempt["order"] for attempt in box["taylor_attempts"]]
        assert orders == ([2, 3] if index == 0 else [2])
        assert box["selected_order"] == orders[-1]
    canonical = json.dumps(proof_payload(data), sort_keys=True,
                           separators=(",", ":")).encode()
    digest = hashlib.sha256(canonical).hexdigest()
    assert digest == "cca3024ad4e145cc8e59ce77f3ea7e77afc7d512ad7c1ad9775d40c4a0a54155"
    return digest


def main():
    started = time.monotonic()
    raw = RESULT.read_bytes()
    data = json.loads(raw)
    digest = check_certificate(data)
    assert data["format"] == "radial-tube-exact-v1"
    assert q(data["target_odds"]) == KSTAR
    assert q(data["target_welfare"]) == Q(819612, 1000000)
    eta, half, xi = (q(data["tube_radius"]), q(data["t_half_length"]),
                     q(data["scale_halfwidth"]))
    assert eta > 0 and half > 0 and xi > 0
    x_guess_0 = q(data["x_guess_0_search_only"])
    x_guess_1 = q(data["x_guess_1_search_only"])

    c = tuple(q(v) for v in data["center_as"])
    probe = tuple(q(v) for v in data["probe_as"])
    delta = tuple(q(v) for v in data["delta_as"])
    c2, probe2, delta2, t_exit = ray_data()
    assert (c, probe, delta) == (c2, probe2, delta2)
    assert q(data["t_exit_diagnostic"]) == t_exit
    p0 = rounded_center()
    anchors = {tuple(map(int, key.split(","))): q(value)
               for key, value in data["anchors"].items()}
    assert anchors == {pair: e.limit_denominator(20)
                       for pair, e in center_e_map(p0).items()}
    model = build_model(KSTAR.numerator, KSTAR.denominator, anchors)
    poly, qpoly = model["N"], model["Q"]

    boxes = data["boxes"]
    assert len(boxes) == 10
    assert q(boxes[0]["claim_lo"]) == 0
    assert q(boxes[-1]["claim_hi"]) == 1
    for left, right in zip(boxes, boxes[1:]):
        assert q(left["claim_hi"]) == q(right["claim_lo"])

    for expected_k, record in enumerate(boxes):
        box_started = time.monotonic()
        assert record["k"] == expected_k
        claim_lo, claim_hi = q(record["claim_lo"]), q(record["claim_hi"])
        assert (claim_lo, claim_hi) == (Q(expected_k, 10), Q(expected_k + 1, 10))
        t = q(record["t_center"])
        assert t == (claim_lo + claim_hi) / 2
        ray = gamma(c, delta, t)
        assert [q(v) for v in record["ray_center_as"]] == list(ray)
        x_mid = (1 - t) * x_guess_0 + t * x_guess_1
        assert q(record["x_mid_search_only"]) == x_mid
        center = ray[:7] + (1 - x_mid,)
        radii = tuple(eta + abs(delta[i]) * half for i in range(7)) + (xi,)
        lower = tuple(center[i] - radii[i] for i in range(N))
        upper = tuple(center[i] + radii[i] for i in range(N))
        bounds = tuple(zip(lower, upper))
        assert [q(v) for v in record["center_as"]] == list(center)
        assert [q(v) for v in record["radii"]] == list(radii)
        assert [q(v) for v in record["lower_as"]] == list(lower)
        assert [q(v) for v in record["upper_as"]] == list(upper)
        assert all(0 < lo < hi < 1 for lo, hi in bounds)

        x_low, x_high = x_mid - xi, x_mid + xi
        r_at_x_high = (1 - x_high) / x_high
        r_at_x_low = (1 - x_low) / x_low
        assert q(record["x_low"]) == x_low
        assert q(record["x_high"]) == x_high
        assert q(record["r_at_x_low"]) == r_at_x_low
        assert q(record["r_at_x_high"]) == r_at_x_high
        assert 0 < x_low < x_high < 1
        assert 0 < r_at_x_high < r_at_x_low
        assert center[7] - radii[7] == 1 - x_high
        assert center[7] + radii[7] == 1 - x_low

        # Exact affine containment over the whole closed t interval.
        for i in range(7):
            deviation = max(abs(gamma(c, delta, claim_lo)[i] - center[i]),
                            abs(gamma(c, delta, claim_hi)[i] - center[i]))
            assert deviation == abs(delta[i]) * half
            slack = radii[i] - deviation - eta
            assert slack >= 0
            assert q(record["containment_slack"][i]) == slack
        assert [q(v) for v in record["hazard_lower"]] == list(lower[:7])
        assert [q(v) for v in record["hazard_upper"]] == list(upper[:7])

        # Recompute every recorded Taylor attempt, including failed ones.
        selected_expansion = None
        selected_floor = None
        attempts = record["taylor_attempts"]
        assert attempts
        for attempt in attempts:
            order = attempt["order"]
            expansion = evaluate_dag(poly, center, radii, order)
            assert expansion.c[ZERO] == poly.eval(center)
            floor, _error = check_attempt(attempt, expansion)
            if attempt is not attempts[-1]:
                assert floor is None or floor <= 0
            if order == record["selected_order"]:
                assert attempt is attempts[-1]
                selected_expansion = expansion
                selected_floor = floor
        assert selected_expansion is not None
        assert selected_floor is not None and selected_floor > 0
        assert q(record["floor"]) == selected_floor
        assert q(record["remainder"]) == selected_expansion.error
        # Exact remainder spot checks are validation, not a substitute for
        # the DAG error bound or the quadratic floor.
        for pattern in (unit(0), (Q(-1), Q(1)) * 4, (Q(1, 3),) * N):
            physical = tuple(x + r * u for x, r, u in zip(center, radii, pattern))
            assert abs(poly.eval(physical) - selected_expansion.at(pattern)) <= selected_expansion.error

        qint = interval_eval(qpoly, bounds)
        assert qint.lo > 0
        check_interval(record["Q_interval"], qint)
        profile = Profile(center[:7], 1 - center[7])
        replay = tangent_eval(profile, KSTAR, anchors)
        n_center = poly.eval(center)
        assert n_center == qpoly.eval(center) * replay["residual"]
        assert q(record["N_at_center"]) == n_center
        assert q(record["identity_residual_at_center"]) == replay["residual"]

        # Recompute both radial enclosures and compare all exact endpoints.
        flows = {}
        for label, r, sign in (("high", r_at_x_high, -1),
                               ("low", r_at_x_low, 1)):
            flow = box_flow_mean(lower[:7], upper[:7], r)
            flows[label] = flow
            assert interval_sign(flow["X"]) == sign
            assert record["sign_at_x_" + label] == sign
            check_interval(record["X_at_x_" + label], flow["X"])
            check_interval(record["X_direct_at_x_" + label], flow["X_direct"])
            check_interval(record["X_mean_at_x_" + label], flow["X_mean"])
            check_interval(record["X_center_at_x_" + label], flow["X_center"])
            assert flow["X"].lo == max(flow["X_direct"].lo, flow["X_mean"].lo)
            assert flow["X"].hi == min(flow["X_direct"].hi, flow["X_mean"].hi)

            # Exact point samples check containment; none of these samples
            # is used as a proof.
            points = [center[:7]]
            for mask in (0, 1, 2, 4, 8, 16, 32, 64, 127):
                points.append(tuple(upper[i] if (mask >> i) & 1 else lower[i]
                                    for i in range(7)))
            for point in points:
                value = point_flow(point, r)
                assert value["X"] == value["G"] ** 2 * value["Kp"]
                assert flow["X"].lo <= value["X"] <= flow["X"].hi
            center_value = point_flow(center[:7], r)["X"]
            assert flow["X_center"].lo == flow["X_center"].hi == center_value

        print(f"VERIFY BOX {expected_k}: order={record['selected_order']} "
              f"floor={float(selected_floor):+.3e} "
              f"Qlo={float(qint.lo):+.3e} signs=-1,1 "
              f"seconds={time.monotonic() - box_started:.2f}", flush=True)

    print("VERIFY PASS: exact geometry, containment, Taylor floors, Q>0, "
          "and uniform X signs for all 10 boxes", flush=True)
    print(f"VERIFY PASS: all-scale seven-hazard tube radius {eta} on [0,1]",
          flush=True)
    print(f"RAW_SHA256 {hashlib.sha256(raw).hexdigest()}", flush=True)
    print(f"PROOF_SHA256 {digest}", flush=True)
    print(f"elapsed={time.monotonic() - started:.2f}s", flush=True)


if __name__ == "__main__":
    main()
