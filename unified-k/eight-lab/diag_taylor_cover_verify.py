#!/usr/bin/env python3
"""Independent replay of diag_taylor_cover_results.json.

Reloads the recorded certificate, rebuilds the tangent model from the
recorded anchors, and re-derives every claim from the recorded box
parameters (t_center, rho, eps) rather than trusting the recorded
outputs:
  - recomputes each box center/radii and asserts they match the record;
  - re-runs the order-2 certification and asserts the exact floor matches;
  - re-runs the ORIGINAL diag_taylor_dag.quadratic_floor at order 2 and
    asserts it equals test (d) minus the remainder (regression of the new
    cube-aware tests against the original checker code path);
  - re-verifies exact containment of each claimed parameter interval,
    the chain covering [t_exit, 1], and B0 covering [0, t_exit];
  - re-verifies the tube thickness, Q-interval positivity, the
    N = Q*residual identity replay at each box center, and box-interior
    containment in the open cube;
  - empirically validates N >= floor at 200 deterministic pseudo-random
    exact interior points per box (in addition to the axis samples).
Run from eight-lab:  python3 -B diag_taylor_cover_verify.py
"""
import sys
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions; never run with -O")

import json
import random
import resource
import time
from fractions import Fraction as Q
from pathlib import Path

from slack_check import Profile, rounded_center
from diag_tangent_cut2 import (KSTAR, build_model, center_e_map, interval_eval,
                               tangent_eval)
from diag_taylor_dag import N, ZERO, evaluate_dag, quadratic_floor, unit
from diag_taylor_cover import (EPS_DEFAULT, INNER_RADIUS, PROBE_AX, ray_data,
                               gamma, covered_interval, order2_tests,
                               base_hessian, is_pd)

OUTDIR = Path(__file__).resolve().parent


def main():
    start = time.monotonic()
    data = json.loads((OUTDIR / "diag_taylor_cover_results.json").read_text())
    c, probe, delta, t_exit = ray_data()
    assert tuple(Q(v) for v in data["center_as"]) == c
    assert tuple(Q(v) for v in data["probe_as"]) == probe
    assert Q(data["t_exit"]) == t_exit
    assert Q(data["inner_radius"]) == INNER_RADIUS

    anchors = {tuple(map(int, k.split(","))): Q(v)
               for k, v in data["anchors"].items()}
    p0 = rounded_center()
    assert anchors == {pair: e.limit_denominator(20)
                       for pair, e in center_e_map(p0).items()}
    model = build_model(KSTAR.numerator, KSTAR.denominator, anchors)
    poly, qpoly = model["N"], model["Q"]

    # B0 covers gamma([0, t_exit]) exactly.
    for i in range(N):
        assert t_exit * abs(delta[i]) <= INNER_RADIUS
    print("VERIFY B0 covers gamma([0, t_exit]): PASS", flush=True)

    rng = random.Random(20261219)
    total_boxes = 0
    tube = Q(1, 10000)
    assert set(data["runs"]) == {str(tube), str(Q(1, 2**20))}
    for run_key in sorted(data["runs"], key=lambda k: Q(k)):
        run = data["runs"][run_key]
        eps = Q(run_key)
        boxes = run["boxes"]
        assert run["unresolved_from"] is None
        assert Q(run["covered_to"]) == 1
        # Chain verification from the recorded claims.
        assert Q(boxes[0]["claim_lo"]) == t_exit - Q(1, 100)
        for a, b in zip(boxes, boxes[1:]):
            assert Q(b["claim_lo"]) == Q(a["claim_hi"])
        assert Q(boxes[-1]["claim_hi"]) == 1
        min_thickness = None
        for b in boxes:
            total_boxes += 1
            t_c = Q(b["t_center"])
            rho = Q(b["rho"])
            center = gamma(c, delta, t_c)
            radii = tuple(rho * abs(d) + eps for d in delta)
            assert center == tuple(Q(v) for v in b["center"])
            assert radii == tuple(Q(v) for v in b["radii"])
            claim_lo, claim_hi = Q(b["claim_lo"]), Q(b["claim_hi"])
            # Containment re-derived.
            lo, hi = covered_interval(c, delta, center, radii)
            assert lo == Q(b["exact_lo"]) and hi == Q(b["exact_hi"])
            assert lo <= claim_lo < claim_hi <= hi
            # Box inside the open cube.
            bounds = tuple((x - r, x + r) for x, r in zip(center, radii))
            assert all(0 < bb[0] < bb[1] < 1 for bb in bounds)
            # Re-run certification at the recorded order (all runs used 2).
            assert b["order"] == 2
            exp = evaluate_dag(poly, center, radii, 2)
            assert exp.c[ZERO] == poly.eval(center)
            tests, pd, g, c0, h = order2_tests(exp)
            best = max(tests.values())
            floor = best - exp.error
            assert floor == Q(b["floor"]), (floor, Q(b["floor"]))
            assert floor > 0
            # Regression against the original checker code path.  Where the
            # base Hessian is not PD the original raises ArithmeticError
            # (its UNRESOLVED signal); PD of the order-2 base Hessian is
            # radius-independent, so that failure is not fixable by
            # shrinking the box, while tests (a),(b) need no PD.
            try:
                original = quadratic_floor(exp)
            except ArithmeticError:
                original = None
            if original is None:
                assert not pd
                assert set(tests) == {"a_crude", "b_ddrelax"}
            else:
                assert original == tests["d_r8exact"] - exp.error
                assert floor >= original
            # Q positivity and identity replay.
            qint = interval_eval(qpoly, bounds)
            assert qint.lo == Q(b["Q_interval_lo"]) and qint.lo > 0
            prof = Profile(center[:7], 1 - center[7])
            replay = tangent_eval(prof, KSTAR, anchors)
            assert poly.eval(center) == qpoly.eval(center) * replay["residual"]
            assert replay["residual"] == Q(b["identity_residual_at_center"])
            # Tube thickness re-derived.
            dev = [max(abs(gamma(c, delta, claim_lo)[i] - center[i]),
                       abs(gamma(c, delta, claim_hi)[i] - center[i]))
                   for i in range(N)]
            thickness = min(radii[i] - dev[i] for i in range(N))
            assert thickness == Q(b["tube_thickness"]) and thickness >= eps
            min_thickness = (thickness if min_thickness is None
                             else min(min_thickness, thickness))
            # Empirical validation: 200 pseudo-random exact interior points.
            worst = None
            for _ in range(200):
                pt = tuple(center[i] + radii[i] * Q(rng.randint(-999, 999), 1000)
                           for i in range(N))
                val = poly.eval(pt)
                assert val >= floor, (pt, val, floor)
                worst = val if worst is None else min(worst, val)
            print(f"VERIFY box t_c={float(t_c):.4f} rho={float(rho):.4f} "
                  f"floor={float(floor):+.3e} "
                  f"orig={float(original) if original is not None else 'RAISES'} "
                  f"rand_min_N={float(worst):+.3e} thickness={float(thickness):.2e}",
                  flush=True)
        print(f"VERIFY run eps={run_key}: {len(boxes)} boxes, chain covers "
              f"[{float(Q(boxes[0]['claim_lo'])):.6f}, 1], "
              f"min thickness={float(min_thickness):.3e}", flush=True)
        # Tube claim: union contains the min-thickness tube around the sector.
        assert min_thickness > 0
        if eps == tube:
            join = Q(boxes[0]["claim_lo"])
            assert 0 <= join <= t_exit and min_thickness >= tube
            # Each displacement is affine in t and starts at zero.
            assert join * max(map(abs, delta)) + tube <= INNER_RADIUS
            print("PASS uniform tube", tube, "over [0,1]")
    print(f"VERIFY PASS: {total_boxes} boxes replayed; elapsed="
          f"{time.monotonic()-start:.2f}s "
          f"maxrss={resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}",
          flush=True)


if __name__ == "__main__":
    main()
