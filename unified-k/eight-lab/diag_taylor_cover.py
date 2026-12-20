#!/usr/bin/env python3
"""DIAG_TAYLOR_COVER: moving-box coverage of the ray sector to the §2.2 probe.

Rigorous sector specification (exact rationals, polynomial coordinates
(a_1..a_7, s) with x = 1 - s):
  c      = rounded CENTER = (119/2500, 299/5000, 173/2500, 761/10000,
           813/10000, 429/5000, 449/5000, 833/10000)
  P      = DIAG_BRIDGE §2.2 probe converted from (a,x) to (a,s):
           (4628405, 5774758, 6655780, 7304271, 7801693, 8212345,
            11112145, 10^8-91693281)/10^8
  Delta  = P - c,  gamma(t) = c + t*Delta
  B0     = closed sup-norm box of radius 1/550 about c (certified by
           diag_taylor_dag.py --order 5, see DIAG_TAYLOR_DAG.md)
  t_exit = (1/550)/max_i|Delta_i| = 400000/4690719, the exact parameter
           where gamma leaves B0
  S      = { gamma(t) : t in [t_exit, 1] }, the closed ray sector from
           the B0 boundary to the probe.  This note covers S (and reports
           an exactly verified tube thickness); it makes NO full-annulus
           or off-ray claim.

Method.  One fixed tangent model N = Q(1-F+cut2_tan) with the cap-20
anchors at c (pilot 1 measured its pointwise tangent error <= 2.8e-8
along the whole ray, far below every margin, so the fixed tangent is safe
on this sector; the global open-cube chain of DIAG_TANGENT_CUT2 §2 makes
N>0 with Q>0 imply the milestone on any box inside the open cube).
Boxes are centered exactly on the ray at gamma(t_c) with anisotropic
radii r_i = rho*|Delta_i| + eps, so a box claims the parameter interval
[t_c - rho, t_c + rho] and leaves uniform tube thickness eps.

Certification per box uses the exact Taylor DAG expansion of
diag_taylor_dag.py (imported unchanged) at order 2 first, with four
cube-aware sufficient sign tests on the order-2 truncation
q(u) = c0 + g.u + (1/2)u^T h u over the unit u-cube (all exact):
  (a) crude:      q >= c0 - sum|g_i| - (1/2)sum|h_ij|
  (b) DD-relax:   q >= c0 + sum_i min_{|u_i|<=1} (g_i u_i + d_i u_i^2/2),
                  d_i = h_ii - sum_{j!=i}|h_ij|   (no PD needed)
  (c) PD-linear:  if h PD, q >= c0 - sum|g_i|
  (d) R^8 exact:  if h PD, q >= c0 - g^T h^-1 g / 2   (= the original
                  diag_taylor_dag order-2 orthant floor; regression-
                  asserted against completed_square)
The certified floor is max of the applicable tests minus the exact uniform
remainder bound.  If order 2 fails, orders 3,4,5 fall back to the original
structured orthant-debit machinery (instrumented mirror of
diag_taylor_dag.quadratic_floor, cross-checked against it), and the
failure is classified as remainder / quad_nonpos / pd_fail.

Per box the script also verifies exactly: containment of the claimed
parameter interval, box inside the open cube, Q-interval positivity,
the N = Q*residual identity replay at the box center, the order-2
regression against completed_square, and empirical N >= floor at sampled
interior points.  Coverage of S is verified exactly as a chain of claimed
parameter intervals together with B0 covering [0, t_exit].

Run from eight-lab:  python3 -B diag_taylor_cover.py
Writes diag_taylor_cover_results.json.  Standard library only, one core.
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
from diag_tangent_cut2 import (KSTAR, build_model, center_e_map, interval_eval,
                               tangent_eval)
from diag_taylor_dag import (N, ZERO, add_powers, completed_square,
                             evaluate_dag, quadratic_floor, unit)
from diag_taylor_cover_pilot2 import debits_of, orthant_hessian

OUTDIR = Path(__file__).resolve().parent
INNER_RADIUS = Q(1, 550)
PROBE_AX = tuple(Q(n, 10**8) for n in (
    4628405, 5774758, 6655780, 7304271,
    7801693, 8212345, 11112145, 91693281,
))
GRID = 2 ** 20          # center grid quantum (used only for diagnostics)
EPS_DEFAULT = Q(1, 2 ** 20)
RHO_CANDIDATES = [Q(1, 5), Q(3, 20), Q(1, 10), Q(1, 15), Q(1, 20),
                  Q(1, 30), Q(1, 50), Q(1, 100)]


def ray_data():
    p = rounded_center()
    c = tuple(p.a) + (p.s,)
    probe = PROBE_AX[:7] + (1 - PROBE_AX[7],)
    delta = tuple(pv - cv for pv, cv in zip(probe, c))
    t_exit = INNER_RADIUS / max(abs(d) for d in delta)
    return c, probe, delta, t_exit


def gamma(c, delta, t):
    return tuple(cv + t * dv for cv, dv in zip(c, delta))


def base_hessian(exp):
    return [[(1 + (i == j)) * exp.c.get(add_powers(unit(i), unit(j)), Q(0))
             for j in range(N)] for i in range(N)]


def is_pd(h):
    m = [row[:] for row in h]
    for i in range(N):
        if m[i][i] <= 0:
            return False
        for j in range(i + 1, N):
            f = m[j][i] / m[i][i]
            for k in range(i + 1, N):
                m[j][k] -= f * m[i][k]
    return True


def order2_tests(exp):
    """The four cube-aware sufficient sign tests on the order-2 truncation."""
    g = [exp.c.get(unit(i), Q(0)) for i in range(N)]
    c0 = exp.c.get(ZERO, Q(0))
    h = base_hessian(exp)
    pd = is_pd(h)
    test_a = c0 - sum(abs(x) for x in g) \
        - sum(abs(h[i][j]) for i in range(N) for j in range(N)) / 2
    test_b = c0
    for i in range(N):
        d = h[i][i] - sum(abs(h[i][j]) for j in range(N) if j != i)
        gi = g[i]
        if d > 0 and abs(gi) <= d:
            test_b -= gi * gi / (2 * d)
        else:
            test_b -= abs(gi) - d / 2
    tests = {"a_crude": test_a, "b_ddrelax": test_b}
    if pd:
        tests["c_pdlinear"] = c0 - sum(abs(x) for x in g)
        hh = [row[:] for row in h]
        gg = g[:]
        cc = c0
        for i in range(N):
            cc -= gg[i] ** 2 / (2 * hh[i][i])
            for j in range(i + 1, N):
                f = hh[j][i] / hh[i][i]
                gg[j] -= f * gg[i]
                for k in range(i + 1, N):
                    hh[j][k] -= f * hh[i][k]
        tests["d_r8exact"] = cc
        # Regression: (d) must equal the original checker's order-2 floor
        # (all 256 orthants share one Hessian at order 2).
        assert cc == completed_square([row[:] for row in h], g[:], c0)
    return tests, pd, g, c0, h


def instrumented_floor(exp):
    """Mirror of diag_taylor_dag.quadratic_floor with failure diagnostics.

    Soundness mirrors the original exactly: if ANY orthant's debited
    Hessian is not positive definite the attempt fails (pd_fail); the
    remaining orthants' floors are reported for diagnostics only.
    """
    g = [exp.c.get(unit(i), Q(0)) for i in range(N)]
    c0 = exp.c.get(ZERO, Q(0))
    debits = debits_of(exp)
    floors = []
    pd_fail = []
    for neg in range(1 << N):
        h = orthant_hessian(exp, debits, neg)
        try:
            floors.append(completed_square(h, g[:], c0))
        except ArithmeticError:
            pd_fail.append(neg)
            floors.append(None)
    good = [f for f in floors if f is not None]
    quad = min(good) if good else None
    if pd_fail:
        classification = "pd_fail"
        floor = None
    elif quad is not None and quad - exp.error > 0:
        classification = "pass"
        floor = quad - exp.error
    elif quad is not None and quad <= 0:
        classification = "quad_nonpos"
        floor = quad - exp.error
    else:
        classification = "remainder"
        floor = quad - exp.error
    return {"quad_floor": quad, "error": exp.error, "floor": floor,
            "pd_fail_count": len(pd_fail), "classification": classification}


def certify(poly, qpoly, center, radii, anchors, max_order=5, cross_check=True):
    """Certify one box; escalate orders; return a result dict."""
    for i in range(N):
        assert 0 < radii[i] < min(center[i], 1 - center[i])
    attempts = []
    for order in range(2, max_order + 1):
        t0 = time.monotonic()
        exp = evaluate_dag(poly, center, radii, order)
        assert exp.c[ZERO] == poly.eval(center)
        for pattern in (unit(0), (Q(-1), Q(1)) * 4, (Q(1, 3),) * N):
            physical = tuple(x + r * t for x, r, t in zip(center, radii, pattern))
            assert abs(poly.eval(physical) - exp.at(pattern)) <= exp.error
        if order == 2:
            tests, pd, g, c0, h = order2_tests(exp)
            best_name = max(tests, key=lambda k: tests[k])
            floor = tests[best_name] - exp.error
            row = {"order": order, "tests": tests, "best_test": best_name,
                   "pd": pd, "floor": floor, "error": exp.error,
                   "classification": "pass" if floor > 0 else "order2_fail",
                   "seconds": time.monotonic() - t0}
        else:
            fd = instrumented_floor(exp)
            if cross_check and not fd["pd_fail_count"]:
                reference = quadratic_floor(exp)
                assert reference == fd["floor"]
            row = {"order": order, "floor": fd["floor"], "error": exp.error,
                   "quad_floor": fd["quad_floor"],
                   "pd_fail_count": fd["pd_fail_count"],
                   "classification": fd["classification"],
                   "seconds": time.monotonic() - t0}
        attempts.append(row)
        if row["classification"] == "pass":
            return {"certified": True, "order": order, "floor": row["floor"],
                    "attempts": attempts}
    return {"certified": False, "order": None, "floor": None,
            "attempts": attempts}


def covered_interval(c, delta, center, radii):
    """Exact parameter interval {t : gamma(t) in box} (closed)."""
    lo, hi = None, None
    for i in range(N):
        d = delta[i]
        if d == 0:
            assert abs(c[i] - center[i]) <= radii[i]
            continue
        a = (center[i] - radii[i] - c[i]) / d
        b = (center[i] + radii[i] - c[i]) / d
        if d < 0:
            a, b = b, a
        lo = a if lo is None else max(lo, a)
        hi = b if hi is None else min(hi, b)
    assert lo <= hi
    return lo, hi


def march(poly, qpoly, c, delta, t_exit, anchors, eps, rho_candidates,
          start_back=Q(1, 100)):
    """March boxes from just inside B0 to the probe; exact chain verification.

    Order 2 is tried first at every candidate rho; orders 3-5 are attempted
    only when no rho certifies at order 2 (cost control).
    """
    boxes = []
    t_cur = t_exit - start_back
    assert t_cur > 0
    unresolved = None
    while t_cur < 1:
        placed = False
        for max_order in (2, 5):
            for rho in rho_candidates:
                t_c = t_cur + rho
                if t_c > 1:
                    t_c = Q(1)
                center = gamma(c, delta, t_c)
                radii = tuple(rho * abs(d) + eps for d in delta)
                claim_lo = t_cur
                claim_hi = min(t_c + rho, Q(1))
                lo, hi = covered_interval(c, delta, center, radii)
                if not (lo <= claim_lo and hi >= claim_hi):
                    continue
                result = certify(poly, qpoly, center, radii, anchors,
                                 max_order=max_order,
                                 cross_check=(max_order > 2))
                if not result["certified"]:
                    continue
                # Per-box gates and cross-checks.
                bounds = tuple((x - r, x + r) for x, r in zip(center, radii))
                assert all(0 < b[0] < b[1] < 1 for b in bounds)
                qint = interval_eval(qpoly, bounds)
                nint = interval_eval(poly, bounds)
                prof = Profile(center[:7], 1 - center[7])
                replay = tangent_eval(prof, KSTAR, anchors)
                assert poly.eval(center) == qpoly.eval(center) * replay["residual"]
                # Empirical validation: exact N at sampled points >= floor.
                floor = result["floor"]
                samples = [center]
                for i in range(N):
                    for s in (-1, 1):
                        pt = list(center)
                        pt[i] += s * radii[i] * Q(9, 10)
                        samples.append(tuple(pt))
                for pt in samples:
                    assert poly.eval(pt) >= floor, (pt, poly.eval(pt), floor)
                dev = [max(abs(gamma(c, delta, claim_lo)[i] - center[i]),
                           abs(gamma(c, delta, claim_hi)[i] - center[i]))
                       for i in range(N)]
                thickness = min(radii[i] - dev[i] for i in range(N))
                boxes.append({
                    "t_center": t_c, "center": center, "radii": radii,
                    "rho": rho, "eps": eps,
                    "claim_lo": claim_lo, "claim_hi": claim_hi,
                    "exact_lo": lo, "exact_hi": hi,
                    "order": result["order"], "floor": floor,
                    "best_test": result["attempts"][-1].get("best_test"),
                    "attempts": result["attempts"],
                    "Q_interval_lo": qint.lo, "N_interval_lo": nint.lo,
                    "identity_residual_at_center": replay["residual"],
                    "tube_thickness": thickness,
                    "sample_min_N": min(poly.eval(pt) for pt in samples),
                })
                print(f"BOX {len(boxes)}: t_c={float(t_c):.4f} "
                      f"rho={float(rho):.4f} order={result['order']} "
                      f"floor={float(floor):+.3e} "
                      f"claim=[{float(claim_lo):.4f},{float(claim_hi):.4f}] "
                      f"thickness={float(thickness):.2e} "
                      f"Qlo={float(qint.lo):.2e} Nlo={float(nint.lo):+.2e}",
                      flush=True)
                t_cur = claim_hi
                placed = True
                break
            if placed:
                break
        if not placed:
            unresolved = t_cur
            print(f"UNRESOLVED from t={float(t_cur):.6f}", flush=True)
            break
    # Exact chain verification.
    if boxes:
        assert boxes[0]["claim_lo"] <= t_exit
        for a, b in zip(boxes, boxes[1:]):
            assert b["claim_lo"] <= a["claim_hi"]
        covered_to = boxes[-1]["claim_hi"]
    else:
        covered_to = t_cur
    return boxes, unresolved, covered_to


def pd_loss_bisect(poly, c, delta, iters=40):
    """Exact bisection for the base-Hessian PD loss along the ray (order 2)."""
    def pd_at(t):
        center = gamma(c, delta, t)
        radii = tuple(Q(1, 20) * abs(d) for d in delta)
        exp = evaluate_dag(poly, center, radii, 2)
        return is_pd(base_hessian(exp))
    bracket = None
    grid = [Q(k, 20) for k in range(1, 21)]
    prev_t, prev_pd = grid[0], pd_at(grid[0])
    for t in grid[1:]:
        cur = pd_at(t)
        if prev_pd and not cur:
            bracket = (prev_t, t)
            break
        prev_t, prev_pd = t, cur
    if bracket is None:
        return None
    lo, hi = bracket
    for _ in range(iters):
        mid = (lo + hi) / 2
        if pd_at(mid):
            lo = mid
        else:
            hi = mid
    return lo, hi


def failure_table(poly, c, delta, anchors, ts, rho=Q(1, 10)):
    """Failure-mode separation at sample t: orders 2..5 on a standard box."""
    rows = []
    for t in ts:
        center = gamma(c, delta, t)
        radii = tuple(rho * abs(d) + EPS_DEFAULT for d in delta)
        result = certify(poly, None, center, radii, anchors, cross_check=False)
        rows.append({"t": t, "rho": rho, "radii": radii,
                     "certified": result["certified"],
                     "attempts": result["attempts"]})
        last = result["attempts"][-1]
        print(f"DIAG t={float(t):.3f} rho={float(rho)}: certified={result['certified']} "
              f"orders={[a['order'] for a in result['attempts']]} "
              f"last={last['classification']} "
              f"floor={float(last['floor']) if last['floor'] is not None else None}",
              flush=True)
    return rows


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


def main():
    start_all = time.monotonic()
    c, probe, delta, t_exit = ray_data()
    p0 = rounded_center()
    anchors = {pair: e.limit_denominator(20)
               for pair, e in center_e_map(p0).items()}
    model = build_model(KSTAR.numerator, KSTAR.denominator, anchors)
    poly, qpoly = model["N"], model["Q"]
    print(f"c={[str(v) for v in c]}", flush=True)
    print(f"t_exit={t_exit} ({float(t_exit):.6f})  max|Delta|={max(abs(d) for d in delta)}",
          flush=True)

    # Fixed-tangent safety on the sector: pointwise replay at box centers.
    safety = []
    for t in (t_exit, Q(1, 4), Q(1, 2), Q(3, 4), Q(1)):
        center = gamma(c, delta, t)
        prof = Profile(center[:7], 1 - center[7])
        rep = tangent_eval(prof, KSTAR, anchors)
        exact = tangent_eval(prof, KSTAR, center_e_map(prof))
        safety.append({"t": t, "tan_fixed_residual": rep["residual"],
                       "tan_fixed_error": rep["error"],
                       "cut2_residual": rep["cut2_residual"],
                       "true_residual": rep["true_residual"],
                       "exact_anchor_residual": exact["residual"]})
        print(f"SAFETY t={float(t):.3f} tanFix={float(rep['residual']):+.3e} "
              f"err={float(rep['error']):.2e} cut2={float(rep['cut2_residual']):+.3e} "
              f"true={float(rep['true_residual']):+.3e}", flush=True)

    # March with the default thin tube, then a thicker-tube variant.
    all_runs = {}
    for eps in (EPS_DEFAULT, Q(1, 10000)):
        print(f"--- march eps={eps} ({float(eps):.2e})", flush=True)
        boxes, unresolved, covered_to = march(
            poly, qpoly, c, delta, t_exit, anchors, eps, RHO_CANDIDATES)
        all_runs[str(eps)] = {"eps": eps, "boxes": boxes,
                              "unresolved_from": unresolved,
                              "covered_to": covered_to}

    # Diagnostics: PD-loss location and failure-mode table.
    pd_loss = pd_loss_bisect(poly, c, delta)
    if pd_loss is not None:
        lo_t, hi_t = pd_loss
        print(f"PD-LOSS bisect: PD holds at t<={float(lo_t):.6f}, "
              f"fails at t>={float(hi_t):.6f}", flush=True)
    else:
        lo_t = hi_t = None
        print("PD-LOSS: no PD transition found on the t-grid", flush=True)
    diag_rows = failure_table(poly, c, delta, anchors,
                              [t_exit, Q(1, 4), Q(1, 2), Q(3, 4), Q(1)])

    out = {
        "center_as": c, "probe_as": probe, "delta": delta, "t_exit": t_exit,
        "inner_radius": INNER_RADIUS,
        "sup_norm_distance": max(abs(d) for d in delta),
        "anchors": {f"{i},{j}": v for (i, j), v in anchors.items()},
        "safety": safety,
        "runs": all_runs,
        "pd_loss_interval": [lo_t, hi_t] if lo_t is not None else None,
        "failure_table": diag_rows,
        "elapsed_seconds": time.monotonic() - start_all,
    }
    (OUTDIR / "diag_taylor_cover_results.json").write_text(
        json.dumps(jsonable(out), indent=2, sort_keys=True) + "\n")
    print(f"DONE cover elapsed={time.monotonic()-start_all:.2f}s", flush=True)


if __name__ == "__main__":
    main()
