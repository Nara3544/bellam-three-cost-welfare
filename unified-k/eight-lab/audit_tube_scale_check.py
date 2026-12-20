#!/usr/bin/env python3
"""Short exact checks for AUDIT_TUBE_SCALE.md; run with python3 -B."""
import os
import sys

for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
              "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_name] = "1"
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions; never run with -O")
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)

import json
import time
from fractions import Fraction as Q
from math import prod
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from slack_check import Profile, rounded_center as profile_center
from diag_tangent_cut2 import KSTAR, build_model, center_e_map, tangent_eval
from diag_taylor_dag import evaluate_dag
from diag_radial_bracket import (box_flow_mean, mixed_probe, point_flow,
                                 rounded_center)
from diag_stationary_pilot import components

N = 8
ZERO = (0,) * N
DATA = json.loads((ROOT / "diag_taylor_cover_results.json").read_text())


def unit(i):
    return tuple(int(i == j) for j in range(N))


def add_powers(a, b):
    return tuple(x + y for x, y in zip(a, b))


def determinant(a):
    """Exact determinant by fraction elimination with row pivoting."""
    m = [row[:] for row in a]
    n = len(m)
    answer = Q(1)
    sign = 1
    for col in range(n):
        pivot = next((r for r in range(col, n) if m[r][col]), None)
        if pivot is None:
            return Q(0)
        if pivot != col:
            m[col], m[pivot] = m[pivot], m[col]
            sign = -sign
        value = m[col][col]
        answer *= value
        for r in range(col + 1, n):
            factor = m[r][col] / value
            for k in range(col + 1, n):
                m[r][k] -= factor * m[col][k]
    return sign * answer


def positive_definite(h):
    """Sylvester's criterion, independently of the producer's elimination."""
    return all(determinant([row[:k] for row in h[:k]]) > 0
               for k in range(1, N + 1))


def linear_solve(a, b):
    """Exact full-pivoting solve, used instead of completed_square."""
    m = [list(row) + [b[i]] for i, row in enumerate(a)]
    n = len(m)
    for col in range(n):
        pivot = next((r for r in range(col, n) if m[r][col]), None)
        assert pivot is not None
        m[col], m[pivot] = m[pivot], m[col]
        value = m[col][col]
        for r in range(col + 1, n):
            factor = m[r][col] / value
            for k in range(col, n + 1):
                m[r][k] -= factor * m[col][k]
    answer = [Q(0)] * n
    for i in range(n - 1, -1, -1):
        answer[i] = (m[i][n] - sum(m[i][j] * answer[j]
                                   for j in range(i + 1, n))) / m[i][i]
    return answer


def independent_order2_tests(exp):
    g = [exp.c.get(unit(i), Q(0)) for i in range(N)]
    c0 = exp.c.get(ZERO, Q(0))
    h = [[(1 + (i == j)) * exp.c.get(add_powers(unit(i), unit(j)), Q(0))
          for j in range(N)] for i in range(N)]
    tests = {
        "a_crude": c0 - sum(map(abs, g))
        - sum(abs(h[i][j]) for i in range(N) for j in range(N)) / 2,
    }
    dd = c0
    for i in range(N):
        d = h[i][i] - sum(abs(h[i][j]) for j in range(N) if j != i)
        gi = g[i]
        if d > 0 and abs(gi) <= d:
            dd -= gi * gi / (2 * d)
        else:
            dd -= abs(gi) - d / 2
    tests["b_ddrelax"] = dd
    if positive_definite(h):
        tests["c_pdlinear"] = c0 - sum(map(abs, g))
        z = linear_solve(h, g)
        tests["d_r8exact"] = c0 - sum(g[i] * z[i] for i in range(N)) / 2
    return tests


def ray_constants():
    c = tuple(Q(v) for v in DATA["center_as"])
    probe = tuple(Q(v) for v in DATA["probe_as"])
    p = profile_center()
    mixed = mixed_probe()
    assert c == p.a + (p.s,)
    assert probe == mixed[:7] + (1 - mixed[7],)
    delta = tuple(pv - cv for pv, cv in zip(probe, c))
    radius = Q(DATA["inner_radius"])
    t_exit = radius / max(map(abs, delta))
    assert t_exit == Q(DATA["t_exit"])
    return c, probe, delta, radius, t_exit


def gamma(c, delta, t):
    return tuple(cv + t * dv for cv, dv in zip(c, delta))


def check_taylor():
    c, probe, delta, _, _ = ray_constants()
    p0 = profile_center()
    anchors = {pair: e.limit_denominator(20)
               for pair, e in center_e_map(p0).items()}
    model = build_model(KSTAR.numerator, KSTAR.denominator, anchors)
    poly, qpoly = model["N"], model["Q"]
    count = 0
    for run_key in sorted(DATA["runs"], key=Q):
        eps = Q(run_key)
        floors = []
        for recorded in DATA["runs"][run_key]["boxes"]:
            t_c = Q(recorded["t_center"])
            rho = Q(recorded["rho"])
            center = gamma(c, delta, t_c)
            radii = tuple(rho * abs(d) + eps for d in delta)
            assert center == tuple(Q(v) for v in recorded["center"])
            assert radii == tuple(Q(v) for v in recorded["radii"])
            exp = evaluate_dag(poly, center, radii, 2)
            assert exp.c[ZERO] == poly.eval(center)
            tests = independent_order2_tests(exp)
            floor = max(tests.values()) - exp.error
            assert floor > 0
            assert floor == Q(recorded["floor"])
            recorded_tests = recorded["attempts"][-1]["tests"]
            assert set(tests) == set(recorded_tests)
            for name, value in tests.items():
                assert value == Q(recorded_tests[name]), (run_key, name)
            # These are exact off-center remainder and identity probes, not
            # substitutes for the induction proof of the DAG error bound.
            for j in (1, 2):
                pattern = tuple(Q((-1) ** (i + j), 3) for i in range(N))
                physical = tuple(center[i] + radii[i] * pattern[i]
                                 for i in range(N))
                value = poly.eval(physical)
                assert abs(value - exp.at(pattern)) <= exp.error
                profile = Profile(physical[:7], 1 - physical[7])
                replay = tangent_eval(profile, KSTAR, anchors)
                assert value == qpoly.eval(physical) * replay["residual"]
            floors.append(float(floor))
            count += 1
        print("TAYLOR PASS", run_key, "boxes", len(floors),
              "floors", ["%+.3e" % v for v in floors], flush=True)
    assert count == 9


def covered_interval(c, delta, center, radii):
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


def check_joins():
    c, _, delta, radius, t_exit = ray_constants()
    max_delta = max(map(abs, delta))
    for run_key in sorted(DATA["runs"], key=Q):
        eps = Q(run_key)
        boxes = DATA["runs"][run_key]["boxes"]
        previous = t_exit - Q(1, 100)
        assert Q(boxes[0]["claim_lo"]) == previous
        for recorded in boxes:
            t_c = Q(recorded["t_center"])
            rho = Q(recorded["rho"])
            center = gamma(c, delta, t_c)
            radii = tuple(rho * abs(d) + eps for d in delta)
            claim_lo = Q(recorded["claim_lo"])
            claim_hi = Q(recorded["claim_hi"])
            lo, hi = covered_interval(c, delta, center, radii)
            assert claim_lo == previous and claim_lo < claim_hi
            assert lo <= claim_lo and claim_hi <= hi and claim_hi <= 1
            assert all(0 < center[i] - radii[i]
                       < center[i] + radii[i] < 1 for i in range(N))
            dev = [max(abs(gamma(c, delta, claim_lo)[i] - center[i]),
                       abs(gamma(c, delta, claim_hi)[i] - center[i]))
                   for i in range(N)]
            thickness = min(radii[i] - dev[i] for i in range(N))
            assert thickness == Q(recorded["tube_thickness"])
            assert thickness >= eps
            previous = claim_hi
        assert previous == 1
        print("JOIN PASS", run_key, "boxes", len(boxes),
              "minimum thickness", min(Q(b["tube_thickness"]) for b in boxes),
              flush=True)
    join = Q(DATA["runs"]["1/10000"]["boxes"][0]["claim_lo"])
    slack = radius - join * max_delta
    assert join == Q(35309281, 469071900)
    assert slack == Q(426429, 2000000000)
    assert join * max_delta + Q(1, 10000) <= radius
    print("B0 JOIN PASS join", join, "slack", slack, flush=True)


class Dual:
    """Independent exact forward AD for the older components recursion."""
    def __init__(self, value, derivative=0):
        if isinstance(value, Dual):
            self.v, self.d = value.v, value.d
        else:
            self.v, self.d = Q(value), Q(derivative)

    def __add__(self, other):
        other = Dual(other)
        return Dual(self.v + other.v, self.d + other.d)
    __radd__ = __add__

    def __neg__(self):
        return Dual(-self.v, -self.d)

    def __sub__(self, other):
        return self + -Dual(other)

    def __rsub__(self, other):
        return Dual(other) + -self

    def __mul__(self, other):
        other = Dual(other)
        return Dual(self.v * other.v, self.v * other.d + other.v * self.d)
    __rmul__ = __mul__

    def __truediv__(self, other):
        other = Dual(other)
        return Dual(self.v / other.v,
                    (self.d * other.v - self.v * other.d) / other.v ** 2)

    def __rtruediv__(self, other):
        return Dual(other) / self


def direct_x(a, r):
    ar = [Dual(v) for v in a]
    rr = Dual(r, 1)
    x = Dual(1) / (Dual(1) + rr)
    B, L = components(ar, x)
    K = B / L
    q = prod(Dual(1) - v for v in ar)
    G = (Dual(1) + rr) * L / q
    return G.v * G.v * K.d


def check_radial():
    profile = profile_center()
    assert rounded_center() == profile.a + (profile.x,)
    cut2_probe = tuple(Q(v, 10 ** 8) for v in (
        4628405, 5774758, 6655780, 7304271, 7801693, 8212345,
        11112145, 91693281))
    assert mixed_probe() == cut2_probe
    total = 0
    for label, center, width, hazard_radius in (
            ("rounded", rounded_center(), Q(1, 550), Q(1, 2000)),
            ("mixed", mixed_probe(), Q(1, 750), Q(1, 10000))):
        lo = tuple(v - hazard_radius for v in center[:7])
        hi = tuple(v + hazard_radius for v in center[:7])
        assert all(0 < l <= u < 1 for l, u in zip(lo, hi))
        for sign in (1, -1):
            x = center[7] + sign * width
            r = (1 - x) / x
            assert 0 < x < 1 and r > 0
            bound = box_flow_mean(lo, hi, r)["X"]
            expected = -1 if sign == 1 else 1
            assert (bound.hi < 0) if expected < 0 else (bound.lo > 0)
            points = [tuple((l + u) / 2 for l, u in zip(lo, hi)),
                      tuple(hi[i] if i % 2 else lo[i] for i in range(7))]
            for a in points:
                value = point_flow(a, r)["X"]
                assert value == direct_x(a, r)
                assert bound.lo <= value <= bound.hi
            for mask in range(1 << 7):
                a = tuple(hi[i] if (mask >> i) & 1 else lo[i]
                          for i in range(7))
                value = point_flow(a, r)["X"]
                assert bound.lo <= value <= bound.hi
                assert (value < 0) if expected < 0 else (value > 0)
                q = prod(1 - v for v in a)
                assert 1 / q - 1 - sum(a) > 0  # d0 > 0
                total += 1
            print("RADIAL PASS", label, "sign", sign, "x", x, "r", r,
                  "X interval (diagnostic floats)",
                  (float(bound.lo), float(bound.hi)), flush=True)
    assert total == 512
    print("RADIAL CORNERS PASS", total, flush=True)


def main():
    start = time.monotonic()
    check_taylor()
    check_joins()
    check_radial()
    print("AUDIT_TUBE_SCALE PASS; elapsed seconds",
          round(time.monotonic() - start, 2), flush=True)


if __name__ == "__main__":
    main()
