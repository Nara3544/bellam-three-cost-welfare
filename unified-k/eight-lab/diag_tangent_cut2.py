#!/usr/bin/env python3
"""Exact tangent-clearing diagnostics for the eight-cost diagonal cut2 bound.

Only standard-library exact arithmetic is used for verdicts.  The rational
path independently checks the actual-cutoff coefficients and the tangent
error; the polynomial path checks the cleared DAG identity.  No whole-cube
claim is made unless a separate certificate explicitly says so.
"""
import os
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
              "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_name] = "1"

import argparse
import json
import random
import resource
import sys
import time
from collections import Counter
from fractions import Fraction as Q
from math import comb, prod
from pathlib import Path

sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions; never run with -O")
sys.setrecursionlimit(20000)

from slack_check import Profile, Evaluation, rounded_center, full_center
from slack_polynomial import Poly, product
from diag_low_degree_pilot1b import (build_quantities_poly, build_Lambda,
                                      build_H_K)

M = 7
KSTAR = Q(204903, 45097)
KHIGH = Q(454361, 100000)
PAIRS = tuple((i, j) for i in range(3, M + 1) for j in range(1, i - 1))
OUTDIR = Path(__file__).resolve().parent


def pairs():
    return PAIRS


def rational_pair(p, i, j):
    """Return B,E,z,H for one-based root edge (i,j)."""
    H = Q(1)
    for ell in range(j, i - 1):
        H *= 1 - p.a[ell]
    z = p.a[j - 1] * (1 - H)
    B = p.x * z
    E = p.Z[j - 1] - B
    return B, E, z, H


def rational_C(p, i, j, l, z):
    """Polynomial form (C), for one-based i,j,l with l<j."""
    R = Q(1)
    for ell in range(l, j - 1):
        R *= 1 - p.a[ell]
    return p.a[l - 1] * p.x * (1 - R * (1 - p.a[j - 1] + z))


def center_e_map(p):
    return {(i, j): rational_pair(p, i, j)[1] for i, j in PAIRS}


def tangent_eval(p, K, e0):
    """Exact rational replay of cut2_tan and all of its inequalities."""
    K = Q(K)
    ev = Evaluation(p, K, max_depth=2, exact_depth=1)
    original = Q(0)
    tangent = Q(0)
    error = Q(0)
    min_T = None
    negative_T = []
    max_term_error = Q(0)
    for i, j in PAIRS:
        B, E, z, _H = rational_pair(p, i, j)
        assert E > 0 and B >= 0
        u = p.cutoff(j, p.U[i - 1])
        bracket = ev.L[j - 1] * B / p.Z[j - 1]
        for l in range(1, j):
            C = rational_C(p, i, j, l, z)
            actual_C = p.f[l] * (u - p.c[l])
            assert C == actual_C, (i, j, l, C, actual_C)
            assert u >= p.c[l]
            bracket += ev.L[l - 1] * C * C / (p.Z[l - 1] ** 2)
        A = (p.q * p.W[i - 1] * B /
             (p.D[i - 1] * p.Z[j - 1]) * bracket)
        old_term = A * p.Z[j - 1] / E
        E0 = Q(e0[(i, j)])
        assert E0 > 0
        T = 1 + B * (2 / E0 - E / (E0 * E0))
        new_term = A * T
        term_error = old_term - new_term
        expected_error = A * B * (E - E0) ** 2 / (E * E0 * E0)
        assert term_error == expected_error
        assert term_error >= 0
        original += old_term
        tangent += new_term
        error += term_error
        max_term_error = max(max_term_error, term_error)
        min_T = T if min_T is None else min(min_T, T)
        if T < 0:
            negative_T.append((i, j, T))
    assert original == ev.slack, (original, ev.slack)
    assert error == original - tangent
    assert tangent <= ev.slack <= ev.actual_slack
    residual = 1 - ev.forced + tangent
    cut2_residual = 1 - ev.forced + ev.slack
    true_residual = 1 - ev.raw
    assert residual <= cut2_residual <= true_residual
    return {
        "residual": residual,
        "forced_residual": 1 - ev.forced,
        "der1_residual": 1 - ev.forced + ev.der1,
        "cut2_residual": cut2_residual,
        "true_residual": true_residual,
        "cut2": ev.slack,
        "cut2_tan": tangent,
        "error": error,
        "max_term_error": max_term_error,
        "min_T": min_T,
        "negative_T": negative_T,
        "Evaluation": ev,
    }


def affine_root_tangent(p, e0):
    """Root of the affine-in-K tangent residual, using exact K=0,8 values."""
    v0 = tangent_eval(p, Q(0), e0)["residual"]
    v8 = tangent_eval(p, Q(8), e0)["residual"]
    assert v0 > 0 > v8, (float(v0), float(v8))
    root = 8 * v0 / (v0 - v8)
    # An independent middle point checks affineness for the selected map.
    v3 = tangent_eval(p, Q(3), e0)["residual"]
    assert v3 == v0 + (v8 - v0) * Q(3, 8)
    return root, v0, v3, v8


def poly_pair(q, i, j):
    """Polynomial B,E,z for one-based (i,j)."""
    one = q["one"]
    H = product(one - q["a"][ell] for ell in range(j, i - 1))
    z = q["a"][j - 1] * (one - H)
    B = q["x"] * z
    E = q["Z"][j - 1] - B
    return B, E, z


def poly_C(q, i, j, l, z):
    one = q["one"]
    R = product(one - q["a"][ell] for ell in range(l, j - 1))
    return q["a"][l - 1] * q["x"] * (one - R * (one - q["a"][j - 1] + z))


def clearing_factor(q, pi_d, G, required):
    """Return Pi_D*G divided by the listed D factors, exactly."""
    counts = Counter(required)
    answer = Poly.const(1)
    for r in range(M):
        available = 1 + (1 if 1 <= r <= 5 else 0)  # Pi_D plus G=D[1:6]
        assert counts[r] <= available, (r, counts[r], available)
        for _ in range(available - counts[r]):
            answer = answer * q["D"][r]
    # Keep the arguments live and make the intended identity explicit.
    assert isinstance(pi_d, Poly) and isinstance(G, Poly)
    return answer


def build_model(k_prime, t, e0):
    """Build N=Q*(1-F+cut2_tan) as a division-free Poly DAG."""
    q = build_quantities_poly(M)
    Lambda = build_Lambda(q, k_prime, t, M)
    H_K = build_H_K(q, k_prime, t, M)
    pi_d = product(q["D"])
    G = product(q["D"][1:6])
    one = q["one"]
    correction = Poly.const(0)
    term_count = 0
    for i, j in PAIRS:
        ii, jj = i - 1, j - 1
        B, E, z = poly_pair(q, i, j)
        E0 = Q(e0[(i, j)])
        T = one + B * (Poly.const(2 / E0) -
                       E * Poly.const(1 / (E0 * E0)))
        outer = q["W"][ii] * B * T
        # First drop: W_i*B*Lambda_{j-1}*B/(D_i*Z_j^2)*T.
        f1 = clearing_factor(q, pi_d, G, (ii, jj + 1, jj + 1))
        correction = correction + outer * Lambda[jj] * B * f1
        term_count += 1
        # Second generation: W_i*B*Lambda_{l-1}*C^2 /
        # (D_i*Z_j*Z_l^2)*T.
        for l in range(1, j):
            ll = l - 1
            C = poly_C(q, i, j, l, z)
            f2 = clearing_factor(q, pi_d, G,
                                 (ii, jj + 1, ll + 1, ll + 1))
            correction = correction + outer * Lambda[ll] * C * C * f2
            term_count += 1
    N = H_K * G + correction
    Qpoly = Poly.const(t) * pi_d * G
    return {"q": q, "Lambda": Lambda, "H_K": H_K, "pi_d": pi_d,
            "G": G, "N": N, "Q": Qpoly, "correction": correction,
            "term_count": term_count, "k_prime": k_prime, "t": t,
            "e0": dict(e0)}


def values_for(p):
    return tuple(p.a) + (p.s,)


def identity_checks(model, points, label=""):
    """Check N=Q*residual and H_K=t*Pi_D*(1-F) at exact points."""
    k_prime, t = model["k_prime"], model["t"]
    K = Q(k_prime, t)
    rows = []
    for name, p in points:
        result = tangent_eval(p, K, model["e0"])
        vals = values_for(p)
        nval = model["N"].eval(vals)
        qval = model["Q"].eval(vals)
        hval = model["H_K"].eval(vals)
        expected_q = t * prod(p.D) * prod(p.D[1:6])
        assert qval == expected_q and qval > 0
        assert hval == t * prod(p.D) * (1 - result["Evaluation"].forced)
        assert nval == qval * result["residual"], name
        assert (nval > 0) == (result["residual"] > 0)
        rows.append({"point": name, "N": nval, "Q": qval,
                     "residual": result["residual"],
                     "error": result["error"],
                     "min_T": result["min_T"]})
        print(f"IDENTITY {label} {name}: PASS; residual={float(result['residual']):+.12e} "
              f"error={float(result['error']):.3e} minT={float(result['min_T']):+.3e}",
              flush=True)
    return rows


def choose_e0():
    """Choose the smallest denominator cap passing both target probes at CENTER."""
    p = rounded_center()
    exact = center_e_map(p)
    candidates = [("exact-center", exact)]
    for cap in (10, 20, 50, 100, 200, 500, 1000, 2000):
        candidates.append((f"cap-{cap}",
                           {key: value.limit_denominator(cap)
                            for key, value in exact.items()}))
    rows = []
    selected = None
    for name, e0 in candidates:
        start = time.monotonic()
        star = tangent_eval(p, KSTAR, e0)
        high = tangent_eval(p, KHIGH, e0)
        root, v0, v3, v8 = affine_root_tangent(p, e0)
        row = {
            "name": name, "e0": {f"{i},{j}": str(v) for (i, j), v in e0.items()},
            "max_denominator": max(v.denominator for v in e0.values()),
            "sum_denominators": sum(v.denominator for v in e0.values()),
            "root": root, "star": star, "high": high,
            "seconds": time.monotonic() - start,
        }
        row["passes_star"] = root > KSTAR and star["residual"] > 0
        row["passes_high"] = root > KHIGH and high["residual"] > 0
        rows.append(row)
        print(f"E0 {name}: maxden={row['max_denominator']} "
              f"root={float(root):.15f} star={float(star['residual']):+.12e} "
              f"high={float(high['residual']):+.12e} "
              f"pass*= {row['passes_star']} passHigh={row['passes_high']} "
              f"({row['seconds']:.2f}s)", flush=True)
        if selected is None and name != "exact-center" and row["passes_high"]:
            selected = (name, e0)
    if selected is None:
        # Prefer the smallest milestone-only pass if the stronger high probe
        # is unattainable; otherwise retain the best diagnostic and warn.
        eligible = [r for r in rows if r["name"] != "exact-center" and r["passes_star"]]
        if eligible:
            best = min(eligible, key=lambda r: (r["max_denominator"], r["sum_denominators"]))
            warning = "no candidate passes both probes; using smallest milestone-only pass"
        else:
            best = max((r for r in rows if r["name"] != "exact-center"),
                       key=lambda r: r["star"]["residual"])
            warning = "no small-denominator candidate passes K*; using best diagnostic only"
        selected = (best["name"], {tuple(map(int, k.split(","))): Q(v)
                                   for k, v in best["e0"].items()})
        print(f"WARNING: {warning}", flush=True)
    print(f"SELECTED {selected[0]}", flush=True)
    return selected[0], selected[1], rows


def dag_degree(poly, memo=None):
    """Structural per-variable degree upper bound for a Poly DAG."""
    if memo is None:
        memo = {}
    key = id(poly)
    if key in memo:
        return memo[key]
    if poly.op == "const":
        ans = (0,) * (M + 1)
    elif poly.op == "var":
        ans = tuple(1 if i == poly.value else 0 for i in range(M + 1))
    elif poly.op == "neg":
        ans = dag_degree(poly.args[0], memo)
    elif poly.op == "add":
        a = dag_degree(poly.args[0], memo)
        b = dag_degree(poly.args[1], memo)
        ans = tuple(max(x, y) for x, y in zip(a, b))
    elif poly.op == "mul":
        a = dag_degree(poly.args[0], memo)
        b = dag_degree(poly.args[1], memo)
        ans = tuple(x + y for x, y in zip(a, b))
    else:
        raise ValueError(poly.op)
    memo[key] = ans
    return ans


def dag_nodes(poly, seen=None):
    if seen is None:
        seen = set()
    key = id(poly)
    if key in seen:
        return len(seen)
    seen.add(key)
    for arg in poly.args:
        dag_nodes(arg, seen)
    return len(seen)


def finite_degree(poly, var, upper, base):
    """Degree at an exact generic specialization, capped by structural upper."""
    vals = []
    for x in range(upper + 2):
        point = list(base)
        point[var] = Q(x)
        vals.append(poly.eval(tuple(point)))
    diffs = vals
    for d in range(1, upper + 2):
        diffs = [diffs[i + 1] - diffs[i] for i in range(len(diffs) - 1)]
        if all(v == 0 for v in diffs):
            return d - 1
    raise AssertionError("structural degree bound was not an upper bound")


def degree_report(model, finite=False):
    N = model["N"]
    upper = dag_degree(N)
    print(f"DEGREE DAG nodes={dag_nodes(N)} upper={upper}", flush=True)
    measured = None
    if finite:
        base1 = tuple(Q(1, 3 + 2 * i) for i in range(M + 1))
        base2 = tuple(Q(2 + i, 5 + 3 * i) for i in range(M + 1))
        measured = []
        for var in range(M + 1):
            d1 = finite_degree(N, var, upper[var], base1)
            d2 = finite_degree(N, var, upper[var], base2)
            print(f"DEGREE var={var} specializations={d1},{d2} upper={upper[var]}", flush=True)
            measured.append(max(d1, d2))
        measured = tuple(measured)
    def metrics(deg):
        tensor = prod(d + 1 for d in deg)
        guard = prod(max(comb(n, i) for i in range(n + 1)) for n in deg)
        return {"degrees": deg, "tensor_entries": tensor,
                "int64_GiB": tensor * 8 / 1024 ** 3,
                "bernstein_guard": guard,
                "guard_pass": guard < 2 ** 61}
    result = {"upper": metrics(upper), "measured": metrics(measured) if measured else None}
    print(f"DEGREE upper metrics: tensor={result['upper']['tensor_entries']:,} "
          f"int64={result['upper']['int64_GiB']:.3f}GiB "
          f"guard={result['upper']['bernstein_guard']} pass={result['upper']['guard_pass']}", flush=True)
    if measured:
        print(f"DEGREE measured metrics: {result['measured']}", flush=True)
    return result


class Interval:
    """Exact closed rational interval; all operations are outward exact."""
    __slots__ = ("lo", "hi")
    def __init__(self, lo, hi=None):
        self.lo = Q(lo)
        self.hi = Q(lo if hi is None else hi)
        assert self.lo <= self.hi
    def __add__(self, other):
        other = as_interval(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)
    __radd__ = __add__
    def __neg__(self):
        return Interval(-self.hi, -self.lo)
    def __sub__(self, other):
        return self + -as_interval(other)
    def __rsub__(self, other):
        return as_interval(other) + -self
    def __mul__(self, other):
        other = as_interval(other)
        products = (self.lo * other.lo, self.lo * other.hi,
                    self.hi * other.lo, self.hi * other.hi)
        return Interval(min(products), max(products))
    __rmul__ = __mul__


def as_interval(value):
    return value if isinstance(value, Interval) else Interval(value)


def interval_eval(poly, bounds, memo=None):
    if memo is None:
        memo = {}
    key = id(poly)
    if key in memo:
        return memo[key]
    if poly.op == "const":
        ans = Interval(poly.value)
    elif poly.op == "var":
        ans = Interval(*bounds[poly.value])
    elif poly.op == "add":
        ans = (interval_eval(poly.args[0], bounds, memo) +
               interval_eval(poly.args[1], bounds, memo))
    elif poly.op == "neg":
        ans = -interval_eval(poly.args[0], bounds, memo)
    elif poly.op == "mul":
        ans = (interval_eval(poly.args[0], bounds, memo) *
               interval_eval(poly.args[1], bounds, memo))
    else:
        raise ValueError(poly.op)
    memo[key] = ans
    return ans


def tile_attempt(model, radius, max_tiles=64):
    """Adaptive exact DAG interval tiling of one centered closed box."""
    p = rounded_center()
    center = values_for(p)
    r = Q(radius)
    initial = tuple((v - r, v + r) for v in center)
    assert all(0 < lo < hi < 1 for lo, hi in initial)
    stack = [(initial, 0)]
    certified = []
    negative = []
    undecided = []
    visited = 0
    while stack and visited < max_tiles:
        bounds, depth = stack.pop()
        visited += 1
        nint = interval_eval(model["N"], bounds)
        qint = interval_eval(model["Q"], bounds)
        if nint.lo > 0 and qint.lo > 0:
            certified.append((bounds, depth, nint, qint))
        elif nint.hi < 0:
            negative.append((bounds, depth, nint, qint))
        elif depth >= 8:
            undecided.append((bounds, depth, nint, qint))
        else:
            axis = depth % (M + 1)
            lo, hi = bounds[axis]
            mid = (lo + hi) / 2
            left = list(bounds)
            right = list(bounds)
            left[axis] = (lo, mid)
            right[axis] = (mid, hi)
            stack.append((tuple(right), depth + 1))
            stack.append((tuple(left), depth + 1))
    undecided.extend((bounds, depth, None, None) for bounds, depth in stack)
    print(f"TILE r={r} visited={visited} certified={len(certified)} "
          f"negative={len(negative)} undecided={len(undecided)}", flush=True)
    for bounds, depth, nint, qint in certified[:3]:
        residual_lb = nint.lo / qint.hi
        print(f"  CERT depth={depth} N=[{float(nint.lo):+.3e},{float(nint.hi):+.3e}] "
              f"Qlo={float(qint.lo):+.3e} residual_lb={float(residual_lb):+.3e} "
              f"width={float(nint.hi-nint.lo):.3e}", flush=True)
    for bounds, depth, nint, qint in negative[:3]:
        print(f"  NEGATIVE depth={depth} N=[{float(nint.lo):+.3e},{float(nint.hi):+.3e}]", flush=True)
    return {"radius": r, "visited": visited, "certified": certified,
            "negative": negative, "undecided": undecided}


def boundary_checks(model):
    """Exact polynomial signs on representative faces; no rational face claim."""
    base = [Q(v, 20) for v in (1, 2, 3, 4, 5, 6, 7)]
    points = []
    for s in (Q(0), Q(1, 2), Q(1)):
        points.append((f"moderate-s={s}", tuple(base) + (s,)))
    for i in range(M):
        for v in (Q(0), Q(1)):
            a = list(base)
            a[i] = v
            points.append((f"a{i+1}={v},s=1/2", tuple(a) + (Q(1, 2),)))
    for s in (Q(0), Q(1, 2), Q(1)):
        points.append((f"all-a=0,s={s}", (Q(0),) * M + (s,)))
        points.append((f"all-a=1,s={s}", (Q(1),) * M + (s,)))
        points.append((f"alternating,s={s}",
                       tuple(Q(i % 2) for i in range(M)) + (s,)))
    rows = []
    for name, vals in points:
        n = model["N"].eval(vals)
        q = model["Q"].eval(vals)
        if vals[-1] == 0:
            assert q == 0  # D_1=s, hence Q=0 on the whole s=0 face.
        if vals[-1] == 1:
            # x=0 makes every W,B,C vanish and every D,Z equal one.
            assert n == model["t"] and q == model["t"]
        row = {"face": name, "N": n, "Q": q,
               "N_sign": "+" if n > 0 else "-" if n < 0 else "0",
               "Q_sign": "+" if q > 0 else "-" if q < 0 else "0"}
        rows.append(row)
        print(f"FACE {name}: N {row['N_sign']} ({float(n):+.6e}), Q {row['Q_sign']}", flush=True)
    return rows


def guard_probes(e0, count=32):
    """Find exact negative tangents and compare forced/der1 exterior residuals."""
    rng = random.Random(20261219)
    profiles = [
        Profile([Q(999, 1000)] * M, Q(999, 1000)),
        Profile([Q(1, 1000)] + [Q(999, 1000)] * (M - 1), Q(999, 1000)),
        Profile([Q(999, 1000)] * (M - 1) + [Q(1, 1000)], Q(1, 1000)),
        Profile([Q(v, 20) for v in (19, 18, 17, 16, 15, 14, 13)], Q(99, 100)),
    ]
    while len(profiles) < count:
        a = [Q(rng.randint(1, 999), 1000) for _ in range(M)]
        x = Q(rng.randint(1, 999), 1000)
        profiles.append(Profile(a, x))
    rows = []
    negative_found = 0
    center = values_for(rounded_center())
    exterior_radius = Q(1, 100000000)
    for idx, p in enumerate(profiles):
        vals = values_for(p)
        assert max(abs(v - c) for v, c in zip(vals, center)) > exterior_radius
        result = tangent_eval(p, KSTAR, e0)
        assert result["residual"] > 0
        assert result["forced_residual"] > 0
        assert result["der1_residual"] > 0
        assert result["true_residual"] > 0
        row = {"index": idx, "negative_T": result["negative_T"],
               "residual": result["residual"],
               "forced_residual": result["forced_residual"],
               "der1_residual": result["der1_residual"],
               "cut2_residual": result["cut2_residual"],
               "true_residual": result["true_residual"]}
        rows.append(row)
        if result["negative_T"]:
            negative_found += 1
            print(f"GUARD probe={idx} negativeT={len(result['negative_T'])} "
                  f"tan={float(result['residual']):+.3e} "
                  f"forced={float(result['forced_residual']):+.3e} "
                  f"der1={float(result['der1_residual']):+.3e} "
                  f"true={float(result['true_residual']):+.3e}", flush=True)
    print(f"GUARD profiles={len(rows)} with_negative_T={negative_found}", flush=True)
    return rows


def margin_replay(e0):
    """Replay the completed margin search's exact points through tangent cut2."""
    source = OUTDIR / "diag_margin_search_results.json"
    data = json.loads(source.read_text())
    rows = []
    for index, old in enumerate(data["exact_replays"]):
        vals = [Q(v) for v in old["point_exact"]]
        p = Profile(vals[:M], vals[M])
        result = tangent_eval(p, KSTAR, e0)
        rows.append({"index": index, "labels": old["labels"],
                     "point": vals, "residual": result["residual"],
                     "error": result["error"],
                     "cut2_residual": result["cut2_residual"],
                     "true_residual": result["true_residual"],
                     "negative_T": result["negative_T"]})
    negative = [row for row in rows if row["residual"] <= 0]
    best = min(rows, key=lambda row: row["residual"])
    max_error = max(row["error"] for row in rows)
    print(f"MARGIN-REPLAY points={len(rows)} nonpositive={len(negative)} "
          f"min_residual={float(best['residual']):+.12e} "
          f"max_tangent_error={float(max_error):.3e}", flush=True)
    print(f"MARGIN-REPLAY best_index={best['index']} "
          f"cut2_residual={float(best['cut2_residual']):+.12e} "
          f"true_residual={float(best['true_residual']):+.12e}", flush=True)
    assert not negative
    return {"count": len(rows), "nonpositive": len(negative),
            "best": best, "max_error": max_error, "rows": rows}


def verify_tile_file(e0):
    """Reload and independently recompute the saved four-tile certificate."""
    data = json.loads((OUTDIR / "diag_tangent_cut2_tiles.json").read_text())
    assert data["certified_count"] == 4
    assert data["negative_count"] == 0 and data["undecided_count"] == 0
    model = build_model(KSTAR.numerator, KSTAR.denominator, e0)
    center = values_for(rounded_center())
    radius = Q(data["radius"])
    initial = tuple((v - radius, v + radius) for v in center)
    expected = []
    for mask in range(4):
        bounds = list(initial)
        for axis in (0, 1):
            lo, hi = bounds[axis]
            mid = (lo + hi) / 2
            bounds[axis] = (lo, mid) if not (mask & (1 << axis)) else (mid, hi)
        expected.append(tuple(bounds))
    actual = []
    lower_bounds = []
    widths = []
    for row in data["certified"]:
        bounds = tuple(tuple(Q(v) for v in interval) for interval in row["bounds"])
        actual.append(bounds)
        nint = interval_eval(model["N"], bounds)
        qint = interval_eval(model["Q"], bounds)
        assert str(nint.lo) == row["N_lo"] and str(nint.hi) == row["N_hi"]
        assert str(qint.lo) == row["Q_lo"] and str(qint.hi) == row["Q_hi"]
        assert nint.lo > 0 and qint.lo > 0
        lower = nint.lo / qint.hi
        assert str(lower) == row["residual_lower_bound"] and lower > 0
        lower_bounds.append(lower)
        widths.append(nint.hi - nint.lo)
        midpoint = tuple((lo + hi) / 2 for lo, hi in bounds)
        p = Profile(midpoint[:M], 1 - midpoint[M])
        rational = tangent_eval(p, KSTAR, e0)
        assert rational["residual"] > 0
        assert model["N"].eval(midpoint) == model["Q"].eval(midpoint) * rational["residual"]
    assert set(actual) == set(expected) and len(set(actual)) == 4
    best = min(lower_bounds)
    print(f"VERIFY-TILES PASS parent_radius={radius} leaves=4 "
          f"min_residual_lb={float(best):+.12e} max_N_width={float(max(widths)):.3e}",
          flush=True)
    print(f"VERIFY-TILES exact_min_residual_lb={best}", flush=True)
    return {"parent_radius": radius, "leaves": 4,
            "min_residual_lower_bound": best,
            "max_N_interval_width": max(widths),
            "coverage": "four halves in axes a_1 and a_2; all other axes unsplit",
            "rational_center_replays": 4}


def jsonable(value):
    if isinstance(value, Q):
        return str(value)
    if isinstance(value, tuple):
        return [jsonable(v) for v in value]
    if isinstance(value, list):
        return [jsonable(v) for v in value]
    if isinstance(value, dict):
        return {str(k): jsonable(v) for k, v in value.items() if k != "Evaluation"}
    return value


def write_json(name, value):
    path = OUTDIR / name
    assert path.name.startswith("diag_tangent_cut2")
    path.write_text(json.dumps(jsonable(value), indent=2, sort_keys=True) + "\n")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("select", "identity", "degrees", "boundary", "guard", "margin", "tiles", "verify", "all"))
    parser.add_argument("--finite", action="store_true")
    parser.add_argument("--radius", default="1/100000000")
    parser.add_argument("--max-tiles", type=int, default=64)
    args = parser.parse_args()
    start = time.monotonic()
    print(f"RESOURCE thread_env=1 pid={os.getpid()}", flush=True)
    if args.mode in ("select", "all"):
        name, e0, rows = choose_e0()
        write_json("diag_tangent_cut2_selection.json",
                   {"selected": name, "e0": {f"{i},{j}": str(v) for (i, j), v in e0.items()},
                    "rows": [{k: v for k, v in row.items() if k not in ("star", "high")} |
                             {"star_residual": row["star"]["residual"],
                              "high_residual": row["high"]["residual"],
                              "star_error": row["star"]["error"],
                              "high_error": row["high"]["error"]}
                             for row in rows]})
    else:
        selection = json.loads((OUTDIR / "diag_tangent_cut2_selection.json").read_text())
        name = selection["selected"]
        e0 = {tuple(map(int, k.split(","))): Q(v) for k, v in selection["e0"].items()}
    if args.mode in ("identity", "all"):
        model = build_model(KSTAR.numerator, KSTAR.denominator, e0)
        points = [("rounded CENTER", rounded_center()),
                  ("full CENTER", full_center()),
                  ("increasing", Profile([Q(v, 100) for v in (2, 3, 4, 5, 6, 7, 8)], Q(4, 5))),
                  ("decreasing", Profile([Q(v, 100) for v in (8, 7, 6, 5, 4, 3, 2)], Q(9, 10))),
                  ("mixed", Profile([Q(v, 1000) for v in (20, 35, 50, 65, 80, 95, 110)], Q(17, 20)))]
        rows = identity_checks(model, points, name)
        write_json("diag_tangent_cut2_identity.json", rows)
        exact_model = build_model(KSTAR.numerator, KSTAR.denominator, center_e_map(rounded_center()))
        exact_result = tangent_eval(rounded_center(), KSTAR, center_e_map(rounded_center()))
        assert exact_result["error"] == 0
        assert exact_result["cut2_tan"] == exact_result["cut2"]
        exact_n = exact_model["N"].eval(values_for(rounded_center()))
        assert exact_n == exact_model["Q"].eval(values_for(rounded_center())) * exact_result["residual"]
        print("EXACT-E0 center replay: PASS (zero tangent error)", flush=True)
    if args.mode in ("degrees", "all"):
        model = build_model(KSTAR.numerator, KSTAR.denominator, e0)
        report = degree_report(model, finite=args.finite)
        write_json("diag_tangent_cut2_degrees.json", report)
    if args.mode in ("boundary", "all"):
        model = build_model(KSTAR.numerator, KSTAR.denominator, e0)
        rows = boundary_checks(model)
        write_json("diag_tangent_cut2_boundary.json", rows)
    if args.mode in ("guard", "all"):
        rows = guard_probes(e0)
        write_json("diag_tangent_cut2_guard.json", rows)
    if args.mode in ("margin", "all"):
        result = margin_replay(e0)
        write_json("diag_tangent_cut2_margin_replay.json", result)
    if args.mode in ("tiles", "all"):
        model = build_model(KSTAR.numerator, KSTAR.denominator, e0)
        result = tile_attempt(model, Q(args.radius), args.max_tiles)
        def tile_rows(entries):
            rows = []
            for bounds, depth, nint, qint in entries:
                row = {"depth": depth, "bounds": bounds}
                if nint is not None:
                    row.update({"N_lo": nint.lo, "N_hi": nint.hi,
                                "N_width": nint.hi - nint.lo,
                                "Q_lo": qint.lo, "Q_hi": qint.hi})
                    if nint.lo > 0 and qint.lo > 0:
                        row["residual_lower_bound"] = nint.lo / qint.hi
                rows.append(row)
            return rows
        write_json("diag_tangent_cut2_tiles.json",
                   {"radius": result["radius"], "visited": result["visited"],
                    "certified_count": len(result["certified"]),
                    "negative_count": len(result["negative"]),
                    "undecided_count": len(result["undecided"]),
                    "certified": tile_rows(result["certified"]),
                    "negative": tile_rows(result["negative"]),
                    "undecided": tile_rows(result["undecided"])})
    if args.mode in ("verify", "all"):
        result = verify_tile_file(e0)
        write_json("diag_tangent_cut2_tile_verification.json", result)
    usage = resource.getrusage(resource.RUSAGE_SELF)
    rss = (f"{usage.ru_maxrss} bytes" if sys.platform == "darwin"
           else f"{usage.ru_maxrss} KiB")
    print(f"DONE mode={args.mode} elapsed={time.monotonic()-start:.2f}s "
          f"maxrss={rss}", flush=True)


if __name__ == "__main__":
    main()
