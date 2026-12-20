#!/usr/bin/env python3
"""Low-memory exact Bernstein slice and interval pilot for tangent cut2.

The Bernstein path is deliberately independent of outer_poly.exact_tensor:
Poly DAG nodes are compiled to sparse normalized Bernstein coefficient maps.
Addition elevates degrees one axis at a time; multiplication uses the local
Bernstein-product binomial ratio.  No power-coefficient tensor and no global
binomial product are formed.  The interval path uses exact rational endpoint
arithmetic and can drop tangent terms whose factor is nonpositive on an
interior box.  This is a pilot, not a whole-cube certificate.
"""
import os
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
              "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_name] = "1"

import argparse
import gc
import hashlib
import itertools
import json
import math
import random
import resource
import sys
import time
from collections import OrderedDict
from fractions import Fraction as Q
from pathlib import Path

sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions; never run with -O")
sys.setrecursionlimit(20000)

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from slack_check import Profile, rounded_center
from slack_polynomial import Poly, product
from diag_low_degree_pilot1b import (build_quantities_poly, build_Lambda,
                                      build_H_K)
from diag_tangent_cut2 import (M, KSTAR, PAIRS, build_model, poly_pair,
                               poly_C, clearing_factor, tangent_eval,
                               values_for, dag_degree, dag_nodes)

ZERO = Q(0)
ONE = Q(1)
FULL_DEGREES = (14, 14, 13, 11, 9, 7, 3, 15)
FULL_SHAPE = tuple(n + 1 for n in FULL_DEGREES)
FULL_ENTRIES = math.prod(FULL_SHAPE)
CAP20_E0 = {
    (3, 1): Q(1, 8), (4, 1): Q(1, 8), (4, 2): Q(3, 17),
    (5, 1): Q(2, 17), (5, 2): Q(3, 17), (5, 3): Q(4, 17),
    (6, 1): Q(2, 17), (6, 2): Q(1, 6), (6, 3): Q(4, 17),
    (6, 4): Q(4, 13), (7, 1): Q(1, 9), (7, 2): Q(1, 6),
    (7, 3): Q(3, 13), (7, 4): Q(3, 10), (7, 5): Q(5, 13),
}


class ScopeLimit(ArithmeticError):
    """A declared pilot scope cap stopped production before completion."""


class BudgetExceeded(ArithmeticError):
    """The time, operation, or RSS guard stopped production."""


def rss_bytes():
    value = int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    return value if sys.platform == "darwin" else value * 1024


class Guard:
    """Single-process resource and work guards; all verdict arithmetic is exact."""

    def __init__(self, max_rss_mb=1800, max_seconds=120,
                 max_shape_entries=2_000_000, max_pair_products=5_000_000,
                 max_operations=50_000_000):
        self.max_rss = int(max_rss_mb * 1024 * 1024)
        self.deadline = (time.monotonic() + max_seconds
                         if max_seconds and max_seconds > 0 else None)
        self.max_shape_entries = int(max_shape_entries)
        self.max_pair_products = int(max_pair_products)
        self.max_operations = int(max_operations)
        self.operations = 0
        self.max_rss_seen = rss_bytes()
        self.checks = 0

    def check(self, where):
        self.checks += 1
        current = rss_bytes()
        self.max_rss_seen = max(self.max_rss_seen, current)
        if current > self.max_rss:
            raise BudgetExceeded("RSS guard at %s: %d > %d" %
                                 (where, current, self.max_rss))
        if self.deadline is not None and time.monotonic() > self.deadline:
            raise BudgetExceeded("time guard at %s" % where)
        if self.operations > self.max_operations:
            raise BudgetExceeded("operation guard at %s: %d > %d" %
                                 (where, self.operations, self.max_operations))

    def tick(self, where, amount=1):
        old = self.operations
        self.operations += amount
        if old // 4096 != self.operations // 4096:
            self.check(where)
        elif self.operations > self.max_operations:
            self.check(where)

    def shape(self, degrees, where):
        size = math.prod(n + 1 for n in degrees)
        if size > self.max_shape_entries:
            raise ScopeLimit("shape cap at %s: %d > %d; degrees=%s" %
                             (where, size, self.max_shape_entries, degrees))
        return size

    def pairs(self, count, where):
        if count > self.max_pair_products:
            raise ScopeLimit("pair cap at %s: %d > %d" %
                             (where, count, self.max_pair_products))


class Interval:
    """Closed exact rational interval, including sign-indefinite products."""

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
        # Four endpoints are necessary when either factor straddles zero.
        products = (self.lo * other.lo, self.lo * other.hi,
                    self.hi * other.lo, self.hi * other.hi)
        return Interval(min(products), max(products))

    __rmul__ = __mul__


def as_interval(value):
    return value if isinstance(value, Interval) else Interval(value)


def interval_eval(poly, bounds, memo=None):
    """Evaluate a Poly DAG over one fixed box; memo is never shared across boxes."""
    if memo is None:
        memo = {}
    key = id(poly)
    if key in memo:
        return memo[key]
    if poly.op == "const":
        answer = Interval(poly.value)
    elif poly.op == "var":
        answer = Interval(*bounds[poly.value])
    elif poly.op == "add":
        answer = (interval_eval(poly.args[0], bounds, memo) +
                  interval_eval(poly.args[1], bounds, memo))
    elif poly.op == "neg":
        answer = -interval_eval(poly.args[0], bounds, memo)
    elif poly.op == "mul":
        answer = (interval_eval(poly.args[0], bounds, memo) *
                  interval_eval(poly.args[1], bounds, memo))
    else:
        raise ValueError(poly.op)
    memo[key] = answer
    return answer


class BPoly:
    """Sparse normalized Bernstein coefficients on a tensor-product grid.

    If degrees are n_i, coefficient k multiplies prod_i B_{k_i,n_i}(x_i).
    Zero coefficients are implicit.  Instances are treated as immutable.
    """

    __slots__ = ("degrees", "coeffs")

    def __init__(self, degrees, coeffs):
        self.degrees = tuple(int(n) for n in degrees)
        clean = {}
        for index, value in coeffs.items():
            value = Q(value)
            if value:
                clean[tuple(index)] = value
        self.coeffs = clean

    @property
    def shape_size(self):
        return math.prod(n + 1 for n in self.degrees)

    @property
    def nnz(self):
        return len(self.coeffs)

    def is_zero(self):
        return not self.coeffs

    def constant_value(self):
        if any(self.degrees) or len(self.coeffs) > 1:
            return None
        if not self.coeffs:
            return ZERO
        return next(iter(self.coeffs.values()))


def bconst(value, nvars):
    value = Q(value)
    return BPoly((0,) * nvars,
                 {(0,) * nvars: value} if value else {})


def bvariable(axis, nvars, lo=ZERO, hi=ONE):
    lo, hi = Q(lo), Q(hi)
    if lo == hi:
        return bconst(lo, nvars)
    degrees = [0] * nvars
    degrees[axis] = 1
    i0 = [0] * nvars
    i1 = [0] * nvars
    i1[axis] = 1
    return BPoly(degrees, {tuple(i0): lo, tuple(i1): hi})


def accum(out, index, value):
    if not value:
        return
    value = out.get(index, ZERO) + value
    if value:
        out[index] = value
    else:
        out.pop(index, None)


def elevate_one(poly, axis, guard):
    """Elevate one degree using B_{i,n}=((n+1-i)B_{i,n+1}+(i+1)B_{i+1,n+1})/(n+1)."""
    n = poly.degrees[axis]
    degrees = list(poly.degrees)
    degrees[axis] = n + 1
    guard.shape(degrees, "degree-elevation")
    out = {}
    for index, value in poly.coeffs.items():
        i = index[axis]
        same = list(index)
        nxt = list(index)
        nxt[axis] = i + 1
        accum(out, tuple(same), value * Q(n + 1 - i, n + 1))
        accum(out, tuple(nxt), value * Q(i + 1, n + 1))
        guard.tick("degree-elevation", 2)
    return BPoly(degrees, out)


def elevate(poly, target, guard):
    if any(a > b for a, b in zip(poly.degrees, target)):
        raise ValueError("cannot lower Bernstein degree")
    guard.shape(target, "degree-elevation-target")
    answer = poly
    for axis, (old, new) in enumerate(zip(answer.degrees, target)):
        for _ in range(new - old):
            answer = elevate_one(answer, axis, guard)
    return answer


def badd(left, right, guard):
    if left.is_zero():
        return right
    if right.is_zero():
        return left
    target = tuple(max(a, b) for a, b in zip(left.degrees, right.degrees))
    guard.shape(target, "Bernstein-addition")
    left = elevate(left, target, guard)
    right = elevate(right, target, guard)
    out = dict(left.coeffs)
    for index, value in right.coeffs.items():
        accum(out, index, value)
        guard.tick("Bernstein-addition")
    return BPoly(target, out)


def bneg(poly):
    return BPoly(poly.degrees, {index: -value
                                for index, value in poly.coeffs.items()})


def bmul(left, right, guard):
    """Direct product B_i,m B_j,n = C(m,i)C(n,j)/C(m+n,i+j) B_{i+j,m+n}."""
    if left.is_zero() or right.is_zero():
        return bconst(0, len(left.degrees))
    lc = left.constant_value()
    rc = right.constant_value()
    if lc is not None:
        return BPoly(right.degrees, {index: lc * value
                                     for index, value in right.coeffs.items()})
    if rc is not None:
        return BPoly(left.degrees, {index: rc * value
                                    for index, value in left.coeffs.items()})
    degrees = tuple(a + b for a, b in zip(left.degrees, right.degrees))
    guard.shape(degrees, "Bernstein-multiplication")
    pair_count = left.nnz * right.nnz
    guard.pairs(pair_count, "Bernstein-multiplication")
    # Only local per-axis ratios are tabulated; their global product is never
    # formed as a binomial guard or as a dense divisor tensor.
    weights = []
    for axis, (m, n) in enumerate(zip(left.degrees, right.degrees)):
        table = []
        for i in range(m + 1):
            row = []
            for j in range(n + 1):
                row.append(Q(math.comb(m, i) * math.comb(n, j),
                             math.comb(m + n, i + j)))
            table.append(row)
        weights.append(table)
    out = {}
    done = 0
    for li, lv in left.coeffs.items():
        for ri, rv in right.coeffs.items():
            index = tuple(a + b for a, b in zip(li, ri))
            value = lv * rv
            for axis in range(len(degrees)):
                value *= weights[axis][li[axis]][ri[axis]]
            accum(out, index, value)
            done += 1
            guard.tick("Bernstein-multiplication")
    guard.check("Bernstein-multiplication-end")
    return BPoly(degrees, out)


def evaluate_bernstein(poly, point):
    """Exact normalized Bernstein basis evaluation at a rational local point."""
    point = tuple(Q(x) for x in point)
    assert len(point) == len(poly.degrees)
    tables = []
    for x, n in zip(point, poly.degrees):
        tables.append([Q(math.comb(n, k)) * x ** k * (1 - x) ** (n - k)
                       for k in range(n + 1)])
    total = ZERO
    for index, coefficient in poly.coeffs.items():
        term = coefficient
        for axis, k in enumerate(index):
            term *= tables[axis][k]
        total += term
    return total


def coefficient_stream(poly):
    """Yield every coefficient in lexicographic order, including implicit zeros."""
    for index in itertools.product(*(range(n + 1) for n in poly.degrees)):
        yield index, poly.coeffs.get(index, ZERO)


class Specialization:
    """Fix some physical variables and map free local variables affinely."""

    def __init__(self, lower, upper, free):
        self.lower = tuple(Q(x) for x in lower)
        self.upper = tuple(Q(x) for x in upper)
        self.free = tuple(free)
        assert len(self.lower) == len(self.upper) and self.lower
        assert len(set(self.free)) == len(self.free)
        assert all(0 <= variable < len(self.lower) for variable in self.free)
        self.axis = {variable: i for i, variable in enumerate(self.free)}
        for i, (lo, hi) in enumerate(zip(self.lower, self.upper)):
            assert 0 <= lo <= hi <= 1
            if i in self.axis:
                assert lo < hi
            else:
                assert lo == hi

    @property
    def nvars(self):
        return len(self.free)

    def physical_point(self, local):
        assert len(local) == self.nvars
        answer = []
        for variable, (lo, hi) in enumerate(zip(self.lower, self.upper)):
            if variable in self.axis:
                t = Q(local[self.axis[variable]])
                answer.append(lo + (hi - lo) * t)
            else:
                answer.append(lo)
        return tuple(answer)


def slice_specialization(center, free, radius=None):
    free = tuple(free)
    lower, upper = [], []
    for i, value in enumerate(center):
        value = Q(value)
        if i in free:
            if radius is None:
                lo, hi = ZERO, ONE
            else:
                lo, hi = value - Q(radius), value + Q(radius)
        else:
            lo = hi = value
        lower.append(lo)
        upper.append(hi)
    return Specialization(lower, upper, free)


def specialized_degree(poly, spec, memo=None):
    if memo is None:
        memo = {}
    key = id(poly)
    if key in memo:
        return memo[key]
    if poly.op == "const":
        answer = (0,) * spec.nvars
    elif poly.op == "var":
        answer = tuple(1 if i == spec.axis.get(poly.value) else 0
                       for i in range(spec.nvars))
    elif poly.op == "neg":
        answer = specialized_degree(poly.args[0], spec, memo)
    elif poly.op == "add":
        a = specialized_degree(poly.args[0], spec, memo)
        b = specialized_degree(poly.args[1], spec, memo)
        answer = tuple(max(x, y) for x, y in zip(a, b))
    elif poly.op == "mul":
        a = specialized_degree(poly.args[0], spec, memo)
        b = specialized_degree(poly.args[1], spec, memo)
        answer = tuple(x + y for x, y in zip(a, b))
    else:
        raise ValueError(poly.op)
    memo[key] = answer
    return answer


class BernsteinCompiler:
    """Compile a DAG with an LRU coefficient cache and explicit work caps."""

    def __init__(self, spec, guard, max_cache_coefficients=300_000):
        self.spec = spec
        self.guard = guard
        self.max_cache_coefficients = int(max_cache_coefficients)
        self.memo = OrderedDict()
        self.cached_coefficients = 0
        self.max_cached_coefficients = 0
        self.cache_hits = 0
        self.cache_evictions = 0
        self.compiled_nodes = 0
        self.max_node_nnz = 0
        self.max_node_shape = 0
        self.pair_products = 0

    def _get(self, key):
        if key not in self.memo:
            return None
        self.cache_hits += 1
        self.memo.move_to_end(key)
        return self.memo[key]

    def _put(self, key, value):
        self.compiled_nodes += 1
        self.max_node_nnz = max(self.max_node_nnz, value.nnz)
        self.max_node_shape = max(self.max_node_shape, value.shape_size)
        if value.nnz > self.max_cache_coefficients:
            return
        self.memo[key] = value
        self.cached_coefficients += value.nnz
        self.max_cached_coefficients = max(self.max_cached_coefficients,
                                           self.cached_coefficients)
        self.memo.move_to_end(key)
        while self.cached_coefficients > self.max_cache_coefficients:
            _, old = self.memo.popitem(last=False)
            self.cached_coefficients -= old.nnz
            self.cache_evictions += 1

    def compile(self, poly):
        key = id(poly)
        cached = self._get(key)
        if cached is not None:
            return cached
        self.guard.check("DAG-compile")
        if poly.op == "const":
            answer = bconst(poly.value, self.spec.nvars)
        elif poly.op == "var":
            variable = poly.value
            if variable not in self.spec.axis:
                answer = bconst(self.spec.lower[variable], self.spec.nvars)
            else:
                axis = self.spec.axis[variable]
                answer = bvariable(axis, self.spec.nvars,
                                   self.spec.lower[variable],
                                   self.spec.upper[variable])
        elif poly.op == "neg":
            answer = bneg(self.compile(poly.args[0]))
        elif poly.op == "add":
            answer = badd(self.compile(poly.args[0]),
                          self.compile(poly.args[1]), self.guard)
        elif poly.op == "mul":
            left = self.compile(poly.args[0])
            right = self.compile(poly.args[1])
            self.pair_products += left.nnz * right.nnz
            answer = bmul(left, right, self.guard)
        else:
            raise ValueError(poly.op)
        self._put(key, answer)
        return answer


def local_points(nvars):
    if nvars == 0:
        return [tuple()]
    points = [
        tuple(ZERO for _ in range(nvars)),
        tuple(ONE for _ in range(nvars)),
        tuple(Q(1, 2) for _ in range(nvars)),
        tuple(Q(1 + i, 7 + 2 * i) for i in range(nvars)),
        tuple(Q(2 + i, 5 + 3 * i) for i in range(nvars)),
    ]
    rng = random.Random(20261219)
    for _ in range(3):
        points.append(tuple(Q(rng.randint(1, 999), 1000)
                            for _ in range(nvars)))
    return list(dict.fromkeys(points))


def stream_summary(poly, emit_limit=0):
    digest = hashlib.sha256()
    count = 0
    negative = 0
    minimum = None
    maximum = None
    first_negative = []
    emitted = []
    for index, value in coefficient_stream(poly):
        count += 1
        digest.update((",".join(map(str, index)) + ":" + str(value) + ";").encode())
        minimum = value if minimum is None else min(minimum, value)
        maximum = value if maximum is None else max(maximum, value)
        if value < 0:
            negative += 1
            if len(first_negative) < 8:
                first_negative.append((index, value))
        if emit_limit and count <= emit_limit:
            emitted.append({"index": index, "coefficient": value})
    return {
        "degrees": poly.degrees,
        "shape": tuple(n + 1 for n in poly.degrees),
        "entries_streamed": count,
        "nonzero_coefficients": poly.nnz,
        "negative_coefficients": negative,
        "sign_status": ("PASS_NONNEGATIVE_CONTROLS" if negative == 0 else
                        "UNDECIDED_NEGATIVE_CONTROLS"),
        "min_coefficient": minimum,
        "max_coefficient": maximum,
        "first_negative": first_negative,
        "sha256_exact_stream": digest.hexdigest(),
        "emitted_coefficients": emitted,
    }


def check_basis_points(source, compiled, spec, label):
    rows = []
    for local in local_points(spec.nvars):
        physical = spec.physical_point(local)
        expected = source.eval(physical)
        actual = evaluate_bernstein(compiled, local)
        assert actual == expected, (label, local, actual, expected)
        rows.append({"local": local, "physical": physical,
                     "exact_value": expected})
    return rows


def check_basis_grid(source, compiled, spec, label, degrees, max_entries, guard=None):
    """Prove equality on a tensor grid when the grid is within the pilot cap.

    A polynomial with per-variable degree at most n_i that vanishes on n_i+1
    distinct values in every axis is zero, by induction on the axes.  Thus
    exact equality on this grid is an identity check, not a sampling claim.
    """
    entries = math.prod(n + 1 for n in degrees)
    if entries > max_entries:
        return {"status": "SKIPPED_CAP", "grid_entries": entries,
                "max_entries": max_entries}
    axes = [[Q(k, n) for k in range(n + 1)] if n else [ZERO]
            for n in degrees]
    digest = hashlib.sha256()
    count = 0
    for local in itertools.product(*axes):
        physical = spec.physical_point(local)
        expected = source.eval(physical)
        actual = evaluate_bernstein(compiled, local)
        assert actual == expected, (label, "grid", local, actual, expected)
        digest.update((",".join(map(str, local)) + ":" + str(expected) + ";").encode())
        count += 1
        if guard is not None:
            guard.tick("basis-grid")
            if count % 16 == 0:
                guard.check("basis-grid")
    assert count == entries
    return {"status": "PASS_IDENTITY", "grid_degrees": degrees,
            "points_checked": count, "sha256_exact_values": digest.hexdigest()}


def build_term_model(k_prime, t, e0):
    """Rebuild N as base plus separately guardable tangent terms."""
    q = build_quantities_poly(M)
    Lambda = build_Lambda(q, k_prime, t, M)
    H_K = build_H_K(q, k_prime, t, M)
    pi_d = product(q["D"])
    G = product(q["D"][1:6])
    one = q["one"]
    base = H_K * G
    terms = []
    for i, j in PAIRS:
        ii, jj = i - 1, j - 1
        B, E, z = poly_pair(q, i, j)
        E0 = Q(e0[(i, j)])
        T = one + B * (Poly.const(2 / E0) -
                       E * Poly.const(1 / (E0 * E0)))
        outer = q["W"][ii] * B * T
        f1 = clearing_factor(q, pi_d, G, (ii, jj + 1, jj + 1))
        first = outer * Lambda[jj] * B * f1
        terms.append({"pair": (i, j), "generation": 1, "ell": None,
                      "T": T, "poly": first})
        for ell in range(1, j):
            ll = ell - 1
            C = poly_C(q, i, j, ell, z)
            f2 = clearing_factor(q, pi_d, G,
                                 (ii, jj + 1, ll + 1, ll + 1))
            second = outer * Lambda[ll] * C * C * f2
            terms.append({"pair": (i, j), "generation": 2, "ell": ell,
                          "T": T, "poly": second})
    N = base
    for term in terms:
        N = N + term["poly"]
    Qpoly = Poly.const(t) * pi_d * G
    return {"q": q, "Lambda": Lambda, "H_K": H_K, "base": base,
            "terms": terms, "N": N, "Q": Qpoly,
            "k_prime": k_prime, "t": t, "e0": dict(e0)}


def guarded_point(model, values):
    """Drop exactly the terms with T<=0; this is a lower bound on cut2."""
    memo = {}
    total = model["base"].eval(values, memo)
    dropped = []
    kept = []
    for index, term in enumerate(model["terms"]):
        tvalue = term["T"].eval(values, memo)
        if tvalue <= 0:
            dropped.append(index)
        else:
            total += term["poly"].eval(values, memo)
            kept.append(index)
    return total, dropped, kept


def guarded_interval(model, bounds):
    """Interval lower construction; only interior boxes may use the rational chain."""
    assert all(0 < lo < hi < 1 for lo, hi in bounds)
    memo = {}
    total = interval_eval(model["base"], bounds, memo)
    qint = interval_eval(model["Q"], bounds, memo)
    dropped, kept, straddling = [], [], []
    for index, term in enumerate(model["terms"]):
        tint = interval_eval(term["T"], bounds, memo)
        if tint.hi <= 0:
            dropped.append(index)
        else:
            total = total + interval_eval(term["poly"], bounds, memo)
            kept.append(index)
            if tint.lo < 0:
                straddling.append(index)
    return total, qint, dropped, kept, straddling


def jsonable(value):
    if isinstance(value, Q):
        return str(value)
    if isinstance(value, tuple):
        return [jsonable(v) for v in value]
    if isinstance(value, list):
        return [jsonable(v) for v in value]
    if isinstance(value, dict):
        return {str(k): jsonable(v) for k, v in value.items()}
    return value


def write_results(path, results):
    path = Path(path).resolve()
    assert path.parent == HERE and path.name.startswith("tangent_stream")
    path.write_text(json.dumps(jsonable(results), indent=2, sort_keys=True) + "\n")


def load_e0():
    # The checked-in selection is a regression reference; the constants above
    # make the pilot reproducible even if that JSON is absent.
    path = HERE / "diag_tangent_cut2_selection.json"
    if path.exists():
        data = json.loads(path.read_text())
        selected = {tuple(map(int, key.split(","))): Q(value)
                    for key, value in data["e0"].items()}
        assert selected == CAP20_E0
    return dict(CAP20_E0)


def self_test():
    """Tiny exact identities, including negative factors and affine maps."""
    guard = Guard(max_seconds=30)
    # x on [0,1], elevated from degree one to degree three.
    x = bvariable(0, 1)
    x3 = elevate(x, (3,), guard)
    assert [x3.coeffs.get((k,), ZERO) for k in range(4)] == [0, Q(1, 3), Q(2, 3), 1]
    # (x-1/2)(x+1/3) has a sign-indefinite factor and exact direct product.
    p = badd(x, bconst(Q(-1, 2), 1), guard)
    q = badd(x, bconst(Q(1, 3), 1), guard)
    pq = bmul(p, q, guard)
    for point in (Q(0), Q(1, 7), Q(1, 2), Q(1)):
        assert evaluate_bernstein(pq, (point,)) == (point - Q(1, 2)) * (point + Q(1, 3))
    # Multivariate elevation and product agree with ordinary polynomial eval.
    x2 = bvariable(0, 2)
    y = bvariable(1, 2)
    xy = bmul(x2, y, guard)
    elevated = elevate(xy, (3, 2), guard)
    for point in ((Q(1, 3), Q(2, 5)), (Q(1), Q(0)), (Q(0), Q(1))):
        assert evaluate_bernstein(elevated, point) == point[0] * point[1]
    # Four-endpoint interval multiplication handles both negative factors.
    interval = Interval(-1, 2) * Interval(-3, 4)
    assert (interval.lo, interval.hi) == (Q(-6), Q(8))
    # Affine variable x=lo+(hi-lo)t has endpoint Bernstein controls lo,hi.
    spec = Specialization((Q(1, 4), Q(1, 2)), (Q(3, 4), Q(1, 2)), (0,))
    affine = bvariable(0, 1, spec.lower[0], spec.upper[0])
    for t in (Q(0), Q(1, 3), Q(1)):
        assert evaluate_bernstein(affine, (t,)) == spec.physical_point((t,))[0]
    # Recompute a shared DAG under a tiny LRU cap and replay it exactly.
    xpoly = Poly.var(0)
    shared = (xpoly + 1) * (xpoly + 2)
    shared_source = shared * shared + shared * (xpoly + 3) + (xpoly + 1) * (xpoly + 2)
    cache_spec = Specialization((Q(0),), (Q(1),), (0,))
    cache_compiler = BernsteinCompiler(cache_spec, Guard(max_seconds=30), 1)
    cache_compiled = cache_compiler.compile(shared_source)
    assert cache_compiler.cache_evictions > 0
    for point in (Q(0), Q(1, 3), Q(1)):
        assert evaluate_bernstein(cache_compiled, (point,)) == shared_source.eval((point,))
    return {"status": "PASS", "tests": [
        "degree_elevation_exact", "direct_product_negative_factor",
        "multivariate_elevation", "interval_four_endpoints", "affine_map",
        "lru_cache_eviction_replay"]}


def run_slice(source, spec, label, args, emit_limit=0):
    started = time.monotonic()
    guard = Guard(args.max_rss_mb, args.max_seconds,
                  args.max_shape_entries, args.max_pair_products,
                  args.max_operations)
    record = {"label": label, "free_axes": spec.free,
              "lower": spec.lower, "upper": spec.upper,
              "status": "RUNNING"}
    compiler = None
    try:
        upper_degree = specialized_degree(source, spec)
        upper_entries = math.prod(n + 1 for n in upper_degree)
        record.update({"structural_degrees": upper_degree,
                       "structural_entries": upper_entries})
        if upper_entries > args.max_root_entries:
            raise ScopeLimit("root cap: %d > %d" %
                             (upper_entries, args.max_root_entries))
        compiler = BernsteinCompiler(spec, guard, args.max_cache_coefficients)
        compiled = compiler.compile(source)
        record["basis_checks"] = check_basis_points(source, compiled, spec, label)
        record["basis_grid"] = check_basis_grid(
            source, compiled, spec, label, upper_degree,
            getattr(args, "max_basis_grid_entries", 225), guard)
        record["stream"] = stream_summary(compiled, emit_limit)
        record["status"] = "PASS_SLICE"
    except (ScopeLimit, BudgetExceeded) as error:
        record.update({"status": "SCOPE_LIMIT", "error": str(error)})
    except (AssertionError, ValueError, OverflowError, MemoryError) as error:
        record.update({"status": "ERROR", "error": "%s: %s" %
                       (type(error).__name__, error)})
    finally:
        if compiler is not None:
            record["compiler"] = {
                "compiled_nodes": compiler.compiled_nodes,
                "cache_hits": compiler.cache_hits,
                "cache_evictions": compiler.cache_evictions,
                "max_cached_coefficients": compiler.max_cached_coefficients,
                "max_node_nnz": compiler.max_node_nnz,
                "max_node_shape": compiler.max_node_shape,
                "pair_products": compiler.pair_products,
            }
    record["seconds"] = time.monotonic() - started
    record["max_rss_bytes"] = guard.max_rss_seen
    record["guard_checks"] = guard.checks
    record["operations"] = guard.operations
    gc.collect()
    return record


def interval_record(model, bounds, label, guard):
    started = time.monotonic()
    nint = interval_eval(model["N"], bounds)
    qint = interval_eval(model["Q"], bounds)
    return {
        "label": label, "bounds": bounds,
        "N_lo": nint.lo, "N_hi": nint.hi,
        "Q_lo": qint.lo, "Q_hi": qint.hi,
        "polynomial_nonnegative_certified": nint.lo >= 0,
        "strict_interior_residual_certified": nint.lo > 0 and qint.lo > 0,
        "seconds": time.monotonic() - started,
        "max_rss_bytes": guard.max_rss_seen,
    }


def center_tile_pilot(reference, terms, e0, args):
    started = time.monotonic()
    guard = Guard(args.max_rss_mb, args.max_seconds)
    center = values_for(rounded_center())
    radius = Q(1, 100000000)
    initial = tuple((value - radius, value + radius) for value in center)
    rows = []
    lower_bounds = []
    # Exactly the same four-way cover as DIAG_TANGENT_CUT2, recomputed here.
    for mask in range(4):
        bounds = list(initial)
        for axis in (0, 1):
            lo, hi = bounds[axis]
            mid = (lo + hi) / 2
            bounds[axis] = (lo, mid) if not (mask & (1 << axis)) else (mid, hi)
        bounds = tuple(bounds)
        guard.check("center-tile")
        nint = interval_eval(reference["N"], bounds)
        qint = interval_eval(reference["Q"], bounds)
        assert nint.lo > 0 and qint.lo > 0
        lower = nint.lo / qint.hi
        assert lower > 0
        lower_bounds.append(lower)
        midpoint = tuple((lo + hi) / 2 for lo, hi in bounds)
        profile = Profile(midpoint[:M], 1 - midpoint[M])
        rational = tangent_eval(profile, KSTAR, e0)
        assert reference["N"].eval(midpoint) == reference["Q"].eval(midpoint) * rational["residual"]
        assert terms["N"].eval(midpoint) == reference["N"].eval(midpoint)
        rows.append({"mask": mask, "bounds": bounds,
                     "N_lo": nint.lo, "N_hi": nint.hi,
                     "Q_lo": qint.lo, "Q_hi": qint.hi,
                     "residual_lower_bound": lower,
                     "midpoint_identity": "PASS"})
    return {"status": "PASS_LOCAL", "radius": radius, "leaves": rows,
            "leaf_count": len(rows),
            "min_residual_lower_bound": min(lower_bounds),
            "coverage": "four exact halves in axes a_1 and a_2; other axes unsplit",
            "max_rss_bytes": guard.max_rss_seen,
            "seconds": time.monotonic() - started}


def negative_guard_pilot(reference, terms, e0, args):
    started = time.monotonic()
    guard = Guard(args.max_rss_mb, args.max_seconds)
    profile = Profile([Q(999, 1000)] * M, Q(999, 1000))
    values = values_for(profile)
    rational = tangent_eval(profile, KSTAR, e0)
    assert rational["negative_T"]
    nvalue, dropped, kept = guarded_point(terms, values)
    qvalue = terms["Q"].eval(values)
    guarded_residual = nvalue / qvalue
    assert terms["N"].eval(values) == reference["N"].eval(values)
    assert reference["N"].eval(values) == qvalue * rational["residual"]
    assert guarded_residual <= rational["cut2_residual"]
    assert guarded_residual <= rational["true_residual"]
    assert guarded_residual >= rational["residual"]
    # A small interior box exercises interval sign rules on the same negative factors.
    radius = Q(1, 10000)
    bounds = tuple((value - radius, value + radius) for value in values)
    total, qint, interval_dropped, interval_kept, straddling = guarded_interval(terms, bounds)
    unguarded = interval_eval(reference["N"], bounds)
    point_rows = []
    for local in (values, tuple((lo + hi) / 2 for lo, hi in bounds)):
        p = Profile(local[:M], 1 - local[M])
        r = tangent_eval(p, KSTAR, e0)
        nv, drop, _ = guarded_point(terms, local)
        qv = terms["Q"].eval(local)
        assert nv / qv <= r["cut2_residual"]
        assert nv / qv <= r["true_residual"]
        point_rows.append({"dropped": len(drop), "negative_T": len(r["negative_T"]),
                           "guarded_residual": nv / qv,
                           "tangent_residual": r["residual"]})
    return {
        "status": "PASS_GUARD_PILOT",
        "profile": values,
        "negative_T_at_profile": len(rational["negative_T"]),
        "dropped_at_profile": len(dropped), "kept_at_profile": len(kept),
        "guarded_residual": guarded_residual,
        "tangent_residual": rational["residual"],
        "cut2_residual": rational["cut2_residual"],
        "true_residual": rational["true_residual"],
        "box_radius": radius,
        "interval_dropped": len(interval_dropped),
        "interval_kept": len(interval_kept),
        "interval_straddling_kept": len(straddling),
        "unguarded_N_interval": (unguarded.lo, unguarded.hi),
        "guarded_N_interval": (total.lo, total.hi),
        "Q_interval": (qint.lo, qint.hi),
        "guarded_box_certified": total.lo > 0 and qint.lo > 0,
        "point_rows": point_rows,
        "max_rss_bytes": guard.max_rss_seen,
        "seconds": time.monotonic() - started,
    }


def run_pilot(args):
    started = time.monotonic()
    e0 = load_e0()
    reference = build_model(KSTAR.numerator, KSTAR.denominator, e0)
    terms = build_term_model(KSTAR.numerator, KSTAR.denominator, e0)
    center = values_for(rounded_center())
    assert dag_degree(reference["N"]) == FULL_DEGREES
    results = {
        "status": "RUNNING", "scope": "exact local/slice pilot only; no whole-cube claim",
        "K": KSTAR, "dag_nodes": dag_nodes(reference["N"]),
        "dag_degrees": dag_degree(reference["N"]),
        "full_shape": FULL_SHAPE, "full_entries": FULL_ENTRIES,
        "full_int64_GiB": FULL_ENTRIES * 8 / 1024 ** 3,
        "full_global_binomial_guard": math.prod(
            max(math.comb(n, k) for k in range(n + 1)) for n in FULL_DEGREES),
        "term_count": len(terms["terms"]),
        "slices": [],
    }
    write_results(args.output, results)
    try:
        # Static full-domain refusal happens before any coefficient allocation.
        full_spec = slice_specialization(center, tuple(range(M + 1)))
        results["full_domain_producer"] = run_slice(
            reference["N"], full_spec, "full-domain-cap-probe", args)
        # Real DAG slices, from one to three free axes; each is bounded independently.
        for free in ((0,), (0, 1), (0, 1, 2)):
            spec = slice_specialization(center, free)
            results["slices"].append(run_slice(
                reference["N"], spec, "center-slice-" + "-".join(map(str, free)),
                args, emit_limit=args.emit_limit if len(free) == 1 else 0))
            write_results(args.output, results)
        # A separately capped 4D probe records the next scaling bottleneck.
        probe_args = argparse.Namespace(**vars(args))
        probe_args.max_seconds = args.probe_4d_seconds
        probe_spec = slice_specialization(center, (0, 1, 2, 3))
        results["slice_4d_probe"] = run_slice(
            reference["N"], probe_spec, "center-slice-0-1-2-3-cap-probe", probe_args)
        write_results(args.output, results)
        # An affine small-subbox producer on two free axes.
        subbox = slice_specialization(center, (0, 1), Q(1, 1000))
        results["subbox_2d"] = run_slice(
            reference["N"], subbox, "center-subbox-a1-a2-r1-1000", args)
        # The full eight-dimensional tiny box is interval-only under the root cap.
        full_tiny = slice_specialization(center, tuple(range(M + 1)), Q(1, 100000000))
        results["full_tiny_bernstein"] = run_slice(
            reference["N"], full_tiny, "full-tiny-bernstein-cap-probe", args)
        results["center_tiles"] = center_tile_pilot(reference, terms, e0, args)
        results["negative_guard"] = negative_guard_pilot(reference, terms, e0, args)
        guard = Guard(args.max_rss_mb, args.max_seconds)
        results["full_cube_interval"] = interval_record(
            reference, tuple(((ZERO, ONE) for _ in range(M + 1))),
            "full-cube-interval", guard)
        production_records = ([results["full_domain_producer"]] +
                              results["slices"] +
                              [results["slice_4d_probe"], results["subbox_2d"],
                               results["full_tiny_bernstein"]])
        if any(row["status"] == "ERROR" for row in production_records):
            raise AssertionError("a Bernstein production record reported ERROR")
        results["completed_slice_labels"] = [
            row["label"] for row in production_records if row["status"] == "PASS_SLICE"]
        results["scope_limited_labels"] = [
            row["label"] for row in production_records if row["status"] == "SCOPE_LIMIT"]
        if not any(row["status"] == "PASS_SLICE" for row in results["slices"]):
            raise ScopeLimit("no real DAG slice completed")
        results["status"] = "PASS_PILOT"
        results["full_domain_status"] = "NOT_CERTIFIED"
    except (ScopeLimit, BudgetExceeded) as error:
        results.update({"status": "SCOPE_LIMIT", "error": str(error)})
    except Exception as error:
        results.update({"status": "ERROR", "error": "%s: %s" %
                        (type(error).__name__, error)})
    results["elapsed_seconds"] = time.monotonic() - started
    results["max_rss_bytes"] = rss_bytes()
    write_results(args.output, results)
    return results


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("self-test", "pilot"), nargs="?", default="pilot")
    parser.add_argument("--output", default=str(HERE / "tangent_stream_results.json"))
    parser.add_argument("--max-rss-mb", type=int, default=1800)
    parser.add_argument("--max-seconds", type=float, default=120)
    parser.add_argument("--max-root-entries", type=int, default=200_000)
    parser.add_argument("--max-shape-entries", type=int, default=2_000_000)
    parser.add_argument("--max-pair-products", type=int, default=5_000_000)
    parser.add_argument("--max-cache-coefficients", type=int, default=300_000)
    parser.add_argument("--max-operations", type=int, default=50_000_000)
    parser.add_argument("--max-basis-grid-entries", type=int, default=225)
    parser.add_argument("--probe-4d-seconds", type=float, default=10)
    parser.add_argument("--emit-limit", type=int, default=32)
    args = parser.parse_args()
    if args.max_rss_mb > 2048:
        parser.error("RSS limit must not exceed 2 GiB")
    if args.mode == "self-test":
        result = self_test()
        print(json.dumps(jsonable(result), sort_keys=True), flush=True)
        return 0
    result = run_pilot(args)
    print(json.dumps({key: result.get(key) for key in
                      ("status", "full_domain_status", "elapsed_seconds",
                       "max_rss_bytes", "term_count")}, sort_keys=True), flush=True)
    for row in result.get("slices", []):
        print(json.dumps({key: row.get(key) for key in
                          ("label", "status", "structural_entries", "seconds",
                           "max_rss_bytes", "error")}, sort_keys=True), flush=True)
    return 0 if result["status"] == "PASS_PILOT" else 2


if __name__ == "__main__":
    sys.exit(main())
