#!/usr/bin/env python3
"""Independent small-slice coefficient verifier for tangent_stream.py.

The reference below deliberately uses sparse power arithmetic, not the
producer's Bernstein addition/multiplication routines.  It then expands each
normalized Bernstein basis polynomial into power coefficients and compares
the complete sparse dictionaries.  This is only a capped pilot verifier; it
is not a full-domain power-tensor construction or a global certificate.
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
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions; never run with -O")
sys.setrecursionlimit(20000)

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import tangent_stream as ts
from slack_polynomial import Poly

ZERO = Q(0)


class PowerPoly:
    """Sparse power coefficients, with structural per-axis degree bounds."""

    __slots__ = ("degrees", "coeffs")

    def __init__(self, degrees, coeffs):
        self.degrees = tuple(degrees)
        self.coeffs = {tuple(k): Q(v) for k, v in coeffs.items() if Q(v)}

    @property
    def nnz(self):
        return len(self.coeffs)

    @property
    def shape_size(self):
        return math.prod(n + 1 for n in self.degrees)

    def constant_value(self):
        if any(self.degrees) or len(self.coeffs) > 1:
            return None
        return next(iter(self.coeffs.values()), ZERO)


def pconst(value, nvars):
    value = Q(value)
    return PowerPoly((0,) * nvars,
                     {(0,) * nvars: value} if value else {})


def pvariable(axis, nvars, lo, hi):
    lo, hi = Q(lo), Q(hi)
    degrees = [0] * nvars
    degrees[axis] = 1
    i0 = [0] * nvars
    i1 = [0] * nvars
    i1[axis] = 1
    # lo + (hi-lo)x in the power basis, independently of BPoly's [lo,hi].
    return PowerPoly(degrees, {tuple(i0): lo, tuple(i1): hi - lo})


def paccum(out, index, value):
    if not value:
        return
    value = out.get(index, ZERO) + value
    if value:
        out[index] = value
    else:
        out.pop(index, None)


def padd(left, right, guard):
    if not left.coeffs:
        return right
    if not right.coeffs:
        return left
    degrees = tuple(max(a, b) for a, b in zip(left.degrees, right.degrees))
    guard.shape(degrees, "reference-power-add")
    out = dict(left.coeffs)
    for index, value in right.coeffs.items():
        paccum(out, index, value)
        guard.tick("reference-power-add")
    return PowerPoly(degrees, out)


def pneg(poly):
    return PowerPoly(poly.degrees, {k: -v for k, v in poly.coeffs.items()})


def pmul(left, right, guard):
    if not left.coeffs or not right.coeffs:
        return pconst(0, len(left.degrees))
    lc = left.constant_value()
    rc = right.constant_value()
    if lc is not None:
        return PowerPoly(right.degrees, {k: lc * v for k, v in right.coeffs.items()})
    if rc is not None:
        return PowerPoly(left.degrees, {k: rc * v for k, v in left.coeffs.items()})
    degrees = tuple(a + b for a, b in zip(left.degrees, right.degrees))
    guard.shape(degrees, "reference-power-mul")
    pairs = left.nnz * right.nnz
    guard.pairs(pairs, "reference-power-mul")
    out = {}
    for li, lv in left.coeffs.items():
        for ri, rv in right.coeffs.items():
            index = tuple(a + b for a, b in zip(li, ri))
            paccum(out, index, lv * rv)
            guard.tick("reference-power-mul")
    guard.check("reference-power-mul-end")
    return PowerPoly(degrees, out)


class PowerCompiler:
    """Independent DAG compiler with a hard cap on retained reference coefficients."""

    def __init__(self, spec, guard, max_cache_coefficients):
        self.spec = spec
        self.guard = guard
        self.max_cache_coefficients = max_cache_coefficients
        self.memo = {}
        self.cached_coefficients = 0
        self.max_cached_coefficients = 0
        self.compiled_nodes = 0
        self.pair_products = 0

    def compile(self, poly):
        key = id(poly)
        if key in self.memo:
            return self.memo[key]
        self.guard.check("reference-power-DAG")
        if poly.op == "const":
            answer = pconst(poly.value, self.spec.nvars)
        elif poly.op == "var":
            variable = poly.value
            if variable not in self.spec.axis:
                answer = pconst(self.spec.lower[variable], self.spec.nvars)
            else:
                axis = self.spec.axis[variable]
                answer = pvariable(axis, self.spec.nvars,
                                   self.spec.lower[variable],
                                   self.spec.upper[variable])
        elif poly.op == "neg":
            answer = pneg(self.compile(poly.args[0]))
        elif poly.op == "add":
            answer = padd(self.compile(poly.args[0]),
                          self.compile(poly.args[1]), self.guard)
        elif poly.op == "mul":
            left = self.compile(poly.args[0])
            right = self.compile(poly.args[1])
            self.pair_products += left.nnz * right.nnz
            answer = pmul(left, right, self.guard)
        else:
            raise ValueError(poly.op)
        self.compiled_nodes += 1
        self.cached_coefficients += answer.nnz
        self.max_cached_coefficients = max(self.max_cached_coefficients,
                                           self.cached_coefficients)
        if self.cached_coefficients > self.max_cache_coefficients:
            raise ts.ScopeLimit("reference cache cap: %d > %d" %
                                (self.cached_coefficients,
                                 self.max_cache_coefficients))
        self.memo[key] = answer
        return answer


def evaluate_power(poly, point):
    total = ZERO
    for index, coefficient in poly.coeffs.items():
        term = coefficient
        for exponent, value in zip(index, point):
            if exponent:
                term *= Q(value) ** exponent
        total += term
    return total


def bernstein_to_power(poly, guard, max_contributions):
    """Expand B_{k,n}(x)=C(n,k)x^k(1-x)^(n-k) independently."""
    out = {}
    contributions = 0
    for index, coefficient in poly.coeffs.items():
        choices = []
        for k, n in zip(index, poly.degrees):
            choices.append([
                (k + j, Q(math.comb(n, k)) * ((-1) ** j) *
                 math.comb(n - k, j))
                for j in range(n - k + 1)
            ])
        for combo in itertools.product(*choices):
            exponent = tuple(item[0] for item in combo)
            value = coefficient
            for item in combo:
                value *= item[1]
            paccum(out, exponent, value)
            contributions += 1
            if contributions > max_contributions:
                raise ts.ScopeLimit("basis expansion cap: %d > %d" %
                                    (contributions, max_contributions))
            guard.tick("independent-basis-expansion")
    guard.check("independent-basis-expansion-end")
    return {k: v for k, v in out.items() if v}, contributions


def power_digest(poly):
    digest = hashlib.sha256()
    for index in sorted(poly.coeffs):
        digest.update((",".join(map(str, index)) + ":" +
                       str(poly.coeffs[index]) + ";").encode())
    return digest.hexdigest()


def bernstein_digest(poly):
    digest = hashlib.sha256()
    count = 0
    negative = 0
    for index, value in ts.coefficient_stream(poly):
        count += 1
        negative += value < 0
        digest.update((",".join(map(str, index)) + ":" + str(value) + ";").encode())
    return {"entries": count, "negative": negative,
            "sha256_exact_stream": digest.hexdigest()}


def check_points(source, bernstein, power, spec):
    count = 0
    for local in ts.local_points(spec.nvars):
        physical = spec.physical_point(local)
        expected = source.eval(physical)
        assert evaluate_power(power, local) == expected
        assert ts.evaluate_bernstein(bernstein, local) == expected
        count += 1
    return count


def run_case(source, spec, label, args):
    started = time.monotonic()
    guard = ts.Guard(args.max_rss_mb, args.max_seconds,
                     args.max_shape_entries, args.max_pair_products,
                     args.max_operations)
    record = {"label": label, "free_axes": spec.free,
              "lower": spec.lower, "upper": spec.upper, "status": "RUNNING"}
    try:
        degrees = ts.specialized_degree(source, spec)
        entries = math.prod(n + 1 for n in degrees)
        record.update({"structural_degrees": degrees, "structural_entries": entries})
        if entries > args.max_root_entries:
            raise ts.ScopeLimit("reference root cap: %d > %d" %
                                (entries, args.max_root_entries))
        bernstein_compiler = ts.BernsteinCompiler(
            spec, guard, args.max_cache_coefficients)
        bernstein = bernstein_compiler.compile(source)
        power_compiler = PowerCompiler(spec, guard, args.max_cache_coefficients)
        power = power_compiler.compile(source)
        converted, contributions = bernstein_to_power(
            bernstein, guard, args.max_conversion_contributions)
        assert converted == power.coeffs, (
            label, "coefficient mismatch",
            len(converted), len(power.coeffs))
        points = check_points(source, bernstein, power, spec)
        record.update({
            "status": "PASS_IDENTITY",
            "exact_coefficient_match": True,
            "power_nonzero": power.nnz,
            "bernstein_nonzero": bernstein.nnz,
            "basis_expansion_contributions": contributions,
            "pointwise_checks": points,
            "power_sha256": power_digest(power),
            "bernstein_stream": bernstein_digest(bernstein),
            "bernstein_compiler": {
                "compiled_nodes": bernstein_compiler.compiled_nodes,
                "cache_hits": bernstein_compiler.cache_hits,
                "cache_evictions": bernstein_compiler.cache_evictions,
                "pair_products": bernstein_compiler.pair_products,
                "max_node_nnz": bernstein_compiler.max_node_nnz,
            },
            "power_compiler": {
                "compiled_nodes": power_compiler.compiled_nodes,
                "pair_products": power_compiler.pair_products,
                "max_cached_coefficients": power_compiler.max_cached_coefficients,
            },
        })
    except (ts.ScopeLimit, ts.BudgetExceeded) as error:
        record.update({"status": "SCOPE_LIMIT", "error": str(error)})
    except (AssertionError, ValueError, OverflowError, MemoryError) as error:
        record.update({"status": "ERROR", "error": "%s: %s" %
                       (type(error).__name__, error)})
    record["seconds"] = time.monotonic() - started
    record["max_rss_bytes"] = guard.max_rss_seen
    record["operations"] = guard.operations
    gc.collect()
    return record


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", default=str(HERE / "tangent_stream_verification.json"))
    parser.add_argument("--max-rss-mb", type=int, default=1800)
    parser.add_argument("--max-seconds", type=float, default=90)
    parser.add_argument("--max-root-entries", type=int, default=3500)
    parser.add_argument("--max-shape-entries", type=int, default=2_000_000)
    parser.add_argument("--max-pair-products", type=int, default=20_000_000)
    parser.add_argument("--max-cache-coefficients", type=int, default=500_000)
    parser.add_argument("--max-operations", type=int, default=100_000_000)
    parser.add_argument("--max-conversion-contributions", type=int, default=3_000_000)
    args = parser.parse_args()
    if args.max_rss_mb > 2048:
        parser.error("RSS limit must not exceed 2 GiB")
    started = time.monotonic()
    e0 = ts.load_e0()
    model = ts.build_model(ts.KSTAR.numerator, ts.KSTAR.denominator, e0)
    center = ts.values_for(ts.rounded_center())
    results = {"status": "RUNNING",
               "scope": "independent capped coefficient verification only",
               "full_entries_not_attempted": ts.FULL_ENTRIES,
               "cases": []}
    ts.write_results(args.output, results)
    cases = [((0,), None), ((0, 1), None), ((0, 1, 2), None),
             ((0, 1), Q(1, 1000))]
    try:
        for free, radius in cases:
            spec = ts.slice_specialization(center, free, radius)
            label = "verify-" + "-".join(map(str, free)) + (
                "-subbox" if radius is not None else "")
            results["cases"].append(run_case(model["N"], spec, label, args))
            ts.write_results(args.output, results)
        if any(case["status"] == "ERROR" for case in results["cases"]):
            results["status"] = "ERROR"
        elif any(case["status"] != "PASS_IDENTITY" for case in results["cases"]):
            results["status"] = "SCOPE_LIMIT"
        else:
            results["status"] = "PASS_VERIFICATION"
    except Exception as error:
        results.update({"status": "ERROR", "error": "%s: %s" %
                        (type(error).__name__, error)})
    results["elapsed_seconds"] = time.monotonic() - started
    results["max_rss_bytes"] = ts.rss_bytes()
    ts.write_results(args.output, results)
    print(json.dumps({"status": results["status"],
                      "elapsed_seconds": results["elapsed_seconds"],
                      "max_rss_bytes": results["max_rss_bytes"]}, sort_keys=True),
          flush=True)
    for case in results["cases"]:
        print(json.dumps(ts.jsonable({key: case.get(key) for key in
                                     ("label", "status", "seconds",
                                      "max_rss_bytes", "power_nonzero",
                                      "basis_expansion_contributions", "error")}),
                         sort_keys=True), flush=True)
    return 0 if results["status"] == "PASS_VERIFICATION" else 2


if __name__ == "__main__":
    sys.exit(main())
