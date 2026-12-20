#!/usr/bin/env python3
"""Streaming exact Bernstein slices for the C1 r=5 full-ratio polynomial.

Only one ratio-control slice is converted at a time, and the full 11-axis
tensor is never allocated.  A full PASS requires every ratio control and every
recursive leaf to pass; limited runs are explicitly PARTIAL or UNDECIDED.
"""
import sys
sys.dont_write_bytecode = True

import argparse
import gc
import itertools
import json
import math
import os
import resource
import time
from fractions import Fraction
from pathlib import Path

# Keep numerical libraries from silently using more than the requested core.
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
              "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_name] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "seven-cost"))
sys.path.insert(0, str(HERE))
from c1_probe_build import build_k8

INT64_MAX = (1 << 63) - 1
INT64_MIN = -(1 << 63)


class GuardError(ArithmeticError):
    """An arithmetic or memory guard stopped the certificate."""


class BudgetExhausted(ArithmeticError):
    """The time budget stopped the certificate."""


class Undecided(ArithmeticError):
    """A negative control remains at the permitted recursion depth."""


class Guards:
    def __init__(self, max_rss_mb, max_seconds):
        self.max_rss = int(max_rss_mb * 1024 * 1024)
        self.deadline = time.monotonic() + max_seconds if max_seconds > 0 else None
        self.max_rss_seen = 0
        self.checks = 0

    def rss_bytes(self):
        value = int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        # macOS reports bytes; Linux reports KiB.
        return value if sys.platform == "darwin" else value * 1024

    def check(self, where):
        self.checks += 1
        rss = self.rss_bytes()
        self.max_rss_seen = max(self.max_rss_seen, rss)
        if rss > self.max_rss:
            raise GuardError("RSS guard at %s: %d > %d bytes" %
                             (where, rss, self.max_rss))
        if self.deadline is not None and time.monotonic() > self.deadline:
            raise BudgetExhausted("time guard at %s" % where)


def ratio_tables(degrees, ratio_axes):
    """Unnormalized power-to-Bernstein matrices for each ratio axis."""
    tables = []
    for axis in ratio_axes:
        n = degrees[axis]
        tables.append([
            [math.comb(n - q, k - q) if k >= q else 0
             for q in range(n + 1)]
            for k in range(n + 1)
        ])
    return tables


def make_slice(poly, r, degrees, control, tables, guards=None):
    """Return N, d for the rational slice N/d at one ratio control.

    If q is a ratio power and k its control, the unnormalized weight is
    comb(n-q,k-q), and d=prod comb(n,k).  Thus N/d is the exact Bernstein
    coefficient polynomial in the remaining base variables (seven at r=5).
    """
    ratio_axes = tuple(range(r + 1, 2 * r))
    acc = {}
    for term_index, (mono, value) in enumerate(poly.d.items()):
        if guards is not None and term_index % 65536 == 0:
            guards.check("slice-generation")
        weight = 1
        for i, axis in enumerate(ratio_axes):
            weight *= tables[i][control[i]][mono[axis]]
            if weight == 0:
                break
        if weight == 0:
            continue
        base = mono[:r + 1] + (mono[-1],)
        acc[base] = acc.get(base, 0) + value * weight
    for key in [key for key, value in acc.items() if value == 0]:
        del acc[key]
    denominator = 1
    for i, axis in enumerate(ratio_axes):
        denominator *= math.comb(degrees[axis], control[i])
    if denominator <= 0:
        raise GuardError("nonpositive ratio denominator")
    return acc, denominator


def checked_split(b, axis, guards):
    """Outward lower de Casteljau split with explicit int64 overflow guards."""
    if not isinstance(b, np.ndarray) or b.dtype != np.dtype(np.int64):
        raise GuardError("split input is not int64")
    if axis < 0 or axis >= b.ndim or b.shape[axis] < 2:
        raise GuardError("degenerate split axis")
    guards.check("split-input")
    lo = int(b.min())
    hi = int(b.max())
    # The addition in every de Casteljau step must be representable.
    if max(abs(lo), abs(hi)) > INT64_MAX // 2:
        raise GuardError("int64 addition guard: min=%d max=%d" % (lo, hi))
    x = np.moveaxis(b, axis, 0)
    left = x.copy()
    right = x.copy()
    y = x
    for k in range(1, len(x)):
        lo = int(y.min())
        hi = int(y.max())
        if max(abs(lo), abs(hi)) > INT64_MAX // 2:
            raise GuardError("int64 recurrence guard at axis %d step %d" %
                             (axis, k))
        y = (y[1:] + y[:-1]) // 2
        left[k] = y[0]
        right[-1 - k] = y[-1]
    guards.check("split-output")
    return np.moveaxis(left, 0, axis), np.moveaxis(right, 0, axis)


def prove_recursive(b, depth, max_depth, guards, stats):
    """Depth-first recursive splits with explicit ownership and bounded stack memory."""
    stack = [(b, depth)]
    while stack:
        current, current_depth = stack.pop()
        guards.check("proof-node")
        stats["nodes"] += 1
        if int(current.min()) >= 0:
            stats["leaves"] += 1
            stats["max_depth"] = max(stats["max_depth"], current_depth)
            del current
            continue
        if current_depth >= max_depth:
            raise Undecided("negative Bernstein control at depth %d" % current_depth)

        best = None
        best_score = None
        for axis in range(current.ndim):
            if current.shape[axis] < 2:
                continue
            left, right = checked_split(current, axis, guards)
            score = (
                min(0, int(left.min())) + min(0, int(right.min())),
                -int(np.count_nonzero(left < 0) + np.count_nonzero(right < 0)),
                axis,
            )
            if best_score is None or score > best_score:
                best = (left, right)
                best_score = score
            else:
                del left, right
        if best is None:
            raise Undecided("negative control on an unsplittable array")
        left, right = best
        # Push the right sibling first so the left branch is processed first.
        # The parent array is released before either child is processed.
        stack.append((right, current_depth + 1))
        stack.append((left, current_depth + 1))
        del current, left, right, best


def convert_slice(slice_poly, base_degrees, scale_bits, guards):
    """Wrapper retaining only the int64 result after exact conversion."""
    shape = tuple(n + 1 for n in base_degrees)
    scale = sum(abs(value) for value in slice_poly.values())
    if scale <= 0:
        raise GuardError("zero polynomial has no positive scale")
    quantum = (1 << scale_bits) - 1
    started = time.monotonic()
    guards.check("slice-conversion-start")
    x = np.zeros(shape, dtype=object)
    for mono, value in slice_poly.items():
        x[mono] += value
    guards.check("slice-monomial-array")
    for axis, n in enumerate(base_degrees):
        if n == 0:
            continue
        basis = np.array([
            [math.comb(n - j, k - j) if k >= j else 0
             for j in range(n + 1)]
            for k in range(n + 1)
        ], dtype=object)
        x = np.moveaxis(np.tensordot(basis, x, axes=(1, axis)), 0, axis)
        del basis
        guards.check("slice-axis-%d" % axis)
    divisor_bound = 1
    factors = []
    for n in base_degrees:
        factor = [math.comb(n, k) for k in range(n + 1)]
        factors.append(factor)
        divisor_bound *= max(factor)
    if divisor_bound > INT64_MAX:
        raise GuardError("Bernstein divisor exceeds int64")
    divisors = np.ones(shape, dtype=np.int64)
    for axis, factor in enumerate(factors):
        reshape = [1] * len(shape)
        reshape[axis] = len(factor)
        divisors *= np.asarray(factor, dtype=np.int64).reshape(reshape)
    guards.check("slice-divisors")
    out = np.empty(shape, dtype=np.int64)
    for index in np.ndindex(shape):
        value = (int(x[index]) * quantum) // (scale * int(divisors[index]))
        if value < -quantum or value > quantum:
            raise GuardError("normalized coefficient guard at %s: %d" %
                             (index, value))
        out[index] = value
    guards.check("slice-normalization")
    info = {
        "shape": list(shape),
        "scale": str(scale),
        "scale_bits": scale.bit_length(),
        "quantum_bits": scale_bits,
        "min_coeff": int(out.min()),
        "max_coeff": int(out.max()),
        "conversion_seconds": time.monotonic() - started,
    }
    del x, divisors
    gc.collect()
    guards.check("slice-conversion-end")
    return out, info


def evaluate_sparse(poly, point):
    total = Fraction(0)
    for mono, value in poly.d.items():
        term = Fraction(value)
        for exponent, coordinate in zip(mono, point):
            if exponent:
                term *= coordinate ** exponent
        total += term
    return total


def evaluate_slice(slice_poly, denominator, point):
    total = Fraction(0)
    for mono, value in slice_poly.items():
        term = Fraction(value, denominator)
        for exponent, coordinate in zip(mono, point):
            if exponent:
                term *= coordinate ** exponent
        total += term
    return total


def self_test(guards):
    """Exact partition-of-unity and negative/overflow guard tests on tiny cases."""
    for r in (1, 2):
        poly = build_k8(r)
        degrees = tuple(max(mono[axis] for mono in poly.d)
                        for axis in range(2 * r + 1))
        ratio_axes = tuple(range(r + 1, 2 * r))
        ratio_shape = tuple(degrees[axis] + 1 for axis in ratio_axes)
        tables = ratio_tables(degrees, ratio_axes)
        base_point = [Fraction(1 + i, 7 + i) for i in range(r + 2)]
        ratio_point = [Fraction(2 + i, 5 + i) for i in range(r - 1)]
        full_point = [Fraction(0) for _ in range(2 * r + 1)]
        for i in range(r + 1):
            full_point[i] = base_point[i]
        full_point[2 * r] = base_point[-1]
        for i, axis in enumerate(ratio_axes):
            full_point[axis] = ratio_point[i]
        expected = evaluate_sparse(poly, full_point)
        reconstructed = Fraction(0)
        for control in itertools.product(*(range(n) for n in ratio_shape)):
            slice_poly, denominator = make_slice(poly, r, degrees, control, tables)
            value = evaluate_slice(slice_poly, denominator, base_point)
            basis_value = Fraction(1)
            for i, axis in enumerate(ratio_axes):
                n = degrees[axis]
                k = control[i]
                x = ratio_point[i]
                basis_value *= (math.comb(n, k) * x ** k *
                                (1 - x) ** (n - k))
            reconstructed += value * basis_value
        if reconstructed != expected:
            raise AssertionError("partition-of-unity mismatch at r=%d" % r)

    stats = {"nodes": 0, "leaves": 0, "max_depth": 0}
    try:
        prove_recursive(np.array([[-1]], dtype=np.int64), 0, 2, guards, stats)
    except Undecided:
        pass
    else:
        raise AssertionError("negative test incorrectly passed")
    try:
        checked_split(np.array([[INT64_MAX], [INT64_MAX]], dtype=np.int64),
                      0, guards)
    except GuardError:
        pass
    else:
        raise AssertionError("overflow test incorrectly passed")
    left, right = checked_split(np.array([[-3], [0]], dtype=np.int64), 0, guards)
    if left[:, 0].tolist() != [-3, -2] or right[:, 0].tolist() != [-2, 0]:
        raise AssertionError("outward rounding test failed")
    return {"status": "PASS", "tests": ["partition_of_unity_r1_r2",
                                           "negative_not_pass", "overflow_guard",
                                           "outward_rounding"]}


def write_results(path, results):
    if not path.name.startswith("stream_"):
        raise ValueError("output must be a stream_* file")
    path.write_text(json.dumps(results, indent=2, sort_keys=True) + "\n")


def remaining_indices():
    return tuple(c for c in itertools.product(range(5,7),range(6),range(5),range(4))
                 if c[1:] != (5,4,3))


def subset_status(records):
    if any(v["status"] == "ERROR" for v in records):
        return "ERROR"
    if any(v["status"] != "PASS" or not v.get("full_cube_pass_contribution") for v in records):
        return "UNDECIDED"
    expected = remaining_indices()
    actual = [tuple(v["control"]) for v in records]
    if len(set(actual)) != len(actual) or not set(actual).issubset(expected):
        return "ERROR"
    return "PASS_SUBSET" if len(actual) == len(expected) else "PARTIAL"


def run(args):
    started = time.monotonic()
    guards = Guards(args.max_rss_mb, args.max_seconds)
    output = Path(args.output).resolve()
    results = {
        "status": "RUNNING",
        "full_cube_pass": False,
        "r": args.r,
        "k": 454362,
        "t": 100000,
        "total_positive": 7,
        "max_depth": args.max_depth,
        "max_rss_limit_bytes": guards.max_rss,
        "max_seconds": args.max_seconds,
        "scale_bits": args.scale_bits,
        "slice_results": [],
    }
    # Replace any previous result before doing work, so a crash cannot leave a
    # stale PASS behind.
    write_results(output, results)
    try:
        guards.check("before-build")
        poly = build_k8(args.r)
        guards.check("after-build")
        nvars = 2 * args.r + 1
        degrees = tuple(max(mono[axis] for mono in poly.d)
                        for axis in range(nvars))
        ratio_axes = tuple(range(args.r + 1, 2 * args.r))
        base_degrees = degrees[:args.r + 1] + degrees[2 * args.r:]
        ratio_shape = tuple(degrees[axis] + 1 for axis in ratio_axes)
        total_controls = math.prod(ratio_shape)
        tables = ratio_tables(degrees, ratio_axes)
        full_shape = tuple(n + 1 for n in degrees)
        slice_shape = tuple(n + 1 for n in base_degrees)
        occupied_ratio_powers = {
            mono[args.r + 1:2 * args.r] for mono in poly.d
        }
        results.update({
            "monomials": len(poly.d),
            "degrees": list(degrees),
            "base_degrees": list(base_degrees),
            "ratio_shape": list(ratio_shape),
            "ratio_controls_total": total_controls,
            "occupied_ratio_power_tuples": len(occupied_ratio_powers),
            "full_tensor_control_count_hypothetical": math.prod(full_shape),
            "full_tensor_int64_bytes_hypothetical": math.prod(full_shape) * 8,
            "slice_int64_bytes": math.prod(slice_shape) * 8,
            "full_tensor_allocated": False,
            "build_seconds": time.monotonic() - started,
        })
        if getattr(args, "remaining_r5", False):
            if args.r != 5 or args.ratio_control is not None or args.last_only or args.convert_only:
                raise ValueError("remaining-r5 requires the standard r=5 proof")
            controls = remaining_indices()
            results["requested_controls"] = len(controls)
            if args.max_slices:
                controls = controls[:args.max_slices]
            results["subset"] = "remaining_r5"
        elif args.ratio_control is not None:
            control = tuple(args.ratio_control)
            if len(control) != len(ratio_shape) or any(
                    k < 0 or k >= n for k, n in zip(control, ratio_shape)):
                raise ValueError("invalid ratio control")
            controls = [control]
        elif args.last_only:
            controls = [tuple(n - 1 for n in ratio_shape)]
        else:
            controls = itertools.product(*(range(n) for n in ratio_shape))
            if args.max_slices > 0:
                controls = itertools.islice(controls, args.max_slices)

        attempted = 0
        stop = False
        for control in controls:
            if stop:
                break
            attempted += 1
            slice_started = time.monotonic()
            record = {
                "control": list(control),
                "status": "RUNNING",
                "full_cube_pass_contribution": False,
            }
            results["slice_results"].append(record)
            stats = {"nodes": 0, "leaves": 0, "max_depth": 0}
            try:
                guards.check("slice-start")
                generation_started = time.monotonic()
                slice_poly, denominator = make_slice(
                    poly, args.r, degrees, control, tables, guards)
                record["generation_seconds"] = time.monotonic() - generation_started
                guards.check("slice-generated")
                record.update({
                    "denominator": str(denominator),
                    "slice_monomials": len(slice_poly),
                })
                no_more_slices = (
                    args.last_only or args.ratio_control is not None or
                    attempted == total_controls or
                    (args.max_slices > 0 and attempted >= args.max_slices)
                )
                if no_more_slices:
                    del poly
                    gc.collect()
                    guards.check("source-polynomial-released")
                    record["source_polynomial_released"] = True
                if not slice_poly:
                    record.update({"status": "PASS", "method": "exact_zero",
                                   "leaves": 1, "max_depth": 0})
                elif all(value >= 0 for value in slice_poly.values()):
                    record.update({"status": "PASS", "method": "power_nonnegative",
                                   "leaves": 1, "max_depth": 0})
                else:
                    bernstein, conversion = convert_slice(
                        slice_poly, base_degrees, args.scale_bits, guards)
                    record["conversion"] = conversion
                    del slice_poly
                    if args.convert_only:
                        record.update({"status": "CONVERTED", "method": "bernstein"})
                    else:
                        proof_started = time.monotonic()
                        try:
                            prove_recursive(bernstein, 0, args.max_depth, guards, stats)
                        finally:
                            record["proof_seconds"] = time.monotonic() - proof_started
                        record.update({"status": "PASS", "method": "bernstein_recursive",
                                       "leaves": stats["leaves"],
                                       "max_depth": stats["max_depth"],
                                       "nodes": stats["nodes"]})
                    del bernstein
                if record["status"] == "PASS":
                    record["full_cube_pass_contribution"] = True
            except Undecided as error:
                record.update({"status": "UNDECIDED", "error": str(error),
                               "nodes": stats["nodes"], "leaves": stats["leaves"]})
            except BudgetExhausted as error:
                record.update({"status": "UNDECIDED", "error": str(error),
                               "nodes": stats["nodes"], "leaves": stats["leaves"]})
                stop = True
            except (GuardError, OverflowError, ValueError, MemoryError) as error:
                record.update({"status": "ERROR", "error": str(error),
                               "nodes": stats["nodes"], "leaves": stats["leaves"]})
                stop = True
            record["seconds"] = time.monotonic() - slice_started
            record["max_rss_bytes"] = guards.rss_bytes()
            results["ratio_controls_attempted"] = attempted
            results["max_rss_bytes"] = guards.max_rss_seen
            results["elapsed_seconds"] = time.monotonic() - started
            write_results(output, results)
            print("slice %s %s %.3fs rss=%.1fMiB" %
                  (control, record["status"], record["seconds"],
                   record["max_rss_bytes"] / 1048576), flush=True)
            if record["status"] not in ("PASS", "CONVERTED") and not getattr(args, "remaining_r5", False):
                stop = True
            if args.convert_only and args.max_slices == 0 and not args.last_only:
                # Conversion-only is a benchmark, never a full certificate.
                stop = False

        all_attempted = attempted == total_controls
        all_pass = all(record["status"] == "PASS"
                       for record in results["slice_results"])
        limited = (args.last_only or args.ratio_control is not None or
                   (args.max_slices > 0 and attempted < total_controls) or
                   args.convert_only)
        if results.get("subset") == "remaining_r5":
            results["status"] = subset_status(results["slice_results"])
        elif all_attempted and all_pass and not limited:
            results["status"] = "PASS"
            results["full_cube_pass"] = True
        elif any(record["status"] == "ERROR"
                 for record in results["slice_results"]):
            results["status"] = "ERROR"
        elif any(record["status"] == "UNDECIDED"
                 for record in results["slice_results"]):
            results["status"] = "UNDECIDED"
        elif all_pass and attempted and limited:
            results["status"] = "PASS_SLICE" if attempted == 1 else "PARTIAL"
        elif attempted < total_controls:
            results["status"] = "PARTIAL"
        else:
            results["status"] = "UNDECIDED"
        results["full_cube_pass"] = bool(results["status"] == "PASS")
    except BudgetExhausted as error:
        results["status"] = "UNDECIDED"
        results["error"] = str(error)
    except (GuardError, OverflowError, ValueError, MemoryError) as error:
        results["status"] = "ERROR"
        results["error"] = str(error)
    except Exception as error:
        results["status"] = "ERROR"
        results["error"] = "%s: %s" % (type(error).__name__, error)
    timed_records = [record for record in results["slice_results"]
                     if "seconds" in record]
    total_controls = results.get("requested_controls", results.get("ratio_controls_total"))
    attempted = results.get("ratio_controls_attempted", 0)
    if timed_records and total_controls and attempted < total_controls:
        mean_seconds = sum(record["seconds"] for record in timed_records) / len(timed_records)
        remaining = total_controls - attempted
        results["runtime_estimate"] = {
            "method": "mean observed slice seconds times remaining controls; not a bound",
            "mean_observed_slice_seconds": mean_seconds,
            "remaining_controls": remaining,
            "estimated_remaining_seconds": mean_seconds * remaining,
            "estimated_full_seconds": (time.monotonic() - started) +
                                      mean_seconds * remaining,
        }
    results["max_rss_bytes"] = guards.max_rss_seen
    results["elapsed_seconds"] = time.monotonic() - started
    results["guard_checks"] = guards.checks
    write_results(output, results)
    print(json.dumps({key: results.get(key) for key in
                      ("status", "full_cube_pass", "r", "monomials",
                       "ratio_controls_attempted", "ratio_controls_total",
                       "max_rss_bytes", "elapsed_seconds")}, sort_keys=True),
          flush=True)
    return 0 if results["status"] in ("PASS", "PASS_SLICE", "PASS_SUBSET") else 2


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--r", type=int, default=5)
    parser.add_argument("--remaining-r5", action="store_true")
    parser.add_argument("--last-only", action="store_true")
    parser.add_argument("--ratio-control", type=int, nargs="*")
    parser.add_argument("--max-slices", type=int, default=0)
    parser.add_argument("--max-depth", type=int, default=80)
    parser.add_argument("--scale-bits", type=int, default=62)
    parser.add_argument("--max-rss-mb", type=int, default=2800)
    parser.add_argument("--max-seconds", type=int, default=10800)
    parser.add_argument("--convert-only", action="store_true")
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--output", default=str(HERE / "stream_results.json"))
    args = parser.parse_args()
    if args.r < 1 or args.r > 5:
        parser.error("this C1 builder supports 1 <= r <= 5")
    if not 20 <= args.scale_bits <= 62:
        parser.error("scale bits must be in [20,62]")
    if args.max_depth < 0 or args.max_slices < 0:
        parser.error("negative limit")
    if args.self_test:
        guards = Guards(args.max_rss_mb, args.max_seconds)
        result = self_test(guards)
        print(json.dumps(result, sort_keys=True), flush=True)
        return 0
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
