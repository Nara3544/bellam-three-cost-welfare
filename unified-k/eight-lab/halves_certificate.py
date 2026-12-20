#!/usr/bin/env python3
"""Exact streaming half-split suffix slices with seven free base variables.

The requested r=5 suffix is (5,4,3), the last three entries of the negative
STREAM root control (4,5,4,3).  Only the first profit-ratio axis is bisected at
1/2.  Every generated slice is a polynomial in (a_1,...,a_5,s,h); the witness
point is used for exact ranking and obstruction checks, never as a substitute
for a base-cube proof.

No full 11-axis tensor is allocated.  A PASS_SUFFIX result covers only the 14
requested local ratio controls, not the full ratio cube.
"""
import sys
sys.dont_write_bytecode = True

import argparse
import gc
import itertools
import json
import math
import os
import time
from fractions import Fraction
from pathlib import Path

# Set these before importing NumPy through stream_certificate.
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
              "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_name] = "1"

import stream_certificate as sc
from c1_probe_build import build_k8
from stream_witness import POINT, CONTROL as STREAM_CONTROL

HERE = Path(__file__).resolve().parent
R = 5
SUFFIX = (5, 4, 3)
SIDES = ("L", "R")


def write_results(path, results):
    """Write only halves_* JSON, replacing stale status before a run."""
    path = Path(path)
    if not path.name.startswith("halves_") or path.suffix != ".json":
        raise ValueError("output must be a halves_*.json file")
    path.write_text(json.dumps(results, indent=2, sort_keys=True) + "\n")


def split_weights(n):
    """Return exact de Casteljau weight vectors for both half boxes.

    The recurrence is intentionally the same one as ratio_fiber.split, but
    each entry is a sparse vector of Fraction weights over root controls.
    Thus left[l] and right[l] are convex combinations, not rounded lower
    approximations.
    """
    if n < 1:
        raise ValueError("split axis must have positive degree")
    zero = Fraction(0)
    one = Fraction(1)
    x = [{i: one} for i in range(n + 1)]
    left = [dict(v) for v in x]
    right = [dict(v) for v in x]
    y = x
    for k in range(1, n + 1):
        next_y = []
        for i in range(len(y) - 1):
            keys = set(y[i]) | set(y[i + 1])
            vector = {}
            for j in keys:
                value = (y[i].get(j, zero) + y[i + 1].get(j, zero)) / 2
                if value:
                    vector[j] = value
            next_y.append(vector)
        y = next_y
        left[k] = dict(y[0])
        right[-1 - k] = dict(y[-1])
    for side in (left, right):
        for vector in side:
            if sum(vector.values(), zero) != 1:
                raise AssertionError("de Casteljau weights are not normalized")
            if any(value < 0 for value in vector.values()):
                raise AssertionError("negative de Casteljau weight")
    if left[0] != {0: one} or right[n] != {n: one}:
        raise AssertionError("half-split endpoint mismatch")
    return {"L": left, "R": right}


def ratio_denominator(degrees, ratio_axes, control):
    denominator = 1
    for i, axis in enumerate(ratio_axes):
        denominator *= math.comb(degrees[axis], control[i])
    if denominator <= 0:
        raise sc.GuardError("nonpositive ratio denominator")
    return denominator


def half_slice(poly, r, degrees, control, side, weights, tables, guards=None):
    """Stream one exact local ratio-Bernstein coefficient polynomial.

    If root slice j is N_j/d_j and the local de Casteljau weight is w_j,
    the local slice is sum_j w_j*N_j/d_j.  We choose a positive integer D
    clearing every denominator and return (N,D), where N/D is that local
    slice.  Only the sparse seven-base-variable accumulator is retained.
    """
    ratio_axes = tuple(range(r + 1, 2 * r))
    if len(control) != len(ratio_axes) or side not in SIDES:
        raise ValueError("invalid local ratio control or side")
    n0 = degrees[ratio_axes[0]]
    if not 0 <= control[0] <= n0:
        raise ValueError("invalid first ratio control")
    vector = weights[side][control[0]]
    root_data = []
    cleared = 1
    for j, weight in sorted(vector.items()):
        if not weight:
            continue
        root_control = (j,) + tuple(control[1:])
        denominator = ratio_denominator(degrees, ratio_axes, root_control)
        root_data.append((j, root_control, denominator, weight))
        cleared = math.lcm(cleared, denominator * weight.denominator)
    if not root_data:
        raise sc.GuardError("empty de Casteljau support")

    # There are only 840 possible ratio power tuples at r=5.  Precomputing
    # their integer weights keeps the 3.9-million-term streaming pass simple.
    weight_by_q = {}
    q_ranges = [range(degrees[axis] + 1) for axis in ratio_axes]
    for q in itertools.product(*q_ranges):
        total = 0
        for _j, root_control, denominator, weight in root_data:
            a = 1
            for i in range(len(ratio_axes)):
                a *= tables[i][root_control[i]][q[i]]
                if not a:
                    break
            if a:
                total += (a * weight.numerator *
                          (cleared // (denominator * weight.denominator)))
        if total:
            weight_by_q[q] = total

    acc = {}
    for term_index, (mono, value) in enumerate(poly.d.items()):
        if guards is not None and term_index % 65536 == 0:
            guards.check("half-slice-generation")
        weight = weight_by_q.get(mono[r + 1:2 * r])
        if weight is None:
            continue
        base = mono[:r + 1] + (mono[-1],)
        acc[base] = acc.get(base, 0) + value * weight
    for key in [key for key, value in acc.items() if value == 0]:
        del acc[key]
    info = {
        "support": [j for j, _root, _d, _w in root_data],
        "weight_vectors": {
            str(j): str(weight) for j, _root, _d, weight in root_data
        },
    }
    return acc, cleared, info


def exact_value(slice_poly, denominator, point, base_degrees):
    """Evaluate a rational sparse slice exactly using one final Fraction.

    For coordinate p_i/q_i and degree n_i, multiplication by
    Q=prod_i q_i^n_i turns each monomial into an integer weight
    prod_i p_i^e_i q_i^(n_i-e_i).  This avoids a Fraction operation per term.
    """
    if len(point) != len(base_degrees):
        raise ValueError("base point dimension mismatch")
    common = 1
    weights = []
    for n, coordinate in zip(base_degrees, point):
        p, q = coordinate.numerator, coordinate.denominator
        common *= q ** n
        weights.append([p ** e * q ** (n - e) for e in range(n + 1)])
    total = 0
    for mono, value in slice_poly.items():
        term = value
        for axis, exponent in enumerate(mono):
            # Zero exponents still carry q_i^n_i in the common denominator.
            term *= weights[axis][exponent]
        total += term
    return Fraction(total, denominator * common)


def value_fields(value):
    return {
        "exact_value_numerator": str(value.numerator),
        "exact_value_denominator": str(value.denominator),
        "approx_value_for_display_only": format(float(value), ".17g"),
    }


def can_reuse(support, root_records):
    """Convexity reuse is allowed only with a PASS for every support root."""
    return all(root_records[j]["status"] == "PASS" for j in support)


def attempt_certificate(slice_poly, denominator, base_degrees, args, guards):
    """Convert and prove one cleared slice, returning a record on all outcomes."""
    record = {
        "denominator": str(denominator),
        "slice_monomials": len(slice_poly),
        "slice_scale": str(sum(abs(value) for value in slice_poly.values())),
        "status": "RUNNING",
        "requested_slice_pass_contribution": False,
    }
    stats = {"nodes": 0, "leaves": 0, "max_depth": 0}
    bernstein = None
    started = time.monotonic()
    try:
        guards.check("certificate-start")
        if not slice_poly:
            record.update({"status": "PASS", "method": "exact_zero",
                           "leaves": 1, "max_depth": 0})
        elif all(value >= 0 for value in slice_poly.values()):
            record.update({"status": "PASS", "method": "power_nonnegative",
                           "leaves": 1, "max_depth": 0})
        else:
            bernstein, conversion = sc.convert_slice(
                slice_poly, base_degrees, args.scale_bits, guards)
            record["conversion"] = conversion
            # Clear the shared dictionary as well as the local reference so
            # the caller does not retain the source during recursion.
            slice_poly.clear()
            proof_started = time.monotonic()
            try:
                sc.prove_recursive(bernstein, 0, args.max_depth, guards, stats)
            finally:
                record["proof_seconds"] = time.monotonic() - proof_started
            record.update({"status": "PASS", "method": "bernstein_recursive",
                           "leaves": stats["leaves"],
                           "max_depth": stats["max_depth"],
                           "nodes": stats["nodes"]})
        if record["status"] == "PASS":
            record["requested_slice_pass_contribution"] = True
    except sc.Undecided as error:
        record.update({"status": "UNDECIDED", "error": str(error),
                       "nodes": stats["nodes"], "leaves": stats["leaves"],
                       "max_depth": stats["max_depth"]})
    except sc.BudgetExhausted as error:
        record.update({"status": "UNDECIDED", "error": str(error),
                       "budget_exhausted": True,
                       "nodes": stats["nodes"], "leaves": stats["leaves"],
                       "max_depth": stats["max_depth"]})
    except (sc.GuardError, OverflowError, ValueError, MemoryError) as error:
        record.update({"status": "ERROR", "error": str(error),
                       "nodes": stats["nodes"], "leaves": stats["leaves"],
                       "max_depth": stats["max_depth"]})
    except Exception as error:
        record.update({"status": "ERROR",
                       "error": "%s: %s" % (type(error).__name__, error),
                       "nodes": stats["nodes"], "leaves": stats["leaves"],
                       "max_depth": stats["max_depth"]})
    finally:
        record["seconds"] = time.monotonic() - started
        record["max_rss_bytes"] = guards.rss_bytes()
        del bernstein
        del slice_poly
        gc.collect()
    return record


def base_record(control, side=None):
    record = {"control": list(control)}
    if side is not None:
        record["side"] = side
    return record


def self_test(guards):
    """Software and identity tests; these are not a C1 theorem PASS."""
    # Check the weight recurrence, including both orientations and endpoints.
    for n in range(1, 7):
        weights = split_weights(n)
        for side in SIDES:
            for vector in weights[side]:
                assert sum(vector.values(), Fraction(0)) == 1
                assert all(value >= 0 for value in vector.values())
        assert weights["L"][0] == {0: Fraction(1)}
        assert weights["R"][n] == {n: Fraction(1)}

    # The fast exact evaluator must agree with the independent Fraction
    # evaluator on a nontrivial built slice.
    r = 2
    poly = build_k8(r)
    degrees = tuple(max(mono[axis] for mono in poly.d)
                    for axis in range(2 * r + 1))
    ratio_axes = tuple(range(r + 1, 2 * r))
    base_degrees = degrees[:r + 1] + degrees[2 * r:]
    tables = sc.ratio_tables(degrees, ratio_axes)
    control = tuple(0 for _axis in ratio_axes)
    slice_poly, denominator = sc.make_slice(poly, r, degrees, control, tables)
    point = tuple(Fraction(2 + i, 7 + i) for i in range(r + 2))
    assert exact_value(slice_poly, denominator, point, base_degrees) == \
        sc.evaluate_slice(slice_poly, denominator, point)
    del slice_poly, poly
    gc.collect()

    # Full partition-of-unity reconstruction on both halves for r=2,3.
    # This checks the local weight formula, suffix controls, and orientation
    # against direct evaluation of the original sparse polynomial.
    for r in (2, 3):
        poly = build_k8(r)
        degrees = tuple(max(mono[axis] for mono in poly.d)
                        for axis in range(2 * r + 1))
        ratio_axes = tuple(range(r + 1, 2 * r))
        base_degrees = degrees[:r + 1] + degrees[2 * r:]
        tables = sc.ratio_tables(degrees, ratio_axes)
        weights = split_weights(degrees[ratio_axes[0]])
        base_point = tuple(Fraction(2 + i, 7 + i) for i in range(r + 2))
        other_ratios = tuple(Fraction(2 + i, 5 + i)
                             for i in range(1, r - 1))
        u = Fraction(3, 7)
        for side in SIDES:
            first_ratio = u / 2 if side == "L" else (1 + u) / 2
            ratio_point = (first_ratio,) + other_ratios
            full_point = [Fraction(0) for _ in range(2 * r + 1)]
            for i in range(r + 1):
                full_point[i] = base_point[i]
            full_point[2 * r] = base_point[-1]
            for i, axis in enumerate(ratio_axes):
                full_point[axis] = ratio_point[i]
            expected = sc.evaluate_sparse(poly, full_point)
            reconstructed = Fraction(0)
            ranges = [range(degrees[axis] + 1) for axis in ratio_axes]
            for local_control in itertools.product(*ranges):
                local_poly, local_denominator, _info = half_slice(
                    poly, r, degrees, local_control, side, weights, tables,
                    guards)
                value = exact_value(local_poly, local_denominator,
                                    base_point, base_degrees)
                basis_value = Fraction(1)
                for i, axis in enumerate(ratio_axes):
                    n = degrees[axis]
                    k = local_control[i]
                    coordinate = u if i == 0 else ratio_point[i]
                    basis_value *= (math.comb(n, k) * coordinate ** k *
                                    (1 - coordinate) ** (n - k))
                reconstructed += value * basis_value
                del local_poly
            if reconstructed != expected:
                raise AssertionError("half partition mismatch r=%d side=%s" %
                                     (r, side))
        del poly
        gc.collect()

    # A negative root must block convexity reuse even if another root passes.
    fake_roots = [{"status": "PASS"}, {"status": "NEGATIVE_AT_POINT"}]
    assert can_reuse([0], fake_roots)
    assert not can_reuse([0, 1], fake_roots)
    software = sc.self_test(guards)
    return {"status": "PASS", "tests": [
        "exact_de_Casteljau_weights", "fast_exact_evaluator",
        "half_partition_r2_r3", "negative_root_blocks_reuse",
        "stream_certificate_software_tests",
    ], "stream_self_test": software}


def run(args):
    started = time.monotonic()
    guards = sc.Guards(args.max_rss_mb, args.max_seconds)
    output = Path(args.output).resolve()
    results = {
        "status": "RUNNING",
        "full_cube_pass": False,
        "full_polynomial_counterexample": False,
        "requested_suffix_pass": False,
        "r": R,
        "k": 454362,
        "t": 100000,
        "total_positive": 7,
        "suffix": list(SUFFIX),
        "split_axis": 0,
        "split_at": "1/2",
        "base_variables": ["a1", "a2", "a3", "a4", "a5", "s", "h"],
        "base_variables_free": True,
        "witness_point_for_ranking_only": [str(value) for value in POINT],
        "max_depth": args.max_depth,
        "scale_bits": args.scale_bits,
        "max_rss_limit_bytes": guards.max_rss,
        "max_seconds": args.max_seconds,
        "thread_environment": {name: os.environ[name] for name in
                               ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS",
                                "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                                "VECLIB_MAXIMUM_THREADS")},
        "root_controls": [],
        "local_controls": [],
        "scope": ("Fourteen local slices on the two first-ratio halves with "
                  "suffix (5,4,3); all seven base variables are free. This "
                  "is not a full 11-variable cube certificate."),
    }
    write_results(output, results)
    root_values = {}
    local_values = {}
    stop = False
    try:
        guards.check("before-build")
        poly = build_k8(R)
        guards.check("after-build")
        nvars = 2 * R + 1
        degrees = tuple(max(mono[axis] for mono in poly.d)
                        for axis in range(nvars))
        ratio_axes = tuple(range(R + 1, 2 * R))
        base_degrees = degrees[:R + 1] + degrees[2 * R:]
        tables = sc.ratio_tables(degrees, ratio_axes)
        weights = split_weights(degrees[ratio_axes[0]])
        results.update({
            "monomials": len(poly.d),
            "degrees": list(degrees),
            "base_degrees": list(base_degrees),
            "ratio_axes": list(ratio_axes),
            "ratio_shape": [degrees[axis] + 1 for axis in ratio_axes],
            "slice_int64_bytes": math.prod(n + 1 for n in base_degrees) * 8,
            "full_tensor_allocated": False,
            "build_seconds": time.monotonic() - started,
        })
        if tuple(degrees[axis] + 1 for axis in ratio_axes) != (7, 6, 5, 4):
            raise sc.GuardError("unexpected ratio shape")
        if tuple(degrees[axis] for axis in ratio_axes[1:]) != SUFFIX:
            raise sc.GuardError("unexpected suffix degrees")

        # Root order puts the known negative witness and the previously
        # unattempted/hard flat end first.  These are preparatory root proofs;
        # new local controls are ordered separately below.
        root_order = [4, 5, 6, 3, 2, 1, 0]
        witness_path = HERE / "stream_witness.json"
        stored_witness = json.loads(witness_path.read_text())
        stored_value = Fraction(int(stored_witness["exact_value_numerator"]),
                                int(stored_witness["exact_value_denominator"]))
        for j in root_order:
            if stop:
                break
            control = (j,) + SUFFIX
            record = base_record(control)
            record["status"] = "RUNNING"
            results["root_controls"].append(record)
            slice_started = time.monotonic()
            try:
                guards.check("root-slice-start")
                slice_poly, denominator = sc.make_slice(
                    poly, R, degrees, control, tables, guards)
                value = exact_value(slice_poly, denominator, POINT,
                                    base_degrees)
                root_values[j] = value
                record.update(value_fields(value))
                record["denominator"] = str(denominator)
                record["slice_monomials"] = len(slice_poly)
                if control == STREAM_CONTROL:
                    record["matches_stream_witness"] = value == stored_value
                    if value != stored_value:
                        raise sc.GuardError("STREAM witness value mismatch")
                if value < 0:
                    record.update({
                        "status": "NEGATIVE_AT_POINT",
                        "method": "exact_rational_evaluation",
                        "interpretation": ("This root slice is not nonnegative "
                                           "on the base cube and cannot be "
                                           "reused by convexity."),
                    })
                    del slice_poly
                    gc.collect()
                else:
                    certificate = attempt_certificate(
                        slice_poly, denominator, base_degrees, args, guards)
                    record.update(certificate)
                if record.get("budget_exhausted"):
                    stop = True
                if record["status"] == "ERROR":
                    stop = True
            except sc.BudgetExhausted as error:
                record.update({"status": "UNDECIDED", "error": str(error),
                               "budget_exhausted": True})
                stop = True
            except Exception as error:
                record.update({"status": "ERROR",
                               "error": "%s: %s" % (type(error).__name__, error)})
                stop = True
            record["seconds"] = time.monotonic() - slice_started
            record["max_rss_bytes"] = guards.rss_bytes()
            results["max_rss_bytes"] = max(guards.max_rss_seen,
                                            guards.rss_bytes())
            results["elapsed_seconds"] = time.monotonic() - started
            write_results(output, results)
            print("root %s %s %.3fs rss=%.1fMiB" %
                  (control, record["status"], record["seconds"],
                   record["max_rss_bytes"] / 1048576), flush=True)

        # Index root records by first control for the reuse predicate.
        root_by_j = {record["control"][0]: record
                     for record in results["root_controls"]}
        if not stop and len(root_by_j) == 7:
            # First pass: generate every requested local slice, evaluate it
            # exactly at the known point, check its convex identity, and discard
            # it.  This supplies an exact, reproducible hardest-first ordering.
            for side in SIDES:
                for local_index in range(degrees[ratio_axes[0]] + 1):
                    control = (local_index,) + SUFFIX
                    record = base_record(control, side)
                    record["status"] = "RANKED"
                    results["local_controls"].append(record)
                    slice_started = time.monotonic()
                    try:
                        guards.check("ranking-slice-start")
                        slice_poly, denominator, info = half_slice(
                            poly, R, degrees, control, side, weights, tables,
                            guards)
                        value = exact_value(slice_poly, denominator, POINT,
                                            base_degrees)
                        local_values[(side, local_index)] = value
                        expected = sum((weight * root_values[j]
                                        for j, weight in
                                        weights[side][local_index].items()),
                                       Fraction(0))
                        if value != expected:
                            raise sc.GuardError(
                                "local/root convex identity mismatch at %s %s" %
                                (side, control))
                        support = info["support"]
                        reusable = can_reuse(support, root_by_j)
                        if reusable and value < 0:
                            raise sc.GuardError(
                                "positive root certificates imply negative local value")
                        record.update(value_fields(value))
                        record.update({
                            "denominator": str(denominator),
                            "slice_monomials": len(slice_poly),
                            "slice_scale": str(sum(abs(v) for v in slice_poly.values())),
                            "support": support,
                            "weight_vectors": info["weight_vectors"],
                            "convexity_identity_at_witness_point": True,
                            "reuse_possible": reusable,
                        })
                        del slice_poly
                        gc.collect()
                    except sc.BudgetExhausted as error:
                        record.update({"status": "UNDECIDED", "error": str(error),
                                       "budget_exhausted": True})
                        stop = True
                    except Exception as error:
                        record.update({"status": "ERROR",
                                       "error": "%s: %s" %
                                                (type(error).__name__, error)})
                        stop = True
                    record["ranking_seconds"] = time.monotonic() - slice_started
                    record["max_rss_bytes"] = guards.rss_bytes()
                    results["max_rss_bytes"] = max(guards.max_rss_seen,
                                                    guards.rss_bytes())
                    results["elapsed_seconds"] = time.monotonic() - started
                    write_results(output, results)
                    print("rank %s %s %.3fs" %
                          (side, control, record["ranking_seconds"]), flush=True)
                    if stop:
                        break
                if stop:
                    break

        # New controls come first, sorted by exact value at the STREAM point.
        # This is a deterministic difficulty heuristic, not a proof that one
        # control is globally hardest.  Reusable controls follow them.
        def order_key(record):
            side = record["side"]
            index = record["control"][0]
            value = local_values.get((side, index))
            return (0 if not record.get("reuse_possible") else 1,
                    value if value is not None else Fraction(0),
                    0 if side == "R" else 1, index)

        ordered = sorted(results["local_controls"], key=order_key)
        results["ranking_basis"] = (
            "New (not convexity-reusable) controls first, then increasing "
            "exact rational value at the STREAM base point; ties use R before "
            "L and then the local index. This orders tests, not mathematical "
            "difficulty.")
        results["test_order"] = [
            {"side": record["side"], "control": record["control"],
             "reuse_possible": record.get("reuse_possible", False)}
            for record in ordered
        ]
        write_results(output, results)

        attempted_new = 0
        for record in ordered:
            if stop:
                break
            if record["status"] != "RANKED":
                continue
            side = record["side"]
            local_index = record["control"][0]
            control = tuple(record["control"])
            if record.get("reuse_possible"):
                # The ranking pass already checked the exact local/root
                # identity.  Every supporting root has a base-cube PASS.
                record.update({
                    "status": "PASS_BY_CONVEXITY",
                    "method": "exact_de_Casteljau_convexity",
                    "reused_root_controls": [[j] + list(SUFFIX)
                                              for j in record["support"]],
                    "requested_slice_pass_contribution": True,
                    "seconds": 0.0,
                })
                write_results(output, results)
                print("local %s %s PASS_BY_CONVEXITY" % (side, control),
                      flush=True)
                continue

            if args.max_new_controls and attempted_new >= args.max_new_controls:
                record["status"] = "NOT_ATTEMPTED"
                continue
            attempted_new += 1
            slice_started = time.monotonic()
            try:
                guards.check("new-local-slice-start")
                slice_poly, denominator, info = half_slice(
                    poly, R, degrees, control, side, weights, tables, guards)
                value = exact_value(slice_poly, denominator, POINT,
                                    base_degrees)
                if value != local_values[(side, local_index)]:
                    raise sc.GuardError("local slice changed between passes")
                if denominator != int(record["denominator"]):
                    raise sc.GuardError("local denominator changed between passes")
                if value < 0:
                    record.update(value_fields(value))
                    record.update({
                        "status": "NEGATIVE_AT_POINT",
                        "method": "exact_rational_evaluation",
                        "interpretation": ("This local slice is negative at "
                                           "the exact base point; no base-cube "
                                           "nonnegativity proof is possible."),
                    })
                    del slice_poly
                    gc.collect()
                else:
                    certificate = attempt_certificate(
                        slice_poly, denominator, base_degrees, args, guards)
                    record.update(certificate)
                if record.get("budget_exhausted"):
                    stop = True
                if record["status"] == "ERROR":
                    stop = True
                if record["status"] == "UNDECIDED" and args.stop_on_undecided:
                    stop = True
            except sc.BudgetExhausted as error:
                record.update({"status": "UNDECIDED", "error": str(error),
                               "budget_exhausted": True})
                stop = True
            except Exception as error:
                record.update({"status": "ERROR",
                               "error": "%s: %s" % (type(error).__name__, error)})
                stop = True
            record["seconds"] = time.monotonic() - slice_started
            record["max_rss_bytes"] = guards.rss_bytes()
            results["max_rss_bytes"] = max(guards.max_rss_seen,
                                            guards.rss_bytes())
            results["elapsed_seconds"] = time.monotonic() - started
            write_results(output, results)
            print("local %s %s %s %.3fs rss=%.1fMiB" %
                  (side, control, record["status"], record["seconds"],
                   record["max_rss_bytes"] / 1048576), flush=True)

        del poly
        gc.collect()
        records = results["local_controls"]
        statuses = [record["status"] for record in records]
        root_statuses = [record["status"] for record in results["root_controls"]]
        pass_statuses = {"PASS", "PASS_BY_CONVEXITY"}
        if any(status == "ERROR" for status in root_statuses + statuses):
            results["status"] = "ERROR"
        elif any(status == "NEGATIVE_AT_POINT" for status in statuses):
            results["status"] = "NEGATIVE_SLICE_WITNESS"
        elif any(status in ("UNDECIDED", "NOT_ATTEMPTED", "RANKED", "RUNNING")
                 for status in statuses) or stop:
            results["status"] = "UNDECIDED"
        elif len(records) == 14 and all(status in pass_statuses
                                       for status in statuses):
            results["status"] = "PASS_SUFFIX"
            results["requested_suffix_pass"] = True
        else:
            results["status"] = "PARTIAL"
        results["full_cube_pass"] = False
        results["full_polynomial_counterexample"] = False
        results["new_controls_attempted"] = attempted_new
        results["max_rss_bytes"] = max(guards.max_rss_seen, guards.rss_bytes())
        results["elapsed_seconds"] = time.monotonic() - started
        results["guard_checks"] = guards.checks
        write_results(output, results)
        print(json.dumps({key: results.get(key) for key in
                          ("status", "requested_suffix_pass", "full_cube_pass",
                           "new_controls_attempted", "max_rss_bytes",
                           "elapsed_seconds")}, sort_keys=True), flush=True)
        return 0 if results["status"] == "PASS_SUFFIX" else 2
    except sc.BudgetExhausted as error:
        results["status"] = "UNDECIDED"
        results["error"] = str(error)
    except Exception as error:
        results["status"] = "ERROR"
        results["error"] = "%s: %s" % (type(error).__name__, error)
    results["full_cube_pass"] = False
    results["full_polynomial_counterexample"] = False
    results["max_rss_bytes"] = max(guards.max_rss_seen, guards.rss_bytes())
    results["elapsed_seconds"] = time.monotonic() - started
    write_results(output, results)
    print(json.dumps(results, sort_keys=True), flush=True)
    return 2


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", default=str(HERE / "halves_results.json"))
    parser.add_argument("--max-rss-mb", type=int, default=2800,
                        help="RSS guard in MiB; 2800 MiB is below 2.8 GiB")
    parser.add_argument("--max-seconds", type=int, default=7200)
    parser.add_argument("--max-depth", type=int, default=80)
    parser.add_argument("--scale-bits", type=int, default=62)
    parser.add_argument("--max-new-controls", type=int, default=0,
                        help="optional diagnostic limit; zero attempts all")
    parser.add_argument("--stop-on-undecided", action="store_true")
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.max_rss_mb <= 0 or args.max_seconds <= 0:
        parser.error("resource limits must be positive")
    if args.max_depth < 0 or args.max_new_controls < 0:
        parser.error("negative limit")
    if not 20 <= args.scale_bits <= 62:
        parser.error("scale bits must be in [20,62]")
    if args.self_test:
        guards = sc.Guards(args.max_rss_mb, args.max_seconds)
        result = self_test(guards)
        result["max_rss_bytes"] = max(guards.max_rss_seen, guards.rss_bytes())
        print(json.dumps(result, sort_keys=True), flush=True)
        return 0
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
