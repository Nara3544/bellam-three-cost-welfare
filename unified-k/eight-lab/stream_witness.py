#!/usr/bin/env python3
"""Reproduce the exact negative ratio-slice witness without claiming a full counterexample."""
import sys
sys.dont_write_bytecode = True

import argparse
import json
import time
from fractions import Fraction
from pathlib import Path

import stream_certificate as sc
from c1_probe_build import build_k8

HERE = Path(__file__).resolve().parent
CONTROL = (4, 5, 4, 3)
POINT = tuple(Fraction(value) for value in (
    "1/524288", "29/256", "61/512", "65/512", "35/256", "3/2048", "1/8"
))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", default=str(HERE / "stream_witness.json"))
    parser.add_argument("--max-rss-mb", type=int, default=2800)
    parser.add_argument("--max-seconds", type=int, default=600)
    args = parser.parse_args()
    output = Path(args.output).resolve()
    if not output.name.startswith("stream_"):
        parser.error("output must be a stream_* file")
    guards = sc.Guards(args.max_rss_mb, args.max_seconds)
    started = time.monotonic()
    result = {
        "status": "RUNNING",
        "full_cube_pass": False,
        "full_polynomial_counterexample": False,
        "control": list(CONTROL),
        "base_point": [str(value) for value in POINT],
    }
    sc.write_results(output, result)
    try:
        r = 5
        poly = build_k8(r)
        guards.check("witness-build")
        degrees = tuple(max(mono[axis] for mono in poly.d)
                        for axis in range(2 * r + 1))
        ratio_axes = tuple(range(r + 1, 2 * r))
        tables = sc.ratio_tables(degrees, ratio_axes)
        slice_poly, denominator = sc.make_slice(
            poly, r, degrees, CONTROL, tables, guards)

        # Independent integer aggregation, including the essential q>k zero.
        explicit = {}
        for index, (mono, value) in enumerate(poly.d.items()):
            if index % 65536 == 0:
                guards.check("witness-independent-aggregation")
            weight = 1
            for i, axis in enumerate(ratio_axes):
                q = mono[axis]
                k = CONTROL[i]
                n = degrees[axis]
                if q <= k:
                    weight *= sc.math.comb(n - q, k - q)
                else:
                    weight = 0
                    break
            if weight == 0:
                continue
            base = mono[:r + 1] + (mono[-1],)
            explicit[base] = explicit.get(base, 0) + value * weight
        explicit = {key: value for key, value in explicit.items() if value}
        if explicit != slice_poly:
            raise sc.GuardError("independent slice aggregation mismatch")
        value = sc.evaluate_slice(slice_poly, denominator, POINT)
        independent_value = sc.evaluate_slice(explicit, denominator, POINT)
        guards.check("witness-evaluation")
        if value != independent_value:
            raise sc.GuardError("independent slice evaluation mismatch")
        result.update({
            "slice_monomials": len(slice_poly),
            "slice_denominator": str(denominator),
            "slice_scale": str(sum(abs(v) for v in slice_poly.values())),
            "independent_aggregation_equal": True,
            "independent_evaluation_equal": True,
            "exact_value_numerator": str(value.numerator),
            "exact_value_denominator": str(value.denominator),
            "approx_value_for_display_only": format(float(value), ".17g"),
            "interpretation": (
                "The selected root ratio-Bernstein coefficient polynomial is negative "
                "at this exact base point. This defeats the sufficient independent-"
                "slice nonnegativity strategy; it does not by itself evaluate or "
                "refute the full 11-variable polynomial."
            ),
        })
        result["status"] = "NEGATIVE_SLICE_WITNESS" if value < 0 else "NO_NEGATIVE_WITNESS"
    except Exception as error:
        result["status"] = "ERROR"
        result["error"] = "%s: %s" % (type(error).__name__, error)
    result["max_rss_bytes"] = max(guards.max_rss_seen, guards.rss_bytes())
    result["elapsed_seconds"] = time.monotonic() - started
    sc.write_results(output, result)
    print(json.dumps(result, sort_keys=True), flush=True)
    return 0 if result["status"] == "NEGATIVE_SLICE_WITNESS" else 2


if __name__ == "__main__":
    sys.exit(main())
