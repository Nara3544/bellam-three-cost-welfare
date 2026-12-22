#!/usr/bin/env python3
"""Refine the full-box directed upper while reusing results.json's lower pilot."""
import argparse
import json
import os
from fractions import Fraction

import joint_continuous as j

HERE = os.path.dirname(os.path.abspath(__file__))


def partition(fine_denominator, initial_grid):
    if not fine_denominator:
        return None
    assert fine_denominator % 20 == 0
    lo, hi = Fraction(1, 10), Fraction(3, 20)
    left = [Fraction(0), Fraction(1, 50), Fraction(1, 25),
            Fraction(3, 50), Fraction(2, 25), Fraction(9, 100), lo]
    right = [hi, Fraction(4, 25), Fraction(9, 50), Fraction(1, 5),
             Fraction(1, 4), Fraction(7, 20), Fraction(1, 2),
             Fraction(3, 4), Fraction(1)]
    fine = [lo + Fraction(k, fine_denominator)
            for k in range(1, fine_denominator // 20)]
    return left + fine + right


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--subdivisions", type=int, default=4)
    parser.add_argument("--initial-grid", type=int, default=24)
    parser.add_argument("--fine-denominator", type=int, default=0,
                        help="multiple of 20; use 1/denominator steps on [0.10,0.15]")
    parser.add_argument("--max-iter", type=int, default=80)
    args = parser.parse_args()
    assert args.subdivisions >= 1 and args.initial_grid >= 1 and args.max_iter >= 0
    assert args.fine_denominator >= 0

    path = os.path.join(HERE, "results.json")
    with open(path) as handle:
        output = json.load(handle)
    lower_scaled = int(output["exact_lower"]["fixed"]["scaled_integer"])
    lower_fixed = Fraction(output["exact_lower"]["fixed"]["fixed_units_exact"])
    assert lower_fixed > j.old_upper_fixed()

    box = j.box_data()
    indices = j.optimize_indices()
    nsub = args.subdivisions
    envelopes = []
    for i in indices:
        for k in range(nsub):
            ylo = Fraction(i * nsub + k, j.N * nsub)
            yhi = Fraction(i * nsub + k + 1, j.N * nsub)
            envelopes.append(j.make_envelope(box, ylo, yhi))
    breaks = partition(args.fine_denominator, args.initial_grid)
    print("upper envelopes:", len(envelopes),
          "initial intervals:", len(breaks) - 1 if breaks else args.initial_grid,
          flush=True)
    upper = j.adaptive_upper(box, envelopes, lower_scaled,
                             initial_grid=args.initial_grid,
                             max_iter=args.max_iter, initial_breaks=breaks)
    upper_fixed = j.fixed_fraction(upper["upper"])
    print("exact full-box upper fixed:", j.decimal_string(upper_fixed),
          "iterations:", upper["iterations"], flush=True)
    reduction = (100 * (Fraction(j.OPT_SUM_FIXED) - upper_fixed)
                 / j.BASELINE_GAP_FIXED)
    output["exact_upper"] = {
        "fixed": j.fixed_record(upper["upper"]),
        "lower": j.fixed_record(upper["lower"]),
        "upper_minus_lower": j.fixed_record(upper["gap"]),
        "iterations": upper["iterations"],
        "intervals_evaluated": upper["intervals_evaluated"],
        "initial_grid": upper["initial_grid"],
        "fine_denominator": args.fine_denominator,
        "subdivisions_per_original_cell": nsub,
        "stopped_at_requested_tolerance": upper["stopped_at_requested_tolerance"],
        "maximizing_kappa_interval": upper["maximizing_kappa_interval"],
        "continuous_reduction_at_least_percent": j.fraction_record(reduction),
    }
    output["accounting"]["continuous_reduction_at_least_percent_from_exact_upper"] = \
        j.fraction_record(reduction)
    with open(path, "w") as handle:
        json.dump(output, handle, indent=1)
    print("wrote", path, flush=True)


if __name__ == "__main__":
    main()
