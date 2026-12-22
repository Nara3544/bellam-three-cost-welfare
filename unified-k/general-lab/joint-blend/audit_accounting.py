#!/usr/bin/env python3
"""Audit of ../joint-continuous conditional accounting (read-only).

Reproduces every number in ../joint-continuous/README.md and results.json
from the inherited modules and checks the direction logic of the
conditional accounting

    reduction(V) = 100 * (1,114,876 - V) / 350,354,
    conditional gap(V) = 350,354 + V - 1,114,876
                     = 6,779,381 + V - 7,543,903.

Writes audit_results.json in this directory only.  Nothing in
../joint-continuous is modified.
"""
import json
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(LAB, "startup-decay-valid"))
sys.path.insert(0, os.path.join(LAB, "shared-cell-budget"))
sys.path.insert(0, os.path.join(LAB, "joint-continuous"))

from decay_valid import U, LEAF, integral_test  # noqa: E402
from diagnose_cells import cell_params  # noqa: E402
import joint_continuous as jc  # noqa: E402

N = jc.N
GAP = 350354
OPT_SUM = 1114876
SLOPE_SUM = 6779381
RHS = 7543903
TOTAL = 7894257


def main():
    out = {"checks": {}, "findings": []}

    # 1. baseline reproduction
    ok, total, rhs, _ = integral_test(LEAF, N, mode="exp", early_stop=False)
    assert not ok and total == TOTAL and rhs == RHS and total - rhs == GAP
    out["checks"]["baseline"] = {"total": total, "rhs": rhs, "gap": GAP,
                                 "reproduced": True}

    # 2. per-cell decomposition and disjointness
    opt_sum = slope_sum = 0
    n_opt = n_slope = 0
    seen = set()
    for i in range(N):
        cp = cell_params(LEAF, i, N)
        assert i not in seen
        seen.add(i)
        if cp["active"] == "opt":
            opt_sum += cp["contrib"]
            n_opt += 1
            assert 1725 <= i <= 2047
        else:
            slope_sum += cp["contrib"]
            n_slope += 1
            assert 0 <= i <= 1724
    assert (n_opt, n_slope) == (323, 1725)
    assert opt_sum == OPT_SUM and slope_sum == SLOPE_SUM
    assert opt_sum + slope_sum == total
    out["checks"]["cell_split"] = {
        "opt_cells": n_opt, "opt_sum": opt_sum,
        "slope_cells": n_slope, "slope_sum": slope_sum,
        "disjoint_and_complete": True,
        "note": ("joint_continuous.py asserts the 350,354 gap and the "
                 "1725..2047 index range but does NOT assert OPT_SUM_FIXED "
                 "or the slope sum against cell_params; verified here"),
    }
    out["findings"].append(
        "OPT_SUM_FIXED=1,114,876 and the slope sum 6,779,381 are inherited "
        "constants in joint_continuous.py; they are not asserted there "
        "against the per-cell computation.  Both reproduce exactly "
        "(audit_accounting.py check cell_split).")

    # 3. results.json arithmetic
    path = os.path.join(LAB, "joint-continuous", "results.json")
    with open(path) as handle:
        r = json.load(handle)
    L = Fraction(r["exact_lower"]["fixed"]["fixed_units_exact"])
    Up = Fraction(r["exact_upper"]["fixed"]["fixed_units_exact"])
    Uold = Fraction(r["old_finite_R"]["directed_upper_fixed"]["exact"])
    SCALE = jc.SCALE
    for key in ("exact_lower", "exact_upper"):
        si = int(r[key]["fixed"]["scaled_integer"])
        assert Fraction(r[key]["fixed"]["fixed_units_exact"]) == \
            Fraction(si * U, SCALE)
    assert L - Uold == Fraction(
        r["old_finite_R"]["lower_minus_old_upper_fixed"]["exact"])
    assert Up - L == Fraction(
        r["exact_upper"]["upper_minus_lower"]["fixed_units_exact"])

    def red(v):
        return 100 * (OPT_SUM - v) / GAP

    assert red(L) == Fraction(
        r["accounting"]["continuous_reduction_at_most_percent_from_exact_lower"]["exact"])
    assert red(Up) == Fraction(
        r["accounting"]["continuous_reduction_at_least_percent_from_exact_upper"]["exact"])
    assert red(Uold) == Fraction(
        r["accounting"]["old_upper_reduction_percent"]["exact"])
    out["checks"]["results_json_arithmetic"] = {
        "L_fixed": float(L), "U_fixed": float(Up), "U_old_fixed": float(Uold),
        "L_minus_U_old": float(L - Uold), "U_minus_L": float(Up - L),
        "red_L_pct": float(red(L)), "red_U_pct": float(red(Up)),
        "red_U_old_pct": float(red(Uold)),
        "all_match_results_json": True,
    }

    # 4. conditional gap identity (two equivalent forms)
    for name, v in (("U_old", Uold), ("L", L), ("U", Up)):
        form_a = GAP + v - OPT_SUM
        form_b = SLOPE_SUM + v - RHS
        assert form_a == form_b
    out["checks"]["conditional_gap_identity"] = {
        "form_a": "350354 + V - 1114876",
        "form_b": "6779381 + V - 7543903",
        "agree_for": ["U_old", "L", "U"],
        "gap_at_U_old": float(GAP + Uold - OPT_SUM),
        "gap_at_L": float(GAP + L - OPT_SUM),
        "gap_at_U": float(GAP + Up - OPT_SUM),
        "no_double_counting": ("opt cells 1725..2047 and slope cells "
                               "0..1724 are disjoint; each cell counted once"),
    }

    # 5. direction logic
    assert L > Uold                       # refutation premise
    assert red(Up) <= red(L) < red(Uold)  # reduction decreasing in V
    # L <= V_opt <= U  =>  red(U) <= red(V_opt) <= red(L)
    # V_opt >= L > U_old => red(V_opt) <= red(L) < red(U_old)
    out["checks"]["direction_logic"] = {
        "L_gt_U_old": True,
        "red_U_le_red_L_lt_red_U_old": True,
        "readme_chain_holds": ("23.574002419968% <= reduction(V_opt) <= "
                               "24.780390295655% follows from L <= V_opt <= U"),
        "old_figure_not_carryover": ("reduction(U_old)=24.7876% > "
                                     "reduction(L)=24.7804% and V_opt >= L"),
    }

    # 6. lower-pilot feasibility records
    kap = Fraction(r["exact_lower"]["kappa"])
    mass = Fraction(r["exact_lower"]["atom_mass"])
    theta = [Fraction(x) for x in r["exact_lower"]["theta"]]
    p, k, Ll, rr = theta
    q = p / (1 + rr)
    J = p * k - Ll
    assert 0 <= kap <= 1
    assert mass * (1 + q * kap) == J == Fraction(r["exact_lower"]["budget_exact"])
    box = r["box"]
    for c, x in zip(("p", "k", "r", "L"), (p, k, rr, Ll)):
        assert Fraction(box[c][0]) <= x <= Fraction(box[c][1])
    out["checks"]["lower_pilot_feasibility"] = {
        "kappa_in_01": True, "budget_exact": True, "theta_inside_box": True,
        "note": ("L is a feasible point of the continuous replacement "
                 "relaxation, not of the actual problem (kappa_max "
                 "uncertified) - as scoped in the README"),
    }
    out["findings"].append(
        "The upper pilot stopped at the 200-iteration cap, not at a "
        "tolerance; the README scopes this and the partition argument keeps "
        "it a valid global upper (verified by recorded-interval replay in "
        "../joint-continuous/verification.json).")
    out["findings"].append(
        "No arithmetic or direction error found in the conditional "
        "accounting; all README table values reproduce exactly.  The "
        "carry-over of reduction(V_opt) to the actual problem remains "
        "conditional on actual_opt <= V_theta (relaxation direction) and "
        "the inherited lemmas, as the README scopes.")

    outpath = os.path.join(HERE, "audit_results.json")
    with open(outpath, "w") as handle:
        json.dump(out, handle, indent=1)
    print(json.dumps(out, indent=1))
    print("AUDIT COMPLETE - wrote", outpath)


if __name__ == "__main__":
    main()
