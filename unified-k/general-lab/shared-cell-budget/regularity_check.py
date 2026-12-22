#!/usr/bin/env python3
"""Precise check of the regularity constraint g' <= 1 at the leaf.

From BRIDGE: on the startup hole, g = p - P_0, and g' = 1 - Y*f*x <= 1.
The per-cell optimize() uses g_i = min(g*_unc_i, cap_i). If the implied
adjacent-cell slope (g_{i+1}-g_i)/(a_{i+1}-a_i) exceeds 1 anywhere,
the per-cell maximizers are INFEASIBLE under the regularity constraint,
and a joint bound enforcing g' <= 1 would be strictly tighter.

This script computes the exact fixed-point slopes between adjacent
optimize-active cells and checks against 1.
"""
import os
import sys
import json

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "startup-decay-valid"))
from decay_valid import U, LEAF, optimize
from diagnose_cells import cell_params, unrestricted_max


def main():
    N = 2048
    b = LEAF
    cells = [cell_params(b, i, N) for i in range(N)]
    opt_cells = [c for c in cells if c["active"] == "opt"]

    print(f"=== Precise regularity check: g' <= 1 ===")
    print(f"optimize-active cells: {len(opt_cells)}")
    print()

    # For each optimize-active cell, determine the g value that achieve
    # the optimize() result.  There are two cases in optimize():
    #
    # Case A (cap branch): cap < p and derivative-at-cap provably positive.
    #   val = mu(cap, max(0, du(mu(beta,d),d+cap) - dd(lam,p-cap)))
    #   This corresponds to g = cap (the cap is binding).
    #
    # Case B (unrestricted): val = mu(mu(t,t), du(d,p+d)) where
    #   t = max(0, su(mu(beta,p)) - sd(lam)).
    #   This corresponds to the interior maximizer g*.
    #
    # We can detect which case by recomputing both branches.

    def optimize_case(beta, d, p, cap, lam):
        """Return (case, g_used) for the optimize() call.

        case 'cap': the cap branch was taken, g_used = cap
        case 'interior': the unrestricted branch, g_used = g*
        case 'zero': optimize returned 0
        """
        if not d or not cap or mu(beta, p) <= lam:
            return ("zero", 0)
        if cap < p and md(md(sd(beta), d), p - cap) > mu(su(mu(lam, p)), d + cap):
            return ("cap", cap)
        # interior: compute g* from the closed form
        # t = max(0, su(mu(beta,p)) - sd(lam))
        # val = mu(mu(t,t), du(d,p+d))
        # The interior maximizer satisfies f'(g)=0:
        # beta*d^2/(d+g)^2 = lam*p/(p-g)^2
        # We can recover g from val, but easier: compute numerically.
        # Actually, from the code structure, the interior branch is taken
        # when the cap condition fails. The g* is the unrestricted maximizer.
        import math
        beta_f, d_f, p_f, lam_f = beta/U, d/U, p/U, lam/U
        A = math.sqrt(beta_f) * d_f
        B = math.sqrt(lam_f * p_f)
        if A * p_f <= B * d_f:
            return ("zero", 0)
        g_star = (A * p_f - B * d_f) / (A + B)
        return ("interior", g_star)

    # Also need md, sd, su, mu from decay_valid
    from decay_valid import md, sd, su, mu

    results = []
    for c in opt_cells:
        case, g_used = optimize_case(c["beta"], c["d_val"], c["P"], c["cap"], c["lam"])
        results.append({
            "i": c["i"], "a": c["a"], "case": case,
            "g_used": g_used, "cap": c["cap"],
            "g_used_f": g_used / U if case != "interior" else g_used,
        })

    # Count cases
    n_cap = sum(1 for r in results if r["case"] == "cap")
    n_int = sum(1 for r in results if r["case"] == "interior")
    n_zero = sum(1 for r in results if r["case"] == "zero")
    print(f"cap-branch: {n_cap}, interior: {n_int}, zero: {n_zero}")
    print()

    # Now check adjacent slopes in EXACT fixed-point arithmetic.
    # g' <= 1 means (g_{i+1} - g_i) <= (a_{i+1} - a_i) in real units.
    # In fixed-point: (g_{i+1} - g_i) * U <= (a_{i+1} - a_i) * U  (both scaled by U)
    # Actually g and a are both scaled by U, so:
    # (g_{i+1} - g_i) / U <= (a_{i+1} - a_i) / U
    # i.e., g_{i+1} - g_i <= a_{i+1} - a_i  (in fixed-point units)

    print("=== Adjacent-cell slopes (fixed-point exact) ===")
    print(f"{'i':>5} {'case':>8} {'g_i/U':>10} {'g_{i+1}/U':>10} {'dg/U':>10} "
          f"{'da/U':>10} {'slope':>10} {'>1?':>5}")

    violations = []
    max_slope = None
    max_slope_idx = None

    for j in range(len(results) - 1):
        r1, r2 = results[j], results[j+1]
        # Only check consecutive cells (i+1 = i+1)
        if r2["i"] != r1["i"] + 1:
            continue

        g1 = r1["g_used"] if r1["case"] != "interior" else r1["g_used_f"] * U
        g2 = r2["g_used"] if r2["case"] != "interior" else r2["g_used_f"] * U
        a1, a2 = r1["a"], r2["a"]

        dg = g2 - g1
        da = a2 - a1

        if da <= 0:
            continue

        # slope = dg/da. Check if slope > 1, i.e., dg > da.
        slope = dg / da if da != 0 else float("inf")
        violated = dg > da

        if max_slope is None or slope > max_slope:
            max_slope = slope
            max_slope_idx = j

        if violated:
            violations.append({
                "i": r1["i"], "case1": r1["case"], "case2": r2["case"],
                "g1": float(g1/U), "g2": float(g2/U),
                "dg": float(dg/U), "da": float(da/U), "slope": slope,
            })

        # Print sample
        if j < 5 or j > len(results) - 7 or violated or (j % 50 == 0):
            print(f"{r1['i']:>5} {r1['case']:>8} {float(g1/U):>10.6f} "
                  f"{float(g2/U):>10.6f} {float(dg/U):>10.6f} "
                  f"{float(da/U):>10.6f} {slope:>10.4f} "
                  f"{'YES' if violated else 'no':>5}")

    print()
    print(f"Max slope: {max_slope:.6f} at index {max_slope_idx}")
    print(f"Violations (slope > 1): {len(violations)}")

    if violations:
        print("\nFirst 10 violations:")
        for v in violations[:10]:
            print(f"  i={v['i']} {v['case1']}->{v['case2']}: "
                  f"g={v['g1']:.6f}->{v['g2']:.6f}, "
                  f"dg={v['dg']:.6f}, da={v['da']:.6f}, slope={v['slope']:.4f}")

    # Also check: what if we enforce g' <= 1? What's the joint maximum?
    # This is a linear program: maximize sum mult_i * f_i(g_i)
    # subject to g_{i+1} - g_i <= a_{i+1} - a_i, 0 <= g_i <= cap_i.
    # Since f_i is concave in g_i (for the benefit term) minus convex (cost term),
    # this is not a simple LP. But we can check if the per-cell maximizer
    # is feasible.

    print()
    print("=== Feasibility of per-cell maximizer under g' <= 1 ===")
    if len(violations) == 0:
        print("Per-cell maximizer is FEASIBLE: no joint bound from g' <= 1 can help.")
    else:
        print(f"Per-cell maximizer is INFEASIBLE: {len(violations)} violations.")
        print("A joint bound enforcing g' <= 1 could be strictly tighter.")

    # Save results
    out = {
        "n_cap": n_cap, "n_int": n_int, "n_zero": n_zero,
        "max_slope": max_slope,
        "n_violations": len(violations),
        "violations": violations[:50],
    }
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "regularity_check.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=1)
    print(f"\nWrote {path}")


if __name__ == "__main__":
    main()
