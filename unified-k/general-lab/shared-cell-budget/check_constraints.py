#!/usr/bin/env python3
"""Check candidate shared constraints against per-cell optimize() maximizers.

The per-cell optimize() solves max_g [A*g/(d+g) - B*g/(p-g)] s.t. 0<=g<=cap.
A joint dual bound would couple cells via a shared constraint. This script:
1. Extracts the per-cell maximizer g*_i for every optimize-active cell
2. Tests candidate shared constraints (moment budget, integral of g, etc.)
3. Checks if any candidate is VIOLATED by the per-cell maximizers
   (if violated -> joint bound could help; if satisfied -> obstruction)
4. Tests whether g* values are compatible with BRIDGE regularity (g' <= 1)
"""
import os
import sys
import math
import json

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "startup-decay-valid"))
from decay_valid import (U, LEAF, up, md, mu, dd, du, cu, sd, su, el, phi,
                         logone, optimize, exp_factor_lo)
from diagnose_cells import cell_params, unrestricted_max


def main():
    N = 2048
    b = LEAF
    p_f = b["P"] / U  # upper p
    L_f = b["L"] / U
    l_f = b["l"] / U
    k_f = b["k"] / U
    r_f = b["r"] / U
    R_f = b["R"] / U

    # Collect all cells
    cells = [cell_params(b, i, N) for i in range(N)]
    opt_cells = [c for c in cells if c["active"] == "opt"]
    slope_cells = [c for c in cells if c["active"] == "slope"]

    print(f"optimize-active: {len(opt_cells)}, slope-active: {len(slope_cells)}")
    print(f"p={p_f:.6f} L={L_f:.6f} l={l_f:.6f} k={k_f:.6f} r={r_f:.6f} R={R_f:.6f}")
    print()

    # For each optimize-active cell, compute the actual g used (capped or unrestricted)
    # and the unrestricted maximizer
    g_data = []
    for c in opt_cells:
        g_unc, f_unc = unrestricted_max(c["beta"], c["d_val"], c["P"], c["lam"])
        cap_f = c["cap"] / U
        # The actual g used by optimize(): if cap-limited, g=cap; else g=g_unc
        # But optimize() returns a VALUE, not g. We need to infer g from the value.
        # For cap-limited: val = cap * max(0, beta*d/(d+cap) - lam/(P-cap))
        # For unrestricted: val = d/(P+d) * (sqrt(beta*P)-sqrt(lam))^2
        g_used = min(g_unc, cap_f)
        g_data.append({
            "i": c["i"], "a": c["a"] / U, "g_unc": g_unc, "g_used": g_used,
            "cap": cap_f, "lam": c["lam"] / U, "d": c["d_val"] / U,
            "beta": c["beta"] / U, "P": c["P"] / U,
            "val_opt": c["val_opt"] / U, "mult": c["mult"] / U,
            "capped": g_unc > cap_f,
        })

    ds = l_f / N  # cell width in s

    # === Candidate shared constraints ===
    print("=== Candidate shared constraints ===")

    # 1. Moment budget: integral of g/(p-g) ds
    moment = sum(g["g_used"] / (p_f - g["g_used"]) * ds for g in g_data
                  if g["g_used"] < p_f)
    # BRIDGE eq(9): Delta >= e^k * [r + (1+1/q) * integral]
    # => integral <= (Delta * e^{-k} - r) / (1 + 1/q)
    # Delta <= A_+ = 4.05 (domain), q = p/(1+r)
    q_f = p_f / (1 + r_f)
    e_k = math.exp(k_f)
    A_plus = 4.05
    moment_budget = (A_plus * math.exp(-k_f) - r_f) / (1 + 1/q_f)
    print(f"1. Moment ∫g/(p-g)ds: used={moment:.6f}, budget={moment_budget:.6f}, "
          f"ratio={moment/moment_budget:.6f} {'VIOLATED' if moment > moment_budget else 'OK'}")

    # 1b. What Delta would be needed to accommodate the used moment?
    delta_needed = e_k * (r_f + (1 + 1/q_f) * moment)
    print(f"   Delta needed for used moment: {delta_needed:.6f} (Delta <= {A_plus})")

    # 2. Integral of g ds (total "gap area")
    int_g = sum(g["g_used"] * ds for g in g_data)
    # Is there a BRIDGE constraint on ∫g ds? 
    # From g <= p-q+s: ∫g ds <= ∫(p-q+s) ds = (p-q)*L + L^2/2
    del_f = p_f * R_f / (1 + R_f)  # upper bound on p-q
    int_g_budget = del_f * L_f + L_f**2 / 2
    print(f"2. ∫g ds: used={int_g:.6f}, budget=(p-q)L+L^2/2={int_g_budget:.6f}, "
          f"ratio={int_g/int_g_budget:.6f} {'VIOLATED' if int_g > int_g_budget else 'OK'}")

    # 3. Integral of g/(d+g) ds (the "benefit" shape)
    # No direct BRIDGE constraint, but check magnitude
    int_benefit = sum(g["g_used"] / (g["d"] + g["g_used"]) * ds for g in g_data)
    print(f"3. ∫g/(d+g) ds: used={int_benefit:.6f} (no direct budget)")

    # 4. Max g used vs p (must have g < p)
    max_g = max(g["g_used"] for g in g_data)
    print(f"4. max g used: {max_g:.6f} < p={p_f:.6f}: {'OK' if max_g < p_f else 'VIOLATED'}")

    # 5. Regularity: g' <= 1 (from g = p - P_0, P_0' >= -1)
    # Check adjacent-cell slopes
    print("5. Regularity g' <= 1 (adjacent optimize-active cells):")
    max_slope = -float("inf")
    min_slope = float("inf")
    for j in range(len(g_data) - 1):
        da = g_data[j+1]["a"] - g_data[j]["a"]
        if da > 0:
            slope = (g_data[j+1]["g_used"] - g_data[j]["g_used"]) / da
            max_slope = max(max_slope, slope)
            min_slope = min(min_slope, slope)
    print(f"   max g' = {max_slope:.2f} (must be <= 1): "
          f"{'VIOLATED' if max_slope > 1 else 'OK'}")
    print(f"   min g' = {min_slope:.2f} (no lower bound)")

    # 5b. Also check: g* (uncapped) slopes
    max_slope_unc = -float("inf")
    for j in range(len(g_data) - 1):
        da = g_data[j+1]["a"] - g_data[j]["a"]
        if da > 0:
            slope = (g_data[j+1]["g_unc"] - g_data[j]["g_unc"]) / da
            max_slope_unc = max(max_slope_unc, slope)
    print(f"   max g*' (uncapped) = {max_slope_unc:.2f}: "
          f"{'VIOLATED' if max_slope_unc > 1 else 'OK'}")

    # 6. The cap constraint itself: g <= del + s
    # Check if any g_used exceeds its cap (shouldn't, by construction)
    cap_violations = sum(1 for g in g_data if g["g_used"] > g["cap"] + 1e-12)
    print(f"6. Cap violations: {cap_violations} (must be 0)")

    # 7. Buyer measure coupling: Z_a <= beta_a (BRIDGE §3)
    # Z_a = ∫ K(a,u) dQ(u). On the hole, K(1+s,u) = 1-exp(s/p)(1-K(1,u)).
    # The inner max over K gives K* = h/(g+h). 
    # Check if K* * Q((a,t]) <= beta_a is violated.
    # But we don't have Q or h directly. Skip for now.
    print("7. Buyer measure Z_a <= beta_a: not directly checkable from box coords")

    # === Summary ===
    print()
    print("=== Summary ===")
    print(f"Optimize-active cells: {len(opt_cells)}/{N}")
    print(f"  Cap-limited: {sum(1 for g in g_data if g['capped'])}")
    print(f"  Unrestricted: {sum(1 for g in g_data if not g['capped'])}")
    print(f"  Contribution to sum: {sum(c['contrib'] for c in opt_cells)}")
    print(f"  Total sum: {sum(c['contrib'] for c in cells)}")
    print(f"  Gap: {sum(c['contrib'] for c in cells) - 7543903}")

    # Key question: can a joint bound reduce the optimize-active contribution?
    # The per-cell sum for optimize-active cells:
    per_cell_sum = sum(c["contrib"] for c in opt_cells)
    print(f"\nPer-cell optimize sum: {per_cell_sum}")
    print(f"As fraction of total: {per_cell_sum/sum(c['contrib'] for c in cells):.4f}")
    print(f"As fraction of gap: {per_cell_sum/350354:.4f}")

    # If we could ZERO OUT all optimize-active contributions (impossible lower bound):
    print(f"\nIf optimize-active contrib were 0: gap would be "
          f"{sum(c['contrib'] for c in cells) - per_cell_sum - 7543903}")

    # Save data
    out = {
        "moment_used": moment,
        "moment_budget": moment_budget,
        "int_g_used": int_g,
        "int_g_budget": int_g_budget,
        "max_g": max_g,
        "max_slope": max_slope,
        "min_slope": min_slope,
        "n_opt": len(opt_cells),
        "n_capped": sum(1 for g in g_data if g["capped"]),
        "per_cell_opt_sum": per_cell_sum,
        "g_data": g_data,
    }
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "constraint_check.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=1)
    print(f"\nWrote {path}")


if __name__ == "__main__":
    main()
