#!/usr/bin/env python3
"""Directed impossibility bound for the fixed-weight slope/common-buyer blend.

Claim proved here (exact rational arithmetic, conditional on the same
inherited lemmas as ../joint-continuous): for EVERY fixed weight vector
w in [0,1]^2048 and EVERY kappa partition, the blended bound

    B(w) = sum_i w_i*S_i + max_kappa sum_i (1-w_i)*C_i(kappa)

satisfies B(w) >= LB > rhs, where S_i is the inherited per-cell bound and
C_i the joint-continuous full-box common-buyer envelope upper.  Hence no
fixed-weight blend of these two bound families closes the [30,32] leaf.

Proof chain (README has the full argument):
  B(w) >= sum_i [w_i*S_i + (1-w_i)*C_i(k0)]        (max over kappa >= value at k0)
        >= sum_i min(S_i, C_i(k0))                  (convex combination >= min)
        >= sum_i min(S_i, Clo_i(k0)) = LB           (Clo <= C directed down)
where Clo_i(k0) is a directed-DOWN evaluation of the same envelope formula
(value at a feasible gap g0 with the penalty rounded up), so Clo_i(k0) <=
C_i(k0) for every certificate refinement that uses seller coefficient
<= sigma_lo.

Writes impossibility_results.json in this directory only.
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

from decay_valid import U, LEAF  # noqa: E402
from diagnose_cells import cell_params  # noqa: E402
import joint_continuous as jc  # noqa: E402

N = jc.N
SCALE = jc.SCALE
RHS = 7543903
ZERO = Fraction(0)


def inherited_S():
    S = []
    for i in range(N):
        cp = cell_params(LEAF, i, N)
        S.append(cp["contrib"])
    return S


def float_argmax_g(T, H, B, P, C):
    """Float argmax of min(T*g,H)-B*g/(P-g) on [0,C] (regime mirror)."""
    if T <= 0 or H <= 0 or C <= 0 or T * P <= B:
        return 0.0
    gbar = min(C, H / T)
    if gbar <= 0:
        return 0.0
    if T - B * P / (P - gbar) ** 2 >= 0:
        return gbar
    gstat = P - (B * P / T) ** 0.5
    return min(gbar, max(0.0, gstat))


def lower_cell_scaled(box, env, k0):
    """Directed-DOWN lower bound on the envelope upper upper_cell_scaled.

    Evaluates the same envelope objective min(T*g,H)-sigma_lo*g/(P_hi-g) at
    one feasible gap g0 (float argmax rounded down, clamped to [0,cap_hi]),
    with the buyer part exact and the penalty exact, then floors the product
    with width_hi at scale 2^60.  Since phi_upper is the max over feasible g,
    the value at any feasible g0 lower-bounds it.
    """
    Klo, Khi = jc.K_interval(env, k0, k0)
    omega_lo = 1 + box["q_lo"] * k0
    T = box["J_hi"] * env["D_hi"] * Khi / omega_lo
    H = (box["J_hi"] * env["D_hi"] * env["h_hi"] * (1 - Klo) / omega_lo)
    B = box["sigma_lo"]
    P = box["P_hi"]
    C = env["cap_hi"]
    Tf, Hf, Bf, Pf, Cf = map(float, (T, H, B, P, C))
    g_star = float_argmax_g(Tf, Hf, Bf, Pf, Cf)
    g_int = min(max(0, int(g_star * SCALE)), jc.floor_scaled(C))
    g0 = Fraction(g_int, SCALE)
    assert 0 <= g0 <= C < P
    buyer = min(T * g0, H)
    penalty = B * g0 / (P - g0) if g0 else ZERO
    value = env["width_hi"] * (buyer - penalty)
    if value <= 0:
        return 0
    return jc.floor_scaled(value)


def lower_bound_at(box, S, k0, nsub):
    """Exact directed lower bound LB on the best fixed-weight blend at k0."""
    total = ZERO
    n_cb_below = 0
    slope_part = ZERO
    opt_part = ZERO
    for i in range(N):
        cell_lower = 0
        for j in range(nsub):
            ylo = Fraction(i * nsub + j, N * nsub)
            yhi = Fraction(i * nsub + j + 1, N * nsub)
            env = jc.make_envelope(box, ylo, yhi)
            cell_lower += lower_cell_scaled(box, env, k0)
        c_lo_fixed = Fraction(cell_lower * U, SCALE)
        s_i = Fraction(S[i])
        m = min(s_i, c_lo_fixed)
        if c_lo_fixed < s_i:
            n_cb_below += 1
        total += m
        if i < 1725:
            slope_part += m
        else:
            opt_part += m
    return {
        "k0": str(k0), "nsub": nsub,
        "LB_fixed_exact": str(total),
        "LB_fixed_floor": total.numerator // total.denominator,
        "LB_minus_rhs": (total - RHS).numerator // (total - RHS).denominator
        if total > RHS else None,
        "slope_part_floor": slope_part.numerator // slope_part.denominator,
        "opt_part_floor": opt_part.numerator // opt_part.denominator,
        "cells_with_Clo_below_S": n_cb_below,
    }


def check_lower_le_upper(box, k0, nsub):
    """Verify Clo_i(k0) <= C_i(k0) (exact envelope upper) for every cell."""
    worst = None
    for i in range(N):
        lo = 0
        hi = 0
        for j in range(nsub):
            ylo = Fraction(i * nsub + j, N * nsub)
            yhi = Fraction(i * nsub + j + 1, N * nsub)
            env = jc.make_envelope(box, ylo, yhi)
            lo += lower_cell_scaled(box, env, k0)
            hi += jc.upper_cell_scaled(box, env, k0, k0)
        if lo > hi:
            return False, (i, lo, hi)
        if worst is None or (hi - lo) < worst[0]:
            worst = (hi - lo, i)
    return True, worst


def main():
    box = jc.box_data()
    S = inherited_S()
    assert sum(S) == 7894257
    assert sum(S[1725:]) == 1114876 and sum(S[:1725]) == 6779381

    candidates = [Fraction(x, 1000) for x in (160, 162, 164, 165, 166, 168, 170)]
    results = {"rhs": RHS, "candidates_nsub1": []}
    best = None
    for k0 in candidates:
        r = lower_bound_at(box, S, k0, 1)
        results["candidates_nsub1"].append(r)
        print("k0=%s nsub=1 LB_floor=%d (LB-rhs=%s) slope=%d opt=%d cb<S:%d"
              % (k0, r["LB_fixed_floor"], r["LB_minus_rhs"],
                 r["slope_part_floor"], r["opt_part_floor"],
                 r["cells_with_Clo_below_S"]), flush=True)
        if best is None or r["LB_fixed_floor"] > best["LB_fixed_floor"]:
            best = r
    k0_best = Fraction(best["k0"])
    results["best_nsub1"] = best

    # refinement check at the best k0
    r4 = lower_bound_at(box, S, k0_best, 4)
    results["best_k0_nsub4"] = r4
    print("k0=%s nsub=4 LB_floor=%d (LB-rhs=%s)"
          % (k0_best, r4["LB_fixed_floor"], r4["LB_minus_rhs"]), flush=True)
    r16 = lower_bound_at(box, S, k0_best, 16)
    results["best_k0_nsub16"] = r16
    print("k0=%s nsub=16 LB_floor=%d (LB-rhs=%s)"
          % (k0_best, r16["LB_fixed_floor"], r16["LB_minus_rhs"]), flush=True)

    # directedness check: Clo <= C certificate upper for every cell
    ok1, info1 = check_lower_le_upper(box, k0_best, 1)
    ok4, info4 = check_lower_le_upper(box, k0_best, 4)
    results["lower_le_upper_check"] = {
        "nsub1_passed": ok1, "nsub1_tightest_gap": info1,
        "nsub4_passed": ok4, "nsub4_tightest_gap": info4,
    }
    print("Clo<=C checks: nsub=1 %s %s; nsub=4 %s %s"
          % (ok1, info1, ok4, info4), flush=True)
    assert ok1 and ok4

    lb = best["LB_fixed_floor"]
    results["verdict"] = {
        "LB_fixed_floor": lb,
        "rhs": RHS,
        "LB_minus_rhs": lb - RHS,
        "no_fixed_weight_blend_closes_leaf": bool(lb > RHS),
        "scope": ("envelope family of ../joint-continuous at the tested "
                  "refinements, seller coefficient <= sigma_lo=lm/U, "
                  "conditional on inherited lemmas"),
    }
    print("VERDICT: LB=%d rhs=%d shortfall=%d no_blend_closes=%s"
          % (lb, RHS, lb - RHS, lb > RHS), flush=True)

    out = os.path.join(HERE, "impossibility_results.json")
    with open(out, "w") as handle:
        json.dump(results, handle, indent=1)
    print("wrote", out)


if __name__ == "__main__":
    main()
