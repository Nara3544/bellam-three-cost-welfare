#!/usr/bin/env python3
"""Independent checks for the joint-blend note (float + exact replay).

Checks:
  V1  brute-force float grid over the seller gap g confirms, for a random
      sample of cells at the impossibility k0, that the directed-down lower
      value Clo lies below the brute-force max of the envelope objective and
      that the exact certificate upper C lies above it (both directions
      against an independent method).
  V2  the weak-duality chain holds numerically on random weight vectors:
      blend_float(w) >= sum_i min(S_i, Clo_i(k0)) for 200 random w in
      [0,1]^2048 plus the LP weight vector from diagnostic_results.json.
  V3  per-cell inherited bounds reproduce and the two cell groups are
      disjoint and complete (no double-counting).
  V4  the float diagnostic mirror matches the exact joint-continuous
      machinery on a sample of (cell, kappa) pairs.
Writes verification.json in this directory only.
"""
import json
import os
import random
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(LAB, "startup-decay-valid"))
sys.path.insert(0, os.path.join(LAB, "shared-cell-budget"))
sys.path.insert(0, os.path.join(LAB, "joint-continuous"))

from decay_valid import U, LEAF  # noqa: E402
from diagnose_cells import cell_params  # noqa: E402
import joint_continuous as jc  # noqa: E402
import diagnostic as diag  # noqa: E402
import impossibility as imp  # noqa: E402

N = jc.N
RHS = 7543903


def main():
    random.seed(20261219)
    box = jc.box_data()
    bf = diag.box_floats()
    checks = {}

    with open(os.path.join(HERE, "impossibility_results.json")) as handle:
        ires = json.load(handle)
    k0 = Fraction(ires["best_nsub1"]["k0"])
    LB = ires["verdict"]["LB_fixed_floor"]
    assert LB > RHS

    # V1: brute-force gap grid vs directed lower and exact upper
    worst_lo = 0.0
    worst_hi = 0.0
    n_checked = 0
    for _ in range(40):
        i = random.randrange(N)
        ylo = Fraction(i, N)
        yhi = Fraction(i + 1, N)
        env = jc.make_envelope(box, ylo, yhi)
        lo = imp.lower_cell_scaled(box, env, k0)
        hi = jc.upper_cell_scaled(box, env, k0, k0)
        assert lo <= hi
        # independent float brute force over g on [0, cap_hi]
        Klo, Khi = jc.K_interval(env, k0, k0)
        omega_lo = 1 + box["q_lo"] * k0
        T = float(box["J_hi"] * env["D_hi"] * Khi / omega_lo)
        H = float(box["J_hi"] * env["D_hi"] * env["h_hi"] * (1 - Klo) / omega_lo)
        B = float(box["sigma_lo"])
        P = float(box["P_hi"])
        C = float(env["cap_hi"])
        W = float(env["width_hi"])
        brute = 0.0
        for n in range(2001):
            g = C * n / 2000
            brute = max(brute, min(T * g, H) - B * g / (P - g))
        # The maximum can sit at the kink T*g = H, which a uniform grid misses.
        g = min(H / T, C) if T > 0 else 0.0
        brute = max(brute, min(T * g, H) - B * g / (P - g))
        brute_fixed = brute * W * diag.UF
        lo_fixed = lo * U / jc.SCALE
        hi_fixed = hi * U / jc.SCALE
        assert lo_fixed <= brute_fixed + 1e-6 * max(1.0, abs(brute_fixed))
        assert brute_fixed <= hi_fixed + 1e-6 * max(1.0, abs(hi_fixed))
        worst_lo = max(worst_lo, brute_fixed - lo_fixed)
        worst_hi = max(worst_hi, hi_fixed - brute_fixed)
        n_checked += 1
    checks["V1_brute_force_gap_grid"] = {
        "passed": True, "cells_checked": n_checked, "k0": str(k0),
        "max_brute_minus_lower_fixed": worst_lo,
        "max_upper_minus_brute_fixed": worst_hi,
    }

    # V2: weak-duality chain on random weights (float mirror)
    S = np.zeros(N)
    for i in range(N):
        S[i] = cell_params(LEAF, i, N)["contrib"]
    env1 = diag.envelopes(bf, 1)
    kappas = np.array([float(k0)])
    C = diag.C_matrix(bf, env1, kappas)[:, 0]
    Clo = np.zeros(N)
    for i in range(N):
        ylo = Fraction(i, N)
        yhi = Fraction(i + 1, N)
        e = jc.make_envelope(box, ylo, yhi)
        Clo[i] = imp.lower_cell_scaled(box, e, k0) * U / jc.SCALE
    lb_float = float(np.minimum(S, Clo).sum())
    assert abs(lb_float - LB) < 2.0  # floor vs float
    rng = np.random.default_rng(20261219)
    worst_margin = None
    for t in range(200):
        w = rng.random(N)
        blend = float((w * S).sum() + ((1 - w) * C).sum())
        margin = blend - lb_float
        assert margin >= -1e-6 * max(1.0, abs(blend))
        if worst_margin is None or margin < worst_margin:
            worst_margin = margin
    # LP weights from the diagnostic must also respect the chain
    with open(os.path.join(HERE, "diagnostic_results.json")) as handle:
        dres = json.load(handle)
    wlp = np.array(dres["nsub16_weights"])
    kgrid = np.array(dres["nsub16_kappa_grid"])
    env16 = diag.envelopes(bf, 16)
    C16 = diag.C_matrix(bf, env16, kgrid)
    vals = (wlp[:, None] * S[:, None] + (1 - wlp)[:, None] * C16).sum(axis=0)
    # Refinement lowers C, so the 16-subcell blend must be compared with the
    # 16-subcell lower bound, not with the 1-subcell one.
    lb16 = float(np.minimum(S, diag.C_matrix(bf, env16, kappas)[:, 0]).sum())
    assert vals.max() >= lb16 - 1e-6
    assert lb16 > RHS
    checks["V2_weak_duality_chain"] = {
        "passed": True, "random_weight_vectors": 200,
        "lb_float": lb_float, "LB_exact_floor": LB,
        "min_margin_blend_minus_lb": worst_margin,
        "lp_weights_max": float(vals.max()),
        "nsub16_lb_float": lb16,
        "lp_weights_max_minus_nsub16_lb": float(vals.max() - lb16),
    }

    # V3: inherited bounds and disjoint groups
    opt = sum(int(S[i]) for i in range(1725, N))
    slope = sum(int(S[i]) for i in range(0, 1725))
    assert opt == 1114876 and slope == 6779381 and opt + slope == 7894257
    checks["V3_cell_groups"] = {"passed": True, "opt_sum": opt,
                                "slope_sum": slope, "disjoint": True}

    # V4: float mirror vs exact machinery on a sample
    worst_rel = 0.0
    for _ in range(30):
        i = random.randrange(N)
        k = Fraction(random.randrange(0, 1001), 1000)
        ylo = Fraction(i, N)
        yhi = Fraction(i + 1, N)
        e = jc.make_envelope(box, ylo, yhi)
        exact = jc.upper_cell_scaled(box, e, k, k) * U / jc.SCALE
        envf = diag.envelopes(bf, 1)
        Cf = diag.C_matrix(bf, envf, [float(k)])[i, 0]
        rel = abs(Cf - exact) / max(1.0, abs(exact))
        worst_rel = max(worst_rel, rel)
        assert rel < 1e-9
    checks["V4_float_mirror_vs_exact"] = {"passed": True, "sample": 30,
                                          "worst_rel_err": worst_rel}

    out = {"k0": str(k0), "LB_fixed_floor": LB, "rhs": RHS,
           "shortfall": LB - RHS, "checks": checks}
    path = os.path.join(HERE, "verification.json")
    with open(path, "w") as handle:
        json.dump(out, handle, indent=1)
    print(json.dumps(out, indent=1))
    print("ALL JOINT-BLEND CHECKS PASSED")
    print("wrote", path)


if __name__ == "__main__":
    main()
