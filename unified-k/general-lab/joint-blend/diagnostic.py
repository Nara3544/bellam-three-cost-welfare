#!/usr/bin/env python3
"""Float diagnostic for the fixed-weight slope/common-buyer blend at [30,32].

Construction under test (conditional on the same inherited lemmas as
../joint-continuous): for FIXED per-cell weights w_i in [0,1] chosen before
maximizing the common buyer coordinate kappa,

    actual <= sum_i w_i*S_i + max_kappa sum_i (1-w_i)*C_i(kappa),

where S_i is the inherited per-cell bound mult_i*min(val_opt_i, val_slope_i)
(exact fixed-point ints from shared-cell-budget/diagnose_cells.py) and C_i is
the common-buyer full-box envelope upper of ../joint-continuous (float mirror
of make_envelope/upper_cell_scaled, pointwise in kappa).

Validity sketch (README has the full argument): split each cell's actual
contribution c_i as w_i*c_i + (1-w_i)*c_i; bound the first fraction by the
inherited per-cell bound S_i; bound the second by the weighted common-buyer
relaxation, whose buyer LP duality step is exact with per-cell objective
weights (1-w_i) >= 0.  Weights must be fixed before the kappa maximum because
the weighted LP bound holds only for fixed weights.  Seller penalty stays
inside both S_i and C_i; each cell is counted once (no double-counting).

This script is a FLOAT diagnostic only (never a certificate).  It computes:
  current  - the existing conditional accounting (w=1 on slope cells, 0 on opt)
  allCB    - pure common-buyer over all 2048 cells (w=0 everywhere)
  allInh   - pure inherited (w=1 everywhere) = 7,894,257
  Dstar    - max_kappa sum_i min(S_i, C_i(kappa)): weak-duality lower bound on
             the best fixed-weight blend (min_w max_k >= max_k min_w)
  LPopt    - the actual best fixed-weight blend via linear programming
Writes diagnostic_results.json in this directory only.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(LAB, "startup-decay-valid"))
sys.path.insert(0, os.path.join(LAB, "shared-cell-budget"))
sys.path.insert(0, os.path.join(LAB, "joint-continuous"))

from decay_valid import U, LEAF, integral_test  # noqa: E402
from diagnose_cells import cell_params  # noqa: E402
import joint_continuous as jc  # noqa: E402

N = jc.N
UF = float(U)
RHS = 7543903
GAP = 350354
OPT_SUM = 1114876


def mu_int(x, y):
    """ceil(x*y/U) on nonnegative ints (decay_valid.mu)."""
    return -(-x * y // U)


def inherited_bounds():
    """Exact per-cell inherited bounds (fixed-point ints) for all 2048 cells."""
    S = np.zeros(N)
    S_opt = np.zeros(N)
    S_slope = np.zeros(N)
    is_opt = np.zeros(N, dtype=bool)
    for i in range(N):
        cp = cell_params(LEAF, i, N)
        S[i] = cp["contrib"]
        S_opt[i] = mu_int(cp["mult"], cp["val_opt"])
        S_slope[i] = mu_int(cp["mult"], cp["val_slope"])
        is_opt[i] = cp["active"] == "opt"
    return S, S_opt, S_slope, is_opt


def box_floats():
    box = jc.box_data()
    return {
        "p_lo": float(box["p_lo"]), "p_hi": float(box["p_hi"]),
        "L_lo": float(box["L_lo"]), "L_hi": float(box["L_hi"]),
        "J_hi": float(box["J_hi"]), "q_lo": float(box["q_lo"]),
        "sigma_lo": float(box["sigma_lo"]), "P_hi": float(box["P_hi"]),
        "delta_hi": float(box["delta_hi"]),
    }


def envelopes(bf, nsub):
    """Float mirror of jc.make_envelope over the full box, per subcell."""
    m = N * nsub
    idx = np.arange(m)
    ylo = idx / m
    yhi = (idx + 1) / m
    slo = bf["L_lo"] * ylo
    shi = bf["L_hi"] * yhi
    width_hi = bf["L_hi"] * (yhi - ylo)
    # D interval (mirror of jc.d_interval)
    xlo = slo / bf["p_hi"]
    xhi = shi / bf["p_lo"]
    Elo = np.exp(-xhi)
    Ehi = np.exp(-xlo)
    Alo = np.maximum(0.0, bf["p_lo"] * (1.0 - Ehi))
    Ahi = np.maximum(0.0, np.minimum(shi, bf["p_hi"] * (1.0 - Elo)))
    Nlo = np.maximum(1.0, 1.0 + slo - Ahi)
    Nhi = 1.0 + shi - Alo
    D_lo = Nlo / (1.0 + shi) ** 2
    D_hi = np.minimum(Nhi / (1.0 + slo) ** 2, 1.0 / (1.0 + slo))
    # h interval (mirror of jc.h_interval)
    vlo = np.maximum(0.0, bf["L_lo"] - shi)
    vhi = np.maximum(0.0, bf["L_hi"] - slo)
    h_lo = np.where(vlo > 0, bf["p_hi"] * np.expm1(vlo / bf["p_hi"]), 0.0)
    h_hi = np.where(vhi > 0, bf["p_lo"] * np.expm1(vhi / bf["p_lo"]), 0.0)
    e_lo = np.exp(slo / bf["p_hi"])
    e_hi = np.exp(shi / bf["p_lo"])
    cap_hi = bf["delta_hi"] + shi
    return {
        "m": m, "nsub": nsub, "cell_of": idx // nsub,
        "width_hi": width_hi, "D_lo": D_lo, "D_hi": D_hi,
        "h_lo": h_lo, "h_hi": h_hi, "e_lo": e_lo, "e_hi": e_hi,
        "cap_hi": cap_hi, "slo": slo, "shi": shi,
    }


def phi_upper_vec(T, H, B, P, C):
    """Float mirror of jc.phi_upper regime logic (vectorized)."""
    out = np.zeros_like(T)
    with np.errstate(divide="ignore", invalid="ignore"):
        active = (T > 0) & (H > 0) & (C > 0) & (T * P > B)
        gbar = np.minimum(C, np.where(T > 0, H / np.where(T > 0, T, 1.0), 0.0))
        act2 = active & (gbar > 0)
        Pg = np.where(P - gbar > 0, P - gbar, 1.0)
        deriv = T - B * P / Pg ** 2
        endpoint = act2 & (deriv >= 0)
        val_end = T * gbar - B * gbar / Pg
        out = np.where(endpoint, np.maximum(0.0, val_end), out)
        interior = act2 & ~endpoint
        d = np.sqrt(np.maximum(P * T, 0.0)) - np.sqrt(B)
        val_int = np.where(d > 0, d * d, 0.0)
        out = np.where(interior, val_int, out)
    return out


def C_matrix(bf, env, kappas):
    """Cell-level common-buyer uppers C[i, j] in FIXED units (float)."""
    m = env["m"]
    nk = len(kappas)
    Csub = np.zeros((m, nk))
    for j, k in enumerate(kappas):
        Klo = np.maximum(0.0, 1.0 - env["e_hi"] * (1.0 - k))
        Khi = np.minimum(1.0, np.maximum(0.0, 1.0 - env["e_lo"] * (1.0 - k)))
        omega_lo = 1.0 + bf["q_lo"] * k
        T = bf["J_hi"] * env["D_hi"] * Khi / omega_lo
        H = (bf["J_hi"] * env["D_hi"] * env["h_hi"] * (1.0 - Klo) / omega_lo)
        val = phi_upper_vec(T, H, bf["sigma_lo"], bf["P_hi"], env["cap_hi"])
        Csub[:, j] = env["width_hi"] * val * UF
    C = np.zeros((N, nk))
    np.add.at(C, env["cell_of"], Csub)
    return C


def kappa_grid():
    fine = np.arange(0.0, 0.3000001, 0.001)
    coarse = np.arange(0.32, 1.0000001, 0.02)
    return np.concatenate([fine, coarse])


def pointwise_corner_C(bf, box, kappas, corner):
    """Best-case float variant: pointwise box data at one corner (no envelope
    widening).  NOT a valid certificate (the box must be covered); used only
    to test whether even miraculously tight pointwise common-buyer bounds
    could let a fixed-weight blend close the leaf."""
    p = float(box[corner[0]])
    k_ = float(box[corner[1]])
    L = float(box[corner[2]])
    r = float(box[corner[3]])
    q = p / (1.0 + r)
    J = p * k_ - L
    sigma = bf["sigma_lo"]
    idx = np.arange(N)
    ylo = idx / N
    yhi = (idx + 1) / N
    slo = L * ylo
    shi = L * yhi
    width = L * (yhi - ylo)
    smid = 0.5 * (slo + shi)
    D = (1.0 + smid - p * (-np.expm1(-smid / p))) / (1.0 + smid) ** 2
    h = p * np.expm1((L - smid) / p)
    e = np.exp(smid / p)
    cap = p * r / (1.0 + r) + smid
    C = np.zeros((N, len(kappas)))
    for j, k in enumerate(kappas):
        K = np.maximum(0.0, 1.0 - e * (1.0 - k))
        omega = 1.0 + q * k
        T = J * D * K / omega
        H = J * D * h * (1.0 - K) / omega
        val = phi_upper_vec(T, H, sigma, p, cap)
        C[:, j] = width * val * UF
    return C


def lp_blend(S, C, kappas):
    """min_w max_k [sum w_i S_i + sum (1-w_i) C_i(k)] via LP."""
    from scipy.optimize import linprog
    nk = len(kappas)
    # variables x = (w_0..w_{N-1}, t); minimize t
    # constraint k: sum_i w_i (S_i - C_i(k)) - t <= -sum_i C_i(k)
    A = np.zeros((nk, N + 1))
    A[:, :N] = (S[:, None] - C).T
    A[:, N] = -1.0
    b = -C.sum(axis=0)
    c = np.zeros(N + 1)
    c[N] = 1.0
    bounds = [(0.0, 1.0)] * N + [(0.0, None)]
    res = linprog(c, A_ub=A, b_ub=b, bounds=bounds, method="highs")
    assert res.status == 0, res.message
    w = res.x[:N]
    t = res.x[N]
    # recompute the true max over the grid at these weights
    vals = (w[:, None] * S[:, None] + (1 - w)[:, None] * C).sum(axis=0)
    return w, float(vals.max()), int(vals.argmax()), float(t)


def main():
    ok, total, rhs, _ = integral_test(LEAF, N, mode="exp", early_stop=False)
    assert not ok and total - rhs == GAP and rhs == RHS
    S, S_opt, S_slope, is_opt = inherited_bounds()
    assert int(S.sum()) == total
    assert int(S[is_opt].sum()) == OPT_SUM
    bf = box_floats()
    kappas = kappa_grid()
    print("kappa grid points:", len(kappas), flush=True)

    results = {"baseline": {"total": total, "rhs": rhs, "gap": GAP,
                            "opt_sum": int(S[is_opt].sum()),
                            "slope_sum": int(S[~is_opt].sum())}}

    for nsub in (1, 4, 16):
        env = envelopes(bf, nsub)
        C = C_matrix(bf, env, kappas)
        tag = "nsub=%d" % nsub
        cur = float(S[~is_opt].sum() + C[is_opt].sum(axis=0).max())
        allcb = float(C.sum(axis=0).max())
        allinh = float(S.sum())
        dstar_arr = np.minimum(S[:, None], C).sum(axis=0)
        dstar = float(dstar_arr.max())
        dstar_k = float(kappas[int(dstar_arr.argmax())])
        w, lpval, lpk, lpt = lp_blend(S, C, kappas)
        # weight distribution
        w01 = int(((w > 1e-9) & (w < 1 - 1e-9)).sum())
        w0 = int((w <= 1e-9).sum())
        w1 = int((w >= 1 - 1e-9).sum())
        # blend restricted to task's grouping: slope cells may blend, opt too
        results[tag] = {
            "current_float": cur,
            "all_common_buyer_float": allcb,
            "all_inherited": allinh,
            "Dstar_weak_duality_lower_bound": dstar,
            "Dstar_kappa": dstar_k,
            "LP_optimum": lpval,
            "LP_kappa": float(kappas[lpk]),
            "LP_epigraph_t": lpt,
            "weights_interior": w01, "weights_zero": w0, "weights_one": w1,
            "gap_to_rhs_LP": lpval - RHS,
            "gap_to_rhs_Dstar": dstar - RHS,
            "saved_vs_current_LP": cur - lpval,
        }
        print("[%s] current=%.1f allCB=%.1f Dstar=%.1f (k=%.3f) LP=%.1f (k=%.3f) "
              "w0/w01/w1=%d/%d/%d  LP-rhs=%.1f"
              % (tag, cur, allcb, dstar, dstar_k, lpval, float(kappas[lpk]),
                 w0, w01, w1, lpval - RHS), flush=True)
        if nsub == 16:
            # save the weight vector and per-cell data for follow-up analysis
            results["nsub16_weights"] = [float(x) for x in w]
            results["nsub16_kappa_grid"] = [float(x) for x in kappas]

    # Best-case robustness variant: pointwise box data at each of the 16
    # corners (no envelope widening).  Not a certificate; estimates whether
    # even pointwise-tight common-buyer bounds could close the leaf.
    import itertools
    box = jc.box_data()
    corners = list(itertools.product(("p_lo", "p_hi"), ("k_lo", "k_hi"),
                                     ("L_lo", "L_hi"), ("r_lo", "r_hi")))
    best = None
    for corner in corners:
        Cp = pointwise_corner_C(bf, box, kappas, corner)
        dstar_p = float(np.minimum(S[:, None], Cp).sum(axis=0).max())
        allcb_p = float(Cp.sum(axis=0).max())
        if best is None or dstar_p < best[1]:
            best = (corner, dstar_p, allcb_p)
        results.setdefault("pointwise_corners", {})["/".join(corner)] = {
            "Dstar": dstar_p, "all_common_buyer": allcb_p}
    results["pointwise_best_case"] = {
        "corner": "/".join(best[0]), "Dstar": best[1],
        "all_common_buyer": best[2],
        "note": "float best case over corners; not a certificate",
    }
    print("[pointwise best case] corner=%s Dstar=%.1f allCB=%.1f  Dstar-rhs=%.1f"
          % ("/".join(best[0]), best[1], best[2], best[1] - RHS), flush=True)

    out = os.path.join(HERE, "diagnostic_results.json")
    with open(out, "w") as handle:
        json.dump(results, handle, indent=1)
    print("wrote", out)


if __name__ == "__main__":
    main()
