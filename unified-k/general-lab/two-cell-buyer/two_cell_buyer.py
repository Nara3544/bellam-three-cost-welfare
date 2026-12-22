#!/usr/bin/env python3
"""Two-cell buyer-measure LP at the [30,32] seam leaf — exact BRIDGE §5 analysis.

Audits shared-cell-budget/README.md under its scope correction: seller-g
compatibility and a slack scalar moment budget do NOT establish that one
buyer measure achieves all pointwise LP optima.  This script derives the
exact equality conditions from BRIDGE §5 for two distinct optimize-active
cells and quantifies the rigorous joint loss via a two-cell dual.

Framework (derived from BRIDGE.md §5, see README.md for the derivation):
  Buyer u is summarized by kappa = K(1,u) in [0,1] (level-1 kernel value).
  A buyer measure Q pushes forward to a measure nu on [0,1]; BRIDGE's
  budget  b + q*Integral K(1,u) dQ <= J  becomes  Integral (1+q*kappa) dnu <= J.
  Cell at s (z = 1+s) with seller gap g and h = h(s) = p(e^{(L-s)/p}-1):
    K_s(kappa) = (1 - e^{s/p}(1-kappa))_+     (kernel identity, truncated
                                                 below activation kappa_act)
    f(kappa)   = min(g*K_s(kappa), h*(1-K_s(kappa)))   (eq 6 deficit bound)
    w(kappa)   = 1 + q*kappa
  Per-cell LP:   sup_nu Integral f dnu  s.t. Integral w dnu <= J
               = J * rho,  rho = max_kappa f/w, attained uniquely at
                 kappa* = 1 - e^{-s/p}(1-K*),  K* = h/(g+h)
               closed form: rho(g) = g*h/(A*g + (1+q)*h), A = 1+q(1-e^{-s/p}).
  BRIDGE eq-7 dual value:  M = h*g/(g+(1+q)*h)  (uses K_s <= kappa, i.e. A=1);
  rho < M strictly for s > 0 (per-cell conversion slack, "Gap A").
  Two cells i<j: a common buyer optimizer (one nu attaining both J*rho_i and
  J*rho_j) exists IFF kappa*_i = kappa*_j, equivalently
      e^{(s_j-s_i)/p} = [g_j/(g_j+h_j)] / [g_i/(g_i+h_i)].
  Joint LP:  sup_nu Integral (f_i+f_j) dnu = J * rho_ij, with rho_ij =
  max over the breakpoints {0, kappa_act_i, kappa_act_j, kappa*_i, kappa*_j, 1}
  of (f_i+f_j)/w  (each piece is Mobius, hence monotone; max at endpoints).
  Joint loss ("Gap B") = J*(rho_i + rho_j - rho_ij) >= 0, = 0 iff the
  equality condition holds.

Reads decay_valid.py and diagnose_cells.py read-only from sibling
directories.  Writes only into this directory.  No git operations.
"""
import os
import sys
import json
from fractions import Fraction
from decimal import Decimal, getcontext

getcontext().prec = 60

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(LAB, "startup-decay-valid"))
sys.path.insert(0, os.path.join(LAB, "shared-cell-budget"))

from decay_valid import U, LEAF, cu  # noqa: E402
from diagnose_cells import cell_params  # noqa: E402

N = 2048
GAP_FIXED = 350354          # exp-mode full-sum gap at the leaf (fixed units)
OPT_SUM_FIXED = 1114876     # optimize-active contribution (fixed units)


def D(fr):
    """Fraction -> Decimal."""
    return Decimal(fr.numerator) / Decimal(fr.denominator)


def leaf_params():
    """Reported leaf point: box midpoints for p,k,L; r = 0 (pinned).

    Returns exact Fractions in real units.
    """
    p = Fraction(LEAF["p"] + LEAF["P"], 2 * U)
    k = Fraction(LEAF["k"] + LEAF["K"], 2 * U)
    L = Fraction(LEAF["l"] + LEAF["L"], 2 * U)
    r = Fraction(0)                      # reported leaf: r = 0 pinned
    q = p / (1 + r)                      # = p
    J = p * k - L
    return p, k, L, r, q, J


def g_star_decimal(beta_i, d_i, P_i, lam_i):
    """Unrestricted maximizer of beta*d*g/(d+g) - lam*g/(P-g) (Decimal).

    f'(g) = 0  <=>  sqrt(beta)*d/(d+g) = sqrt(lam*P)/(P-g)
    g* = (A*P - B*d)/(A+B),  A = sqrt(beta)*d, B = sqrt(lam*P)  (real units).
    Replicates diagnose_cells.unrestricted_max in high precision from the
    exact fixed-point integers.
    """
    beta = Decimal(beta_i) / U
    d = Decimal(d_i) / U
    P = Decimal(P_i) / U
    lam = Decimal(lam_i) / U
    if d == 0 or beta * P <= lam:
        return Decimal(0)
    A = beta.sqrt() * d
    B = (lam * P).sqrt()
    if A * P <= B * d:
        return Decimal(0)
    return (A * P - B * d) / (A + B)


def extract_cells():
    """All optimize-active cells with BRIDGE-level parameters (Decimal)."""
    p, k, L, r, q, J = leaf_params()
    pD, LD, qD, JD = D(p), D(L), D(q), D(J)
    b = LEAF
    cells = []
    for i in range(N):
        cp = cell_params(b, i, N)
        if cp["active"] != "opt":
            continue
        # cell representative s: the code's cap midpoint (exact fixed-point)
        s = Fraction(cu(b["L"] * (2 * i + 1), 2 * N), U)
        sD = D(s)
        # seller gap: README's compatible choice g_used = min(g*_unc, cap)
        g_unc = g_star_decimal(cp["beta"], cp["d_val"], cp["P"], cp["lam"])
        capD = Decimal(cp["cap"]) / U
        if g_unc >= capD:
            gD, regime, g_exact = capD, "cap", Fraction(cp["cap"], U)
        else:
            gD, regime, g_exact = g_unc, "interior", None
        # BRIDGE h(s) = p (e^{(L-s)/p} - 1)
        hD = pD * (((LD - sD) / pD).exp() - 1)
        e_ms = (-sD / pD).exp()          # e^{-s/p}
        e_ps = (sD / pD).exp()           # e^{s/p}
        Kstar = hD / (gD + hD)
        kappa_star = 1 - e_ms * (1 - Kstar)
        kappa_act = 1 - e_ms
        A_coef = 1 + qD * (1 - e_ms)
        rho = gD * hD / (A_coef * gD + (1 + qD) * hD)
        M = hD * gD / (gD + (1 + qD) * hD)
        # BRIDGE eq (8) projected density D(1+s)
        Ddens = (1 + sD - pD * (1 - e_ms)) / (1 + sD) ** 2
        cells.append({
            "i": i, "s": sD, "s_frac": s, "g": gD, "g_frac": g_exact,
            "h": hD, "regime": regime, "cap": capD, "g_unc": g_unc,
            "e_ms": e_ms, "e_ps": e_ps, "Kstar": Kstar,
            "kappa_star": kappa_star, "kappa_act": kappa_act,
            "A_coef": A_coef, "rho": rho, "M": M, "Ddens": Ddens,
            "lam": Decimal(cp["lam"]) / U, "d_val": Decimal(cp["d_val"]) / U,
            "beta": Decimal(cp["beta"]) / U, "P": Decimal(cp["P"]) / U,
            "val_opt": Decimal(cp["val_opt"]) / U,
            "mult": Decimal(cp["mult"]) / U,
        })
    return cells, (pD, D(k), LD, D(r), qD, JD)


def f_cell(c, kappa, qD):
    """f(kappa) for one cell (Decimal): eq-6 deficit bound density."""
    K = 1 - c["e_ps"] * (1 - kappa)
    if K <= 0:
        return Decimal(0)
    if K >= 1:
        K = Decimal(1)
    return min(c["g"] * K, c["h"] * (1 - K))


def R_cell(c, kappa, qD):
    """Per-cell ratio f/w."""
    return f_cell(c, kappa, qD) / (1 + qD * kappa)


def breakpoints(c1, c2):
    return sorted(set([Decimal(0), Decimal(1), c1["kappa_act"],
                       c2["kappa_act"], c1["kappa_star"], c2["kappa_star"]]))


def two_cell_analysis(c1, c2, qD, JD, pD, LD):
    """Full exact two-cell analysis for the ordered pair (s_i < s_j)."""
    if c1["s"] > c2["s"]:
        c1, c2 = c2, c1
    bps = breakpoints(c1, c2)
    vals = []
    for k in bps:
        v = (f_cell(c1, k, qD) + f_cell(c2, k, qD)) / (1 + qD * k)
        vals.append((k, v))
    argmax, rho_ij = max(vals, key=lambda t: t[1])
    rho_i, rho_j = c1["rho"], c2["rho"]
    M_i, M_j = c1["M"], c2["M"]
    loss = rho_i + rho_j - rho_ij
    # eq-12-weighted variant: per-cell buyer values scaled by w_c = ds*D_c
    # vs the weighted joint dual (same equality condition; argmax unchanged)
    ds = LD / N
    w1 = ds * c1["Ddens"]
    w2 = ds * c2["Ddens"]
    wvals = []
    for k in bps:
        v = (w1 * f_cell(c1, k, qD) + w2 * f_cell(c2, k, qD)) / (1 + qD * k)
        wvals.append((k, v))
    wargmax, wrho_ij = max(wvals, key=lambda t: t[1])
    wloss = w1 * rho_i + w2 * rho_j - wrho_ij
    # equality condition, two equivalent forms
    resid_kappa = c2["kappa_star"] - c1["kappa_star"]
    lhs = ((c2["s"] - c1["s"]) / pD).exp()          # e^{(s_j-s_i)/p}
    rhs = ((c2["g"] / (c2["g"] + c2["h"]))
           / (c1["g"] / (c1["g"] + c1["h"])))       # (1-K*_j)/(1-K*_i)
    # common-optimizer construction (valid only if resid == 0):
    #   nu* = (J / w(kappa*)) delta_{kappa*}, single atom, budget tight.
    kappa_common = c1["kappa_star"]
    mass_common = JD / (1 + qD * kappa_common)
    # per-cell optimal buyer measures (attained in the relaxed problem):
    #   nu*_i = (J / w(kappa*_i)) delta_{kappa*_i}
    per_cell_opt = []
    for c in (c1, c2):
        m = JD / (1 + qD * c["kappa_star"])
        per_cell_opt.append({
            "cell": c["i"], "kappa_star": str(c["kappa_star"]),
            "mass": str(m), "budget_used": str(m * (1 + qD * c["kappa_star"])),
            "value": str(m * f_cell(c, c["kappa_star"], qD)),
            "J_rho": str(JD * c["rho"]),
        })
    # near-maximizing tradeoff: serving cell i optimally costs cell j
    R_j_at_ki = R_cell(c2, c1["kappa_star"], qD)
    R_i_at_kj = R_cell(c1, c2["kappa_star"], qD)
    # one-sided moduli of rho_i - R_i around kappa*_i (exact, unimodal):
    def modulus(c, delta):
        km = c["kappa_star"] - delta
        kp = c["kappa_star"] + delta
        rm = R_cell(c, km, qD) if km >= 0 else Decimal(0)
        rp = R_cell(c, kp, qD) if kp <= 1 else Decimal(0)
        return c["rho"] - max(rm, rp)
    mods = {str(d): str(modulus(c1, Decimal(d)))
            for d in ("1e-6", "1e-4", "1e-2")}
    # window max of R_j around kappa*_i
    def window_max(c, center, delta):
        lo = max(Decimal(0), center - delta)
        hi = min(Decimal(1), center + delta)
        cands = [lo, hi]
        if lo <= c["kappa_star"] <= hi:
            cands.append(c["kappa_star"])
        if lo <= c["kappa_act"] <= hi:
            cands.append(c["kappa_act"])
        return max(R_cell(c, k, qD) for k in cands)
    wins = {str(d): str(window_max(c2, c1["kappa_star"], Decimal(d)))
            for d in ("1e-6", "1e-4", "1e-2")}
    return {
        "cells": (c1["i"], c2["i"]),
        "regimes": (c1["regime"], c2["regime"]),
        "s": (str(c1["s"]), str(c2["s"])),
        "g": (str(c1["g"]), str(c2["g"])),
        "h": (str(c1["h"]), str(c2["h"])),
        "Kstar": (str(c1["Kstar"]), str(c2["Kstar"])),
        "kappa_star": (str(c1["kappa_star"]), str(c2["kappa_star"])),
        "kappa_act": (str(c1["kappa_act"]), str(c2["kappa_act"])),
        "rho": (str(rho_i), str(rho_j)),
        "M": (str(M_i), str(M_j)),
        "rho_over_M": (str(rho_i / M_i), str(rho_j / M_j)),
        "gapA_per_cell": (str(M_i - rho_i), str(M_j - rho_j)),
        "equality_resid_kappa": str(resid_kappa),
        "equality_lhs_exp": str(lhs),
        "equality_rhs_ratio": str(rhs),
        "equality_holds": bool(abs(resid_kappa) < Decimal("1e-50")),
        "common_optimizer": {
            "kappa": str(kappa_common),
            "mass": str(mass_common),
            "budget_tight": str(mass_common * (1 + qD * kappa_common)),
            "note": "valid only if equality_resid_kappa == 0",
        },
        "per_cell_optimal_measures": per_cell_opt,
        "rho_ij": str(rho_ij),
        "argmax_kappa": str(argmax),
        "breakpoints": [(str(k), str(v)) for k, v in vals],
        "loss_rho": str(loss),
        "loss_abs_J": str(JD * loss),
        "loss_rel": str(loss / (rho_i + rho_j)),
        "loss_bridge_level": str(M_i + M_j - rho_ij),
        "loss_bridge_abs_J": str(JD * (M_i + M_j - rho_ij)),
        "weighted_eq12": {
            "w_i": str(w1), "w_j": str(w2),
            "rho_ij_weighted": str(wrho_ij),
            "argmax_kappa": str(wargmax),
            "loss_weighted": str(wloss),
            "loss_weighted_abs_J": str(JD * wloss),
            "loss_weighted_rel": str(wloss / (w1 * rho_i + w2 * rho_j)),
        },
        "tradeoff": {
            "R_j_at_kappa_star_i": str(R_j_at_ki),
            "rho_j": str(rho_j),
            "fraction_of_rho_j": str(R_j_at_ki / rho_j),
            "R_i_at_kappa_star_j": str(R_i_at_kj),
            "fraction_of_rho_i": str(R_i_at_kj / rho_i),
            "modulus_rho_i_minus_R_i": mods,
            "window_max_R_j_around_kappa_star_i": wins,
        },
    }


def all_pairs_survey(cells, qD, JD, pD):
    """Survey the equality condition and joint loss over all pairs."""
    n = len(cells)
    min_rel, min_pair = None, None
    max_rel, max_pair = None, None
    min_resid, min_resid_pair = None, None
    n_exact = 0
    for a in range(n):
        for b in range(a + 1, n):
            c1, c2 = cells[a], cells[b]
            if c1["s"] > c2["s"]:
                c1, c2 = c2, c1
            bps = breakpoints(c1, c2)
            rho_ij = max((f_cell(c1, k, qD) + f_cell(c2, k, qD)) / (1 + qD * k)
                         for k in bps)
            rel = (c1["rho"] + c2["rho"] - rho_ij) / (c1["rho"] + c2["rho"])
            resid = abs(c2["kappa_star"] - c1["kappa_star"])
            if resid < Decimal("1e-50"):
                n_exact += 1
            if min_rel is None or rel < min_rel:
                min_rel, min_pair = rel, (c1["i"], c2["i"])
            if max_rel is None or rel > max_rel:
                max_rel, max_pair = rel, (c1["i"], c2["i"])
            if min_resid is None or resid < min_resid:
                min_resid, min_resid_pair = resid, (c1["i"], c2["i"])
    return {
        "n_cells": n, "n_pairs": n * (n - 1) // 2,
        "n_exact_equality": n_exact,
        "min_rel_loss": str(min_rel), "min_rel_loss_pair": min_pair,
        "max_rel_loss": str(max_rel), "max_rel_loss_pair": max_pair,
        "min_abs_resid_kappa": str(min_resid),
        "min_abs_resid_pair": min_resid_pair,
    }


def full_block(cells, qD, JD, pD, LD):
    """All-323-cell extension: sum of per-cell buyer-LP optima vs the joint
    buyer dual, with BRIDGE eq-12 weights w_i = ds * D(1+s_i)."""
    ds = LD / N
    w = [ds * c["Ddens"] for c in cells]
    # sum of per-cell optima (buyer side only), rho-level and M-level
    B_sep_rho = sum(wi * JD * c["rho"] for wi, c in zip(w, cells))
    B_sep_M = sum(wi * JD * c["M"] for wi, c in zip(w, cells))
    # joint dual: max over all breakpoints of sum_i w_i f_i(kappa)/w(kappa)
    bps = sorted(set([Decimal(0), Decimal(1)]
                     + [c["kappa_act"] for c in cells]
                     + [c["kappa_star"] for c in cells]))
    best, best_k = None, None
    for k in bps:
        num = sum(wi * f_cell(c, k, qD) for wi, c in zip(w, cells))
        v = num / (1 + qD * k)
        if best is None or v > best:
            best, best_k = v, k
    B_joint = JD * best
    return {
        "n_cells": len(cells),
        "n_breakpoints": len(bps),
        "B_sep_rho": str(B_sep_rho),
        "B_sep_M": str(B_sep_M),
        "B_joint": str(B_joint),
        "argmax_kappa": str(best_k),
        "gapB_block": str(B_sep_rho - B_joint),          # code leaves this
        "gapA_plus_B_block": str(B_sep_M - B_joint),     # vs BRIDGE eq-12
        "gapB_block_vs_gap": str((B_sep_rho - B_joint) / D(Fraction(GAP_FIXED, U))),
        "gapB_block_vs_optsum": str((B_sep_rho - B_joint) / D(Fraction(OPT_SUM_FIXED, U))),
        "B_sep_rho_vs_optsum": str(B_sep_rho / D(Fraction(OPT_SUM_FIXED, U))),
    }


def code_mapping_check(cells, qD, JD):
    """Compare the code's per-cell buyer term beta*d_val*g/(d_val+g) at
    g_used against the exact per-cell buyer-LP value J*rho(g) and BRIDGE
    eq-7's J*M(g)."""
    rows = []
    for c in cells[::40] + [cells[-1]]:
        g = c["g"]
        code_term = c["beta"] * c["d_val"] * g / (c["d_val"] + g)
        jrho = JD * c["rho"]
        jm = JD * c["M"]
        rows.append({
            "i": c["i"], "regime": c["regime"],
            "code_buyer_term": str(code_term),
            "J_rho": str(jrho), "J_M": str(jm),
            "code_over_J_rho": str(code_term / jrho),
            "code_over_J_M": str(code_term / jm),
            "beta_code": str(c["beta"]),
            "J_over_1plus_q": str(JD / (1 + qD)),
            "d_val": str(c["d_val"]),
            "(1+q)h": str((1 + qD) * c["h"]),
        })
    # A_code vs A exact for a few cells: A_code = 1 + q*a/(P+a) with a = left endpoint
    from decay_valid import LEAF as _L
    b = _L
    extra = []
    for c in cells[::80]:
        i = c["i"]
        cp = cell_params(b, i, N)
        a = Decimal(cp["a"]) / U
        P = Decimal(cp["P"]) / U
        A_code = 1 + qD * a / (P + a)
        extra.append({
            "i": i, "A_code": str(A_code), "A_exact": str(c["A_coef"]),
            "A_code_le_A_exact": bool(A_code <= c["A_coef"]),
            "a_over_Pplus_a": str(a / (P + a)),
            "1_minus_exp_neg_s_over_p": str(1 - c["e_ms"]),
        })
    return {"sample": rows, "A_surrogate": extra}


def main():
    cells, (pD, kD, LD, rD, qD, JD) = extract_cells()
    print(f"leaf: p={pD} k={kD} L={LD} r={rD} q={qD} J={JD}")
    print(f"optimize-active cells: {len(cells)} "
          f"(i={cells[0]['i']}..{cells[-1]['i']})")
    print()

    idx = {c["i"]: c for c in cells}
    pairs = {
        "primary_extremes": (1725, 2047),
        "near_miss": (2031, 2038),
        "worst": (1725, 1943),
        "adjacent_cap": (1725, 1726),
    }
    results = {"leaf": {"p": str(pD), "k": str(kD), "L": str(LD),
                        "r": str(rD), "q": str(qD), "J": str(JD)},
               "n_opt_cells": len(cells),
               "pairs": {}}
    for name, (i, j) in pairs.items():
        if i not in idx or j not in idx:
            print(f"pair {name} ({i},{j}): missing cell, skipped")
            continue
        r = two_cell_analysis(idx[i], idx[j], qD, JD, pD, LD)
        results["pairs"][name] = r
        print(f"=== pair {name}: cells ({r['cells'][0]}, {r['cells'][1]}) "
              f"regimes {r['regimes']} ===")
        print(f"  kappa*: {r['kappa_star'][0]} vs {r['kappa_star'][1]}")
        print(f"  equality resid (kappa): {r['equality_resid_kappa']}")
        print(f"  equality form: e^(ds/p)={r['equality_lhs_exp'][:12]}... "
              f"vs ratio={r['equality_rhs_ratio'][:12]}...")
        print(f"  equality holds: {r['equality_holds']}")
        print(f"  rho_i={r['rho'][0][:10]} rho_j={r['rho'][1][:10]} "
              f"rho_ij={r['rho_ij'][:10]}")
        print(f"  rho/M: {r['rho_over_M'][0][:8]} {r['rho_over_M'][1][:8]}"
              f"  (Gap A per cell)")
        print(f"  loss: rel={r['loss_rel'][:12]} abs(J*loss)={r['loss_abs_J'][:12]}")
        print(f"  bridge-level loss abs: {r['loss_bridge_abs_J'][:12]}")
        print(f"  tradeoff R_j(kappa*_i)/rho_j = "
              f"{r['tradeoff']['fraction_of_rho_j'][:10]}")
        print()

    print("=== all-pairs survey ===")
    survey = all_pairs_survey(cells, qD, JD, pD)
    results["all_pairs"] = survey
    for k, v in survey.items():
        print(f"  {k}: {v}")
    print()

    print("=== full 323-cell block extension (eq-12 weights) ===")
    block = full_block(cells, qD, JD, pD, LD)
    results["full_block"] = block
    for k, v in block.items():
        print(f"  {k}: {v}")
    print()

    print("=== code mapping check ===")
    mapping = code_mapping_check(cells, qD, JD)
    results["code_mapping"] = mapping
    for row in mapping["sample"][:4]:
        print(f"  cell {row['i']} ({row['regime']}): code/J_rho="
              f"{row['code_over_J_rho'][:10]} code/J_M={row['code_over_J_M'][:10]}"
              f" beta={row['beta_code'][:10]} J/(1+q)={row['J_over_1plus_q'][:10]}")
    for row in mapping["A_surrogate"][:4]:
        print(f"  cell {row['i']}: A_code={row['A_code'][:10]} "
              f"A_exact={row['A_exact'][:10]} le={row['A_code_le_A_exact']}")
    print()

    out = os.path.join(HERE, "two_cell_results.json")
    with open(out, "w") as f:
        json.dump(results, f, indent=1)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
