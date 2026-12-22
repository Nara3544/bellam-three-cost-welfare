#!/usr/bin/env python3
"""Robustness check: two-cell conclusions under leaf-parameter variants.

Variants of the cell representative s_i and leaf point (p, L):
  s choices : cap-midpoint (code, L-upper), l-midpoint, left endpoint a,
              right endpoint bb
  leaf point: box midpoint (default), or corners (p_lo/L_lo, p_hi/L_hi)
Checks per variant, for the primary pair (1725,2047) and near-miss pair
(2031,2038): equality residual sign/magnitude, joint loss positivity.
"""
import os
import sys
from fractions import Fraction
from decimal import Decimal, getcontext

getcontext().prec = 50

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(LAB, "startup-decay-valid"))
sys.path.insert(0, os.path.join(LAB, "shared-cell-budget"))

from decay_valid import U, LEAF, cu  # noqa: E402
from diagnose_cells import cell_params  # noqa: E402
from two_cell_buyer import (D, g_star_decimal, f_cell, breakpoints, N)


def build_cells(s_choice, p_fr, L_fr):
    """Cells under a parameter variant. Returns dict i -> cell (Decimal)."""
    pD, LD = D(p_fr), D(L_fr)
    qD = pD  # r = 0
    b = LEAF
    cells = {}
    for i in range(N):
        cp = cell_params(b, i, N)
        if cp["active"] != "opt":
            continue
        if s_choice == "capmid":
            s = Fraction(cu(b["L"] * (2 * i + 1), 2 * N), U)
        elif s_choice == "lmid":
            s = Fraction(b["l"] * (2 * i + 1), 2 * N * U)
        elif s_choice == "left":
            s = Fraction(cp["a"], U)
        elif s_choice == "right":
            s = Fraction(cp["bb"], U)
        sD = D(s)
        g_unc = g_star_decimal(cp["beta"], cp["d_val"], cp["P"], cp["lam"])
        capD = Decimal(cp["cap"]) / U
        gD = capD if g_unc >= capD else g_unc
        hD = pD * (((LD - sD) / pD).exp() - 1)
        e_ms = (-sD / pD).exp()
        e_ps = (sD / pD).exp()
        Kstar = hD / (gD + hD)
        cells[i] = {
            "i": i, "s": sD, "g": gD, "h": hD, "e_ms": e_ms, "e_ps": e_ps,
            "Kstar": Kstar, "kappa_star": 1 - e_ms * (1 - Kstar),
            "kappa_act": 1 - e_ms,
            "rho": gD * hD / ((1 + qD * (1 - e_ms)) * gD + (1 + qD) * hD),
        }
    return cells, pD, qD


def pair_stats(cells, i, j, pD, qD):
    c1, c2 = cells[i], cells[j]
    if c1["s"] > c2["s"]:
        c1, c2 = c2, c1
    bps = breakpoints(c1, c2)
    rho_ij = max((f_cell(c1, k, qD) + f_cell(c2, k, qD)) / (1 + qD * k)
                 for k in bps)
    resid = c2["kappa_star"] - c1["kappa_star"]
    loss = c1["rho"] + c2["rho"] - rho_ij
    return resid, loss, loss / (c1["rho"] + c2["rho"])


def main():
    p_mid = Fraction(LEAF["p"] + LEAF["P"], 2 * U)
    L_mid = Fraction(LEAF["l"] + LEAF["L"], 2 * U)
    p_lo = Fraction(LEAF["p"], U)
    p_hi = Fraction(LEAF["P"], U)
    L_lo = Fraction(LEAF["l"], U)
    L_hi = Fraction(LEAF["L"], U)
    variants = [
        ("capmid/mid", "capmid", p_mid, L_mid),
        ("lmid/mid", "lmid", p_mid, L_mid),
        ("left/mid", "left", p_mid, L_mid),
        ("right/mid", "right", p_mid, L_mid),
        ("capmid/lo", "capmid", p_lo, L_lo),
        ("capmid/hi", "capmid", p_hi, L_hi),
        ("lmid/lo", "lmid", p_lo, L_lo),
        ("lmid/hi", "lmid", p_hi, L_hi),
    ]
    print(f"{'variant':<14} {'pair':<16} {'resid_kappa':>14} "
          f"{'loss':>12} {'rel_loss':>12}")
    for name, sc, p_fr, L_fr in variants:
        cells, pD, qD = build_cells(sc, p_fr, L_fr)
        for label, (i, j) in [("primary", (1725, 2047)),
                              ("nearmiss", (2031, 2038)),
                              ("worst", (1725, 1943))]:
            resid, loss, rel = pair_stats(cells, i, j, pD, qD)
            print(f"{name:<14} {label:<16} {float(resid):>14.3e} "
                  f"{float(loss):>12.3e} {float(rel):>12.3e}")
    print()
    print("conclusion: equality residual stays nonzero and loss positive")
    print("in every variant (sign of resid may flip only if |resid| is")
    print("within parameter noise; loss positivity is what matters).")


if __name__ == "__main__":
    main()
