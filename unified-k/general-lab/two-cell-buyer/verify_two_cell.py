#!/usr/bin/env python3
"""Directed rational verification of the two-cell buyer-LP results.

All load-bearing inequalities are re-verified in exact rational interval
arithmetic (Fraction), with directed Taylor bounds for exp and rational
interval bounds for sqrt.  No floating point is used anywhere in the
verification path.

Verified for the primary pair (1725, 2047) and the near-miss pair
(2031, 2038) of optimize-active cells at the [30,32] seam leaf:

  V1  The common-optimizer equality condition fails: the kappa* intervals
      of the two cells are disjoint (directed).
  V2  Gap A: BRIDGE eq-7's per-cell dual value M strictly exceeds the
      exact per-cell buyer-LP ratio rho (M^lo > rho^hi), per cell.
  V3  Per-cell dual certificates: lam_i * w(kappa) >= f_i(kappa) on every
      piece of [0,1] (directed), so per-cell sup <= J*lam_i.
  V4  Per-cell lower bounds: evaluating R_i at a rational point kappa_hat
      inside the kappa* interval gives per-cell sup >= J*R_i(kappa_hat)^lo
      (the point mass (J/w(kappa_hat)) delta_{kappa_hat} is feasible).
  V5  Two-cell dual certificate: lam * w >= f_i + f_j on every piece,
      so the joint sup <= J*lam.
  V6  Rigorous positive joint loss: rho_i^lo + rho_j^lo - lam > 0
      (directed), hence sum of per-cell sups - joint sup
      >= J*(rho_i^lo + rho_j^lo - lam) > 0.
  V7  Code-surrogate inequality: a/(P+a) <= 1 - e^{-s/p} (directed) and
      A_code <= A_exact at sampled cells (supports the d_val mapping
      observation in README.md).

Piece structure: on each interval between consecutive breakpoints
{0, kappa_act_i, kappa_act_j, kappa*_i, kappa*_j, 1} both f_i and f_j are
linear in kappa, so lam*w - (f_i+f_j) is linear and its minimum over the
piece (with interval coefficients) is attained at an endpoint.  Breakpoint
intervals themselves are checked with the branch-free upper bound
f_c(kappa) <= min(g_c*K_c^hi, h_c*(1-K_c^lo)).

Writes verify_results.json into this directory.  Read-only imports from
sibling directories.  No git operations.
"""
import os
import sys
import json
from fractions import Fraction
from math import isqrt

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(LAB, "startup-decay-valid"))
sys.path.insert(0, os.path.join(LAB, "shared-cell-budget"))

from decay_valid import U, LEAF, cu, du  # noqa: E402
from diagnose_cells import cell_params  # noqa: E402

N = 2048
TAYLOR_N = 30          # exp Taylor degree (remainder < 1e-80 for our args)
SQRT_K = 60            # sqrt interval width <= 1e-60
DELTA = Fraction(1, 10**12)   # certificate slack shift


# ---------------- directed exp (Fraction) ----------------

def exp_lo(y, n=TAYLOR_N):
    """Lower bound of e^y for rational y >= 0: Taylor partial sum."""
    assert y >= 0
    total = Fraction(0)
    term = Fraction(1)
    for k in range(n + 1):
        if k > 0:
            term = term * y / k
        total += term
    return total


def exp_hi(y, n=TAYLOR_N):
    """Upper bound of e^y for rational 0 <= y < n+2."""
    assert 0 <= y < n + 2
    lo = exp_lo(y, n)
    term = Fraction(1)
    for k in range(1, n + 2):
        term = term * y / k          # y^{n+1}/(n+1)!
    rem = term * Fraction(n + 2) / Fraction(n + 2) / (1 - y / (n + 2))
    # rem = y^{n+1}/(n+1)! * (n+2)/(n+2-y)
    rem = term * Fraction(n + 2, 1) / (Fraction(n + 2) - y)
    return lo + rem


def exp_iv(x, n=TAYLOR_N):
    """Directed interval for e^x, rational x (any sign)."""
    if x >= 0:
        return (exp_lo(x, n), exp_hi(x, n))
    lo, hi = exp_iv(-x, n)
    return (Fraction(1) / hi, Fraction(1) / lo)


# ---------------- interval sqrt ----------------

def sqrt_iv(x, k=SQRT_K):
    """Directed interval for sqrt(x), rational x >= 0; width <= 10^-k."""
    assert x >= 0
    n, d = x.numerator, x.denominator
    scale = 10**k
    r = isqrt(n * d * scale * scale)
    return (Fraction(r, d * scale), Fraction(r + 1, d * scale))


# ---------------- interval arithmetic ----------------

def iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def iv_mul(a, b):
    prods = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(prods), max(prods))


def iv_div(a, b):
    assert b[0] > 0
    cands = (a[0] / b[0], a[0] / b[1], a[1] / b[0], a[1] / b[1])
    return (min(cands), max(cands))


def iv_min(a, b):
    return (min(a[0], b[0]), min(a[1], b[1]))


def pt(x):
    return (x, x)


# ---------------- leaf parameters (exact Fractions) ----------------

def leaf_params():
    p = Fraction(LEAF["p"] + LEAF["P"], 2 * U)
    k = Fraction(LEAF["k"] + LEAF["K"], 2 * U)
    L = Fraction(LEAF["l"] + LEAF["L"], 2 * U)
    r = Fraction(0)
    q = p / (1 + r)
    J = p * k - L
    return p, k, L, r, q, J


# ---------------- per-cell directed parameters ----------------

def cell_iv(i, p, q, L, s_choice="capmid"):
    """Directed intervals for one optimize-active cell's BRIDGE parameters.

    s_choice selects the cell representative s_i:
      "capmid"  code's cap midpoint cu(L*(2i+1),2N)/U   (primary choice)
      "lmid"    l*(2i+1)/(2N)                            (cell midpoint, l-based)
      "left"    a = l*i//N                               (left endpoint)
    """
    b = LEAF
    cp = cell_params(b, i, N)
    if s_choice == "capmid":
        s = Fraction(cu(b["L"] * (2 * i + 1), 2 * N), U)
    elif s_choice == "lmid":
        s = Fraction(b["l"] * (2 * i + 1), 2 * N * U)
    elif s_choice == "left":
        s = Fraction(cp["a"], U)
    else:
        raise ValueError(s_choice)
    # seller gap g_used = min(g*_unc, cap)
    cap = Fraction(cp["cap"], U)
    beta = Fraction(cp["beta"], U)
    d = Fraction(cp["d_val"], U)
    P = Fraction(cp["P"], U)
    lam = Fraction(cp["lam"], U)
    # unrestricted maximizer g* = (A*P - B*d)/(A+B), A=sqrt(beta)*d,
    # B=sqrt(lam*P); interval sqrt on exact rationals
    if d == 0 or beta * P <= lam:
        g_star = pt(Fraction(0))
    else:
        A = iv_mul(sqrt_iv(beta), pt(d))
        B = sqrt_iv(lam * P)
        num = iv_sub(iv_mul(A, pt(P)), iv_mul(B, pt(d)))
        den = iv_add(A, B)
        if num[0] <= 0:
            g_star = pt(Fraction(0))
        else:
            g_star = iv_div(num, den)
    if g_star[1] >= cap:
        g = pt(cap)
        regime = "cap"
    else:
        g = g_star
        regime = "interior"
    x = s / p                       # s/p >= 0 exact
    e_ps = exp_iv(x)                # e^{s/p}
    e_ms = exp_iv(-x)               # e^{-s/p}
    y = (L - s) / p                 # (L-s)/p >= 0 exact
    e_y = exp_iv(y)
    h = iv_mul(pt(p), iv_sub(e_y, pt(Fraction(1))))
    Kstar = iv_div(h, iv_add(g, h))
    kappa_star = iv_sub(pt(Fraction(1)),
                        iv_mul(e_ms, iv_sub(pt(Fraction(1)), Kstar)))
    kappa_act = iv_sub(pt(Fraction(1)), e_ms)
    A_coef = iv_add(pt(Fraction(1)),
                    iv_mul(pt(q), iv_sub(pt(Fraction(1)), e_ms)))
    rho = iv_div(iv_mul(g, h),
                 iv_add(iv_mul(A_coef, g), iv_mul(pt(1 + q), h)))
    M = iv_div(iv_mul(h, g), iv_add(g, iv_mul(pt(1 + q), h)))
    return {
        "i": i, "s": s, "g": g, "h": h, "regime": regime,
        "e_ps": e_ps, "e_ms": e_ms, "Kstar": Kstar,
        "kappa_star": kappa_star, "kappa_act": kappa_act,
        "A_coef": A_coef, "rho": rho, "M": M,
        "cap": cap, "beta": beta, "d": d, "P": P, "lam": lam,
        "a_left": Fraction(cp["a"], U),
    }


def K_iv(c, kappa):
    """Interval for K_s(kappa) = max(0, 1 - e^{s/p}(1-kappa))."""
    t = iv_sub(pt(Fraction(1)), iv_mul(c["e_ps"],
                                       iv_sub(pt(Fraction(1)), kappa)))
    lo = t[0] if t[0] > 0 else Fraction(0)
    hi = t[1] if t[1] > 0 else Fraction(0)
    return (lo, hi)


def f_iv(c, kappa):
    """Interval for f(kappa) = min(g*K, h*(1-K))."""
    K = K_iv(c, kappa)
    gK = iv_mul(c["g"], K)
    h1K = iv_mul(c["h"], iv_sub(pt(Fraction(1)), K))
    return iv_min(gK, h1K)


def w_iv(q, kappa):
    return iv_add(pt(Fraction(1)), iv_mul(pt(q), kappa))


def f_upper_on(c, lo, hi):
    """Branch-free upper bound of f_c on [lo,hi]:
    f_c(kappa) <= min(g*K^hi, h*(1-K^lo))."""
    K = K_iv(c, (lo, hi))
    gK_hi = iv_mul(c["g"], pt(K[1]))[1]
    h1K_hi = iv_mul(c["h"], pt(Fraction(1) - K[0]))[1]
    return min(gK_hi, h1K_hi)


# ---------------- piece enumeration ----------------

def pair_breakpoints(c1, c2):
    """Sorted disjoint breakpoint intervals for the pair."""
    raw = [("zero", pt(Fraction(0))),
           ("act_i", c1["kappa_act"]), ("act_j", c2["kappa_act"]),
           ("star_i", c1["kappa_star"]), ("star_j", c2["kappa_star"]),
           ("one", pt(Fraction(1)))]
    raw.sort(key=lambda t: t[1][0])
    # merge/check disjointness
    out = []
    for name, iv in raw:
        if out and iv[0] <= out[-1][1][1]:
            raise AssertionError(f"breakpoint intervals overlap: {name}")
        out.append((name, iv))
    return out


def single_breakpoints(c):
    """Sorted disjoint breakpoint intervals for one cell."""
    raw = [("zero", pt(Fraction(0))),
           ("act", c["kappa_act"]),
           ("star", c["kappa_star"]),
           ("one", pt(Fraction(1)))]
    raw.sort(key=lambda t: t[1][0])
    out = []
    for name, iv in raw:
        if out and iv[0] <= out[-1][1][1]:
            raise AssertionError(f"breakpoint intervals overlap: {name}")
        out.append((name, iv))
    return out


def branch_of(c, lo, hi):
    """Determine f_c's branch on [lo,hi] (piece between breakpoints)."""
    if hi <= c["kappa_act"][0]:
        return "zero"
    if lo >= c["kappa_star"][1]:
        return "falling"
    if lo >= c["kappa_act"][1] and hi <= c["kappa_star"][0]:
        return "rising"
    raise AssertionError(f"piece [{lo},{hi}] overlaps a breakpoint of cell {c['i']}")


def linear_coeffs(c, branch):
    """f_c(kappa) = a*kappa + b on the branch; returns interval (a, b)."""
    if branch == "zero":
        return pt(Fraction(0)), pt(Fraction(0))
    if branch == "rising":
        # f = g*((1-e^{s/p}) + e^{s/p} kappa)
        a = iv_mul(c["g"], c["e_ps"])
        b = iv_mul(c["g"], iv_sub(pt(Fraction(1)), c["e_ps"]))
        return a, b
    # falling: f = h*e^{s/p}*(1-kappa)
    a = iv_mul(iv_mul(c["h"], c["e_ps"]), pt(Fraction(-1)))
    b = iv_mul(c["h"], c["e_ps"])
    return a, b


def verify_certificate(cells, q, lam, bps):
    """Verify lam*w(kappa) >= sum_c f_c(kappa) on all of [0,1] (directed).

    Returns (ok, min_margin) where min_margin is the directed lower bound
    of lam*w - sum f over all pieces.
    """
    min_margin = None

    def check(margin):
        nonlocal min_margin
        if min_margin is None or margin < min_margin:
            min_margin = margin

    # big pieces between breakpoint intervals
    edges = [Fraction(0)] + [iv[1] for _, iv in bps] + [Fraction(1)]
    # pieces: [0, bps[0].lo], [bps[m].hi, bps[m+1].lo], ..., [bps[-1].hi, 1]
    pieces = []
    prev_hi = Fraction(0)
    for name, iv in bps:
        if iv[0] > prev_hi:
            pieces.append((prev_hi, iv[0]))
        prev_hi = iv[1]
    if prev_hi < Fraction(1):
        pieces.append((prev_hi, Fraction(1)))
    for lo, hi in pieces:
        if lo >= hi:
            continue
        sum_a = pt(Fraction(0))
        sum_b = pt(Fraction(0))
        for c in cells:
            br = branch_of(c, lo, hi)
            a, b = linear_coeffs(c, br)
            sum_a = iv_add(sum_a, a)
            sum_b = iv_add(sum_b, b)
        # E(kappa) = (lam*q - sum_a)*kappa + (lam - sum_b)
        C1 = iv_sub(iv_mul(pt(lam), pt(q)), sum_a)
        C0 = iv_sub(pt(lam), sum_b)
        for kappa in (lo, hi):
            E = iv_add(iv_mul(C1, pt(kappa)), C0)
            check(E[0])
    # breakpoint intervals themselves (branch-free upper bound)
    for name, iv in bps:
        lo, hi = iv
        if lo == hi:
            continue
        ub = Fraction(0)
        for c in cells:
            ub += f_upper_on(c, lo, hi)
        # lam*w(kappa) >= lam*(1+q*lo) on [lo,hi]
        margin = lam * (Fraction(1) + q * lo) - ub
        check(margin)
    return min_margin is not None and min_margin >= 0, min_margin


def rho_joint_hi(cells, q, bps):
    """Directed upper bound of max_kappa (sum f_c)/w over the breakpoints."""
    best = Fraction(0)
    for name, iv in bps:
        lo, hi = iv
        ub = Fraction(0)
        for c in cells:
            ub += f_upper_on(c, lo, hi)
        val = ub / (Fraction(1) + q * lo)
        if val > best:
            best = val
    return best


def rho_cell_lo(c, q, kappa_hat):
    """Directed lower bound of R_c at a specific rational point."""
    f = f_iv(c, pt(kappa_hat))
    w = w_iv(q, pt(kappa_hat))
    return iv_div(f, w)[0]


def rational_near(iv, k=45):
    """A rational point strictly inside the interval (midpoint rounded)."""
    mid = (iv[0] + iv[1]) / 2
    # round to k decimal digits, then nudge inside
    scale = 10**k
    r = Fraction(round(mid * scale), scale)
    if not (iv[0] < r < iv[1]):
        r = mid
    return r


# ---------------- verification driver ----------------

def verify_pair(i, j, p, q, L, J, label, s_choice="capmid"):
    print(f"--- pair {label}: cells ({i}, {j}) [s_choice={s_choice}] ---")
    c1 = cell_iv(i, p, q, L, s_choice)
    c2 = cell_iv(j, p, q, L, s_choice)
    if c1["s"] > c2["s"]:
        c1, c2 = c2, c1
    cells = [c1, c2]
    out = {"label": label, "cells": (c1["i"], c2["i"]),
           "regimes": (c1["regime"], c2["regime"])}

    bps = pair_breakpoints(c1, c2)
    out["n_breakpoints"] = len(bps)

    # V1: equality condition fails (kappa* intervals disjoint)
    ks1, ks2 = c1["kappa_star"], c2["kappa_star"]
    disjoint = ks1[1] < ks2[0] or ks2[1] < ks1[0]
    gap = max(ks2[0] - ks1[1], ks1[0] - ks2[1])
    out["V1_kappa_star_disjoint"] = bool(disjoint)
    out["V1_min_separation"] = str(gap)
    print(f"  V1 kappa* disjoint: {disjoint} (separation >= {float(gap):.3e})")
    assert disjoint, "equality condition not refuted!"

    # V2: Gap A per cell: M^lo > rho^hi
    for c in cells:
        ok = c["M"][0] > c["rho"][1]
        out[f"V2_gapA_cell{c['i']}"] = bool(ok)
        out[f"V2_gapA_margin_cell{c['i']}"] = str(c["M"][0] - c["rho"][1])
        print(f"  V2 cell {c['i']}: M^lo - rho^hi = "
              f"{float(c['M'][0] - c['rho'][1]):.6e} > 0: {ok}")
        assert ok

    # V3/V4: per-cell certificates and lower bounds
    for c in cells:
        lam_i = c["rho"][1] + DELTA
        ok, margin = verify_certificate([c], q, lam_i,
                                        single_breakpoints(c))
        out[f"V3_cert_cell{c['i']}"] = bool(ok)
        out[f"V3_margin_cell{c['i']}"] = str(margin)
        print(f"  V3 cell {c['i']}: per-cell certificate margin "
              f"{float(margin):.3e} >= 0: {ok}")
        assert ok
        khat = rational_near(c["kappa_star"])
        lo = rho_cell_lo(c, q, khat)
        out[f"V4_rho_lo_cell{c['i']}"] = str(lo)
        out[f"V4_kappa_hat_cell{c['i']}"] = str(khat)
        print(f"  V4 cell {c['i']}: rho^lo = {float(lo):.12f} "
              f"(closed-form interval [{float(c['rho'][0]):.12f}, "
              f"{float(c['rho'][1]):.12f}])")
        assert c["rho"][0] - abs(c["rho"][1] - c["rho"][0]) <= lo <= c["rho"][1] + abs(c["rho"][1]-c["rho"][0])

    # V5: joint certificate
    rho_ij_hi = rho_joint_hi(cells, q, bps)
    lam = rho_ij_hi + DELTA
    ok, margin = verify_certificate(cells, q, lam, bps)
    out["V5_joint_cert"] = bool(ok)
    out["V5_margin"] = str(margin)
    out["V5_lambda"] = str(lam)
    print(f"  V5 joint certificate margin {float(margin):.3e} >= 0: {ok} "
          f"(lambda = rho_ij^hi + 1e-12)")
    assert ok

    # V6: rigorous positive joint loss
    rho_i_lo = Fraction(out["V4_rho_lo_cell%d" % c1["i"]])
    rho_j_lo = Fraction(out["V4_rho_lo_cell%d" % c2["i"]])
    loss_lo = rho_i_lo + rho_j_lo - lam
    out["V6_loss_lo_rho_units"] = str(loss_lo)
    out["V6_loss_lo_abs_J"] = str(J * loss_lo)
    print(f"  V6 rigorous joint loss >= {float(loss_lo):.6e} (rho units), "
          f"J*loss >= {float(J * loss_lo):.6e}")
    assert loss_lo > 0, "joint loss not certified positive!"

    # closed-form consistency: point value must not exceed the closed-form
    # upper bound, and must agree with it to within the kappa_hat offset
    for c in cells:
        lo = Fraction(out["V4_rho_lo_cell%d" % c["i"]])
        ok = lo <= c["rho"][1]
        diff = c["rho"][1] - lo
        out[f"V6b_closedform_consistent_cell{c['i']}"] = bool(ok)
        out[f"V6b_diff_cell{c['i']}"] = str(diff)
        print(f"  V6b cell {c['i']}: rho^hi - point^lo = {float(diff):.3e} "
              f"(<= 0 required: {ok})")
        assert ok and diff < Fraction(1, 10**6)
    return out


def verify_surrogate(p, q, L):
    """V7: a/(P+a) <= 1 - e^{-s/p} and A_code <= A_exact at sampled cells."""
    print("--- V7 code-surrogate inequality ---")
    rows = []
    b = LEAF
    for i in range(1725, 2048, 40):
        cp = cell_params(b, i, N)
        if cp["active"] != "opt":
            continue
        s = Fraction(cu(b["L"] * (2 * i + 1), 2 * N), U)
        a = Fraction(cp["a"], U)
        P = Fraction(cp["P"], U)
        qhi = Fraction(du(b["P"], U + b["r"]), U)
        lhs = a / (P + a)                       # exact rational
        rhs_iv = iv_sub(pt(Fraction(1)), exp_iv(-s / p))   # 1 - e^{-s/p}
        ok1 = lhs <= rhs_iv[0]
        A_code = 1 + qhi * lhs
        A_exact = iv_add(pt(Fraction(1)),
                         iv_mul(pt(q), iv_sub(pt(Fraction(1)),
                                              exp_iv(-s / p))))
        ok2 = A_code <= A_exact[0]
        rows.append({"i": i, "a_over_Pplus_a_le": bool(ok1),
                     "A_code_le_A_exact": bool(ok2),
                     "margin": str(rhs_iv[0] - lhs)})
        print(f"  cell {i}: a/(P+a)={float(lhs):.8f} <= 1-e^(-s/p)"
              f"^lo={float(rhs_iv[0]):.8f}: {ok1}; "
              f"A_code<=A_exact: {ok2}")
        assert ok1 and ok2
    return rows


def main():
    p, k, L, r, q, J = leaf_params()
    print(f"leaf (exact): p={float(p):.9f} q={float(q):.9f} "
          f"L={float(L):.9f} J={float(J):.9f}")
    print(f"Taylor degree {TAYLOR_N}, sqrt digits {SQRT_K}, "
          f"certificate delta = 1e-12")
    print()
    results = {"leaf": {"p": str(p), "q": str(q), "L": str(L), "J": str(J)},
               "params": {"taylor_n": TAYLOR_N, "sqrt_k": SQRT_K,
                          "delta": str(DELTA)},
               "pairs": []}
    for sc in ("capmid", "lmid", "left"):
        results["pairs"].append(verify_pair(1725, 2047, p, q, L, J,
                                            f"primary_extremes_{sc}",
                                            s_choice=sc))
        print()
    results["pairs"].append(verify_pair(2031, 2038, p, q, L, J,
                                        "near_miss_capmid"))
    print()
    results["V7_surrogate"] = verify_surrogate(p, q, L)
    print()
    print("ALL DIRECTED CHECKS PASSED")
    out = os.path.join(HERE, "verify_results.json")
    with open(out, "w") as f:
        json.dump(results, f, indent=1)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
