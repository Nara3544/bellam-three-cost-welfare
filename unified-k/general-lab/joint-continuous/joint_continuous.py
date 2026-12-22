#!/usr/bin/env python3
"""Directed continuous-cell joint seller--buyer pilot at the [30,32] leaf.

This audits ../joint-seller-buyer/README.md.  The old finite relaxation R
uses cap-midpoint kernels and one seller gap per cell.  Here the BRIDGE
kernel is enveloped over each whole continuous cell and over the complete
leaf parameter box.  One buyer atom is common to all cells; seller gaps are
measurable and are reoptimized pointwise in the continuous relaxation.

Float arithmetic is used only to choose a diagnostic corner, kappa, and
seller gaps.  Every reported lower/upper certificate value uses exact
Fraction arithmetic, directed Taylor exponentials, and integer square roots.
Only this directory is written; run with python3 -B.
"""
import argparse
import heapq
import itertools
import json
import math
import os
import sys
from decimal import Decimal, getcontext
from fractions import Fraction
from math import isqrt

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(LAB, "startup-decay-valid"))
sys.path.insert(0, os.path.join(LAB, "shared-cell-budget"))

from decay_valid import (U, LEAF, cu, dd, du, el, integral_test, md, mu)  # noqa: E402
from diagnose_cells import cell_params  # noqa: E402

N = 2048
SCALE = 1 << 60
TAYLOR_N = 14
BASELINE_GAP_FIXED = 350354
OPT_SUM_FIXED = 1114876
ZERO = Fraction(0)
ONE = Fraction(1)


# ---------- exact directed elementary functions ----------

def exp_lo(y, n=TAYLOR_N):
    """Taylor lower bound for exp(y), exact rational y >= 0."""
    assert y >= 0
    total = ZERO
    term = ONE
    for k in range(n + 1):
        if k:
            term = term * y / k
        total += term
    return total


def exp_hi(y, n=TAYLOR_N):
    """Taylor plus geometric-tail upper bound for exp(y), y >= 0."""
    assert 0 <= y < n + 2
    lo = exp_lo(y, n)
    term = ONE
    for k in range(1, n + 2):
        term = term * y / k
    rem = term * Fraction(n + 2) / (Fraction(n + 2) - y)
    return lo + rem


def exp_iv(x, n=TAYLOR_N):
    """Directed rational interval for exp(x), for either sign of x."""
    if x >= 0:
        return exp_lo(x, n), exp_hi(x, n)
    lo, hi = exp_iv(-x, n)
    return ONE / hi, ONE / lo


def floor_scaled(x):
    return (x.numerator * SCALE) // x.denominator


def ceil_scaled(x):
    return -((-x.numerator * SCALE) // x.denominator)


def sqrt_iv_scaled(x):
    """Integer (floor, ceil) enclosure of sqrt(x)*SCALE."""
    assert x >= 0
    if not x:
        return 0, 0
    n = x.numerator * SCALE * SCALE
    d = x.denominator
    lo = isqrt(n // d)
    while (lo + 1) * (lo + 1) * d <= n:
        lo += 1
    while lo * lo * d > n:
        lo -= 1
    hi = lo if lo * lo * d == n else lo + 1
    return lo, hi


def fixed_fraction(scaled_int):
    return Fraction(scaled_int * U, SCALE)


def decimal_string(x, precision=70):
    getcontext().prec = precision
    if isinstance(x, Fraction):
        return str(Decimal(x.numerator) / Decimal(x.denominator))
    return str(Decimal(str(x)))


def fixed_record(scaled_int):
    value = fixed_fraction(scaled_int)
    return {
        "scaled_integer": str(scaled_int),
        "fixed_units_exact": str(value),
        "fixed_units_decimal": decimal_string(value),
    }


def fraction_record(x):
    return {"exact": str(x), "decimal": decimal_string(x)}


# ---------- full leaf box and inherited directed constants ----------

def box_data():
    """Return exact box coordinates and inherited full-box lower constants."""
    b = LEAF
    p, P, k, K = b["p"], b["P"], b["k"], b["K"]
    r, R, l, L = b["r"], b["R"], b["l"], b["L"]

    # This is the inherited PROJECTED_MASS precomputation, reproduced with
    # exact fixed-point integers.  lm/U is a lower seller coefficient over
    # the whole box, conditional on that inherited projected-mass lemma.
    qhi = du(P, U + r)
    delta_int = du(mu(P, R), U + R)
    J_int = max(0, md(p, k) - L)
    massfloor = el(k)
    tail = md(dd(md(J_int, J_int), 214 * P),
              U + dd(2 * J_int, 321 * P))
    qlow = dd(p, U + R)
    if qlow > L + U // 100:
        for dcut in (100000000, 250000000, 500000000, 1000000000):
            xp = U + dd(md(P, k) + 4037000000 - dcut, U + P)
            wlog = dd(xp - U, xp + U)
            vlog = md(wlog, wlog)
            tlog = max(0, 2 * md(wlog, U + md(vlog, U // 3 + md(vlog, U // 5 + md(vlog, U // 7)))) - du(L, p))
            extra = md(p, md(tlog, tlog)) // 214
            candidate = max(tail, extra)
            limit = mu(xp, R + mu(U + du(U, qlow),
                                  du(mu(L, delta_int + L), qlow - L) + candidate))
            if limit <= dcut and xp >= massfloor:
                massfloor = xp
                tail = candidate
                break
    base = md(b["price"], massfloor)
    lm = md(base, U + dd(U, qhi))

    box = {
        "p_lo": Fraction(p, U), "p_hi": Fraction(P, U),
        "k_lo": Fraction(k, U), "k_hi": Fraction(K, U),
        "r_lo": Fraction(r, U), "r_hi": Fraction(R, U),
        "L_lo": Fraction(l, U), "L_hi": Fraction(L, U),
        "price": Fraction(b["price"], U),
        "qhi_int": qhi, "delta_int": delta_int,
        "massfloor_int": massfloor, "tail_int": tail,
        "base_int": base, "lm_int": lm,
        "delta_hi": Fraction(delta_int, U),
        "sigma_lo": Fraction(lm, U),
        "J_hi": Fraction(P, U) * Fraction(K, U) - Fraction(l, U),
        "q_lo": Fraction(p, U) / (ONE + Fraction(R, U)),
        "P_hi": Fraction(P, U),
    }
    # BRIDGE eq. (9) alone gives the weaker exp(k) seller floor.  Keep it
    # explicit so the projected-mass strengthening is never confused with
    # BRIDGE's unaugmented coefficient.
    box["sigma_bridge_lo"] = (box["price"] * exp_lo(box["k_lo"])
                                      * (ONE + (ONE + box["r_lo"]) / box["p_hi"]))
    assert box["sigma_bridge_lo"] <= box["sigma_lo"]
    assert box["delta_hi"] + box["L_hi"] < box["p_lo"]
    return box


def optimize_indices():
    indices = tuple(i for i in range(N)
                    if cell_params(LEAF, i, N)["active"] == "opt")
    assert indices == tuple(range(1725, 2048))
    return indices


def old_upper_fixed():
    path = os.path.join(LAB, "joint-seller-buyer", "joint_results.json")
    with open(path) as handle:
        raw = json.load(handle)
    return Fraction(raw["directed"]["upper"]["fixed_units_exact"])


# ---------- directed continuous-cell envelopes ----------

def d_interval(slo, shi, p_lo, p_hi):
    """Directed interval for D(1+s) on s in [slo,shi], p in [p_lo,p_hi].

    D=(1+s-p(1-exp(-s/p)))/(1+s)^2.  With A=p(1-exp(-s/p)),
    0 <= A <= s.  The numerator is 1+s-A and is at least one.
    """
    assert 0 <= slo <= shi and 0 < p_lo <= p_hi
    xlo, xhi = slo / p_hi, shi / p_lo
    Elo = exp_iv(-xhi)[0]
    Ehi = exp_iv(-xlo)[1]
    Alo = max(ZERO, p_lo * (ONE - Ehi))
    Ahi = max(ZERO, min(shi, p_hi * (ONE - Elo)))
    Nlo = max(ONE, ONE + slo - Ahi)
    Nhi = ONE + shi - Alo
    Dlo = Nlo / (ONE + shi) ** 2
    Dhi = min(Nhi / (ONE + slo) ** 2, ONE / (ONE + slo))
    assert ZERO <= Dlo <= Dhi
    return Dlo, Dhi


def h_interval(slo, shi, L_lo, L_hi, p_lo, p_hi):
    """Directed h(s)=p(exp((L-s)/p)-1) interval.

    For v=L-s>=0, h=v*(exp(v/p)-1)/(v/p) increases in v and
    decreases in p.  The latter follows from (1-x)exp(x)<=1 for x>=0.
    """
    assert 0 <= slo <= shi and 0 < p_lo <= p_hi and 0 <= L_lo <= L_hi
    vlo = max(ZERO, L_lo - shi)
    vhi = max(ZERO, L_hi - slo)
    hlo = p_hi * (exp_iv(vlo / p_hi)[0] - ONE) if vlo else ZERO
    hhi = p_lo * (exp_iv(vhi / p_lo)[1] - ONE) if vhi else ZERO
    hlo = max(ZERO, hlo)
    hhi = max(ZERO, hhi)
    assert hlo <= hhi
    return hlo, hhi


def make_envelope(box, ylo, yhi):
    """Upper data for one normalized continuous subcell over the full box."""
    assert 0 <= ylo <= yhi <= 1
    slo = box["L_lo"] * ylo
    shi = box["L_hi"] * yhi
    Dlo, Dhi = d_interval(slo, shi, box["p_lo"], box["p_hi"])
    hlo, hhi = h_interval(slo, shi, box["L_lo"], box["L_hi"],
                          box["p_lo"], box["p_hi"])
    return {
        "ylo": ylo, "yhi": yhi, "slo": slo, "shi": shi,
        "width_hi": box["L_hi"] * (yhi - ylo),
        "D_lo": Dlo, "D_hi": Dhi, "h_lo": hlo, "h_hi": hhi,
        "e_lo": exp_iv(slo / box["p_hi"])[0],
        "e_hi": exp_iv(shi / box["p_lo"])[1],
        "cap_hi": box["delta_hi"] + shi,
    }


def K_interval(env, klo, khi):
    """Directed positive-part kernel K_s(kappa)=(1-e^(s/p)(1-kappa))_+."""
    assert 0 <= klo <= khi <= 1
    lower = max(ZERO, ONE - env["e_hi"] * (ONE - klo))
    upper = min(ONE, max(ZERO, ONE - env["e_lo"] * (ONE - khi)))
    assert lower <= upper
    return lower, upper


def phi_upper(T, H, B, P, C):
    """Directed upper for max_{0<=g<=C} min(Tg,H)-B*g/(P-g)."""
    assert 0 <= C < P and B >= 0
    if T <= 0 or H <= 0 or C <= 0 or T * P <= B:
        return ZERO
    gbar = min(C, H / T)
    if gbar <= 0:
        return ZERO
    derivative_at_bar = T - B * P / (P - gbar) ** 2
    if derivative_at_bar >= 0:
        value = T * gbar - B * gbar / (P - gbar)
        return max(ZERO, value)
    sx = sqrt_iv_scaled(P * T)
    sb = sqrt_iv_scaled(B)
    dlo = Fraction(sx[0] - sb[1], SCALE)
    dhi = Fraction(sx[1] - sb[0], SCALE)
    if dhi <= 0:
        return ZERO
    return max(ZERO, dlo * dlo, dhi * dhi)


def upper_cell_scaled(box, env, klo, khi):
    Klo, Khi = K_interval(env, klo, khi)
    if Khi <= 0:
        return 0
    omega_lo = ONE + box["q_lo"] * klo
    T = box["J_hi"] * env["D_hi"] * Khi / omega_lo
    H = (box["J_hi"] * env["D_hi"] * env["h_hi"]
         * (ONE - Klo) / omega_lo)
    value = phi_upper(T, H, box["sigma_lo"], box["P_hi"], env["cap_hi"])
    return ceil_scaled(value * env["width_hi"])


def upper_sum_scaled(box, envelopes, klo, khi):
    return sum((upper_cell_scaled(box, env, klo, khi) for env in envelopes), 0)


def adaptive_upper(box, envelopes, lower_scaled, initial_grid=24, max_iter=80,
                   tol_fixed=0, initial_breaks=None):
    """Cover all of [0,1] in kappa and return a directed global upper."""
    if initial_breaks is None:
        initial_breaks = [Fraction(j, initial_grid)
                          for j in range(initial_grid + 1)]
    else:
        initial_breaks = [Fraction(x) for x in initial_breaks]
        assert initial_breaks[0] == 0 and initial_breaks[-1] == 1
        assert all(a < b for a, b in zip(initial_breaks, initial_breaks[1:]))
    interval_count = len(initial_breaks) - 1
    heap = []
    counter = 0
    for lo, hi in zip(initial_breaks, initial_breaks[1:]):
        upper = upper_sum_scaled(box, envelopes, lo, hi)
        heapq.heappush(heap, (-upper, counter, lo, hi, upper))
        counter += 1
    tol_scaled = (int(tol_fixed) * SCALE + U - 1) // U if tol_fixed else 0
    iterations = 0
    stopped = False
    while heap and iterations < max_iter:
        upper = -heap[0][0]
        assert upper >= lower_scaled
        if upper - lower_scaled <= tol_scaled:
            stopped = True
            break
        _, _, lo, hi, _ = heapq.heappop(heap)
        mid = (lo + hi) / 2
        for a, b in ((lo, mid), (mid, hi)):
            child = upper_sum_scaled(box, envelopes, a, b)
            heapq.heappush(heap, (-child, counter, a, b, child))
            counter += 1
        iterations += 1
    assert heap
    global_upper = -heap[0][0]
    assert global_upper >= lower_scaled
    witness = heap[0]
    return {
        "upper": global_upper,
        "lower": lower_scaled,
        "gap": global_upper - lower_scaled,
        "iterations": iterations,
        "intervals_evaluated": interval_count + 2 * iterations,
        "initial_grid": interval_count,
        "stopped_at_requested_tolerance": stopped,
        "maximizing_kappa_interval": [str(witness[2]), str(witness[3])],
    }


# ---------- floating diagnostic search (never a certificate) ----------

def float_point(theta, sigma, x, kappa):
    p, k, L, r = theta
    q = p / (1.0 + r)
    J = p * k - L
    h = p * math.expm1((L - x) / p)
    D = (1.0 + x - p * (-math.expm1(-x / p))) / (1.0 + x) ** 2
    K = max(0.0, 1.0 - math.exp(x / p) * (1.0 - kappa))
    omega = 1.0 + q * kappa
    T = J * D * K / omega
    H = J * D * h * (1.0 - K) / omega
    cap = p * r / (1.0 + r) + x
    if T <= 0.0 or H <= 0.0 or cap <= 0.0 or T <= sigma / p:
        return 0.0, 0.0
    gbar = min(cap, H / T)
    gstat = p - math.sqrt(sigma * p / T)
    g = min(gbar, max(0.0, gstat))
    value = max(0.0, min(T * g, H) - sigma * g / (p - g))
    return value, g


def float_value(theta, sigma, kappa, indices, nsub):
    p, k, L, r = theta
    total = 0.0
    dx = L / (N * nsub)
    for i in indices:
        for j in range(nsub):
            x = L * (i + (j + 0.5) / nsub) / N
            value, _ = float_point(theta, sigma, x, kappa)
            total += value * dx
    return total


def corner_search(box, indices, nsub=8):
    """Deterministic float corner search used only to seed exact pilots."""
    sigma = float(box["sigma_lo"])
    corners = itertools.product(
        (box["p_lo"], box["p_hi"]), (box["k_lo"], box["k_hi"]),
        (box["L_lo"], box["L_hi"]), (box["r_lo"], box["r_hi"]))
    records = []
    for exact_theta in corners:
        theta = tuple(float(x) for x in exact_theta)
        best_value, best_kappa = -1.0, 0.133
        for j in range(41):
            kappa = 0.130 + 0.006 * j / 40
            value = float_value(theta, sigma, kappa, indices, nsub)
            if value > best_value:
                best_value, best_kappa = value, kappa
        lo, hi = best_kappa - 0.0002, best_kappa + 0.0002
        for _ in range(25):
            m1 = lo + (hi - lo) / 3.0
            m2 = hi - (hi - lo) / 3.0
            if float_value(theta, sigma, m1, indices, nsub) < float_value(theta, sigma, m2, indices, nsub):
                lo = m1
            else:
                hi = m2
        kappa = (lo + hi) / 2.0
        value = float_value(theta, sigma, kappa, indices, 2 * nsub)
        records.append({"exact_theta": exact_theta, "theta": theta,
                        "kappa": kappa, "value": value})
    best = max(records, key=lambda row: row["value"])
    theta = best["theta"]
    lo, hi = best["kappa"] - 0.00005, best["kappa"] + 0.00005
    for _ in range(20):
        m1 = lo + (hi - lo) / 3.0
        m2 = hi - (hi - lo) / 3.0
        if float_value(theta, sigma, m1, indices, 32) < float_value(theta, sigma, m2, indices, 32):
            lo = m1
        else:
            hi = m2
    best["kappa"] = (lo + hi) / 2.0
    best["value"] = float_value(theta, sigma, best["kappa"], indices, 32)
    best["corner_count"] = len(records)
    return best


# ---------- exact feasible continuous lower pilot ----------

def exact_lower(box, diagnostic, indices, nsub=32):
    """Directed lower value at one box corner and one common buyer atom.

    Seller gaps are constant on each normalized subcell and rounded down to
    the working scale.  The seller coefficient is the same full-box lower
    sigma_lo used by the upper certificate, so this is a feasible point of
    the continuous replacement relaxation, not a physical-welfare claim.
    """
    exact_theta = diagnostic["exact_theta"]
    p, k, L, r = exact_theta
    theta = tuple(float(x) for x in exact_theta)
    q = p / (ONE + r)
    J = p * k - L
    delta = p * r / (ONE + r)
    sigma = box["sigma_lo"]
    sigma_float = float(sigma)
    kappa_int = min(SCALE, max(0, int(diagnostic["kappa"] * SCALE)))
    kappa = Fraction(kappa_int, SCALE)
    kappa_float = float(kappa)
    total = 0
    zero_gaps = 0
    cap_clamps = 0
    negative_to_zero = 0
    min_cap_margin = None

    for i in indices:
        for j in range(nsub):
            ylo = Fraction(i * nsub + j, N * nsub)
            yhi = Fraction(i * nsub + j + 1, N * nsub)
            slo, shi = L * ylo, L * yhi
            width = L * (yhi - ylo)
            mid_float = float((slo + shi) / 2)
            value_float, g_float = float_point(theta, sigma_float, mid_float,
                                               kappa_float)
            cap_lo = delta + slo
            if value_float <= 0.0 or g_float <= 0.0:
                g_int = 0
            else:
                g_int = max(0, int(g_float * SCALE))
                clamp = min(floor_scaled(cap_lo), floor_scaled(p) - 1)
                if g_int > clamp:
                    g_int = clamp
                    cap_clamps += 1
            g = Fraction(g_int, SCALE)
            assert 0 <= g <= cap_lo < p
            margin = cap_lo - g
            min_cap_margin = margin if min_cap_margin is None else min(min_cap_margin, margin)

            Dlo, _ = d_interval(slo, shi, p, p)
            hlo, _ = h_interval(slo, shi, L, L, p, p)
            elo = exp_iv(slo / p)[0]
            ehi = exp_iv(shi / p)[1]
            Klo = max(ZERO, ONE - ehi * (ONE - kappa))
            Khi = min(ONE, max(ZERO, ONE - elo * (ONE - kappa)))
            omega = ONE + q * kappa
            Tlo = J * Dlo * Klo / omega
            Hlo = J * Dlo * hlo * (ONE - Khi) / omega
            buyer_lo = min(Tlo * g, Hlo)
            penalty_hi = sigma * g / (p - g) if g else ZERO
            value_lo = width * (buyer_lo - penalty_hi)
            if value_lo < 0 and g_int:
                # Selecting g=0 on this subcell is feasible and improves the
                # directed lower bound; do not clamp a negative value to zero
                # while retaining the old positive gap.
                g_int = 0
                zero_gaps += 1
                negative_to_zero += 1
                value_lo = ZERO
            elif not g_int:
                zero_gaps += 1
                value_lo = ZERO
            total += floor_scaled(value_lo)

    mass = J / (ONE + q * kappa)
    assert mass * (ONE + q * kappa) == J
    return {
        "scaled": total,
        "fixed": fixed_fraction(total),
        "kappa": kappa,
        "mass": mass,
        "budget": mass * (ONE + q * kappa),
        "J": J,
        "theta": exact_theta,
        "nsub": nsub,
        "zero_gaps": zero_gaps,
        "cap_clamps": cap_clamps,
        "negative_to_zero": negative_to_zero,
        "min_cap_margin": min_cap_margin,
    }


# ---------- driver ----------

def reduction_fixed(bound_fixed):
    return Fraction(OPT_SUM_FIXED) - bound_fixed


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--lower-subdivisions", type=int, default=128)
    parser.add_argument("--upper-subdivisions", type=int, default=4)
    parser.add_argument("--upper-initial-grid", type=int, default=24)
    parser.add_argument("--upper-max-iter", type=int, default=80)
    parser.add_argument("--skip-upper", action="store_true")
    parser.add_argument("--output", default="results.json")
    args = parser.parse_args()
    assert args.lower_subdivisions >= 1 and args.upper_subdivisions >= 1
    assert args.output == "results.json"  # keep every write in this directory

    box = box_data()
    indices = optimize_indices()
    ok, total, rhs, _ = integral_test(LEAF, N, mode="exp", early_stop=False)
    assert not ok and total - rhs == BASELINE_GAP_FIXED
    old_upper = old_upper_fixed()
    print("box lm/U:", decimal_string(box["sigma_lo"]),
          "massfloor:", box["massfloor_int"], flush=True)
    print("BRIDGE-only sigma lower:", decimal_string(box["sigma_bridge_lo"]),
          flush=True)

    diagnostic = corner_search(box, indices)
    print("diagnostic corner:", [str(x) for x in diagnostic["exact_theta"]],
          "kappa:", diagnostic["kappa"],
          "float fixed:", diagnostic["value"] * U, flush=True)
    lower = exact_lower(box, diagnostic, indices, args.lower_subdivisions)
    old_scaled = ceil_scaled(old_upper / U)
    excess = lower["fixed"] - old_upper
    print("exact lower fixed:", decimal_string(lower["fixed"]), flush=True)
    print("old finite-R upper fixed:", decimal_string(old_upper), flush=True)
    print("lower minus old upper fixed:", decimal_string(excess), flush=True)
    assert lower["fixed"] > old_upper
    assert lower["scaled"] > old_scaled

    output = {
        "scope": "Continuous-cell replacement relaxation over the full reported [30,32] leaf box; conditional on inherited optimize-active selection, slope/RHS accounting, and PROJECTED_MASS seller floor; not a band-level proof",
        "box": {
            "p": [str(box["p_lo"]), str(box["p_hi"])],
            "k": [str(box["k_lo"]), str(box["k_hi"])],
            "r": [str(box["r_lo"]), str(box["r_hi"])],
            "L": [str(box["L_lo"]), str(box["L_hi"])],
            "J_hi": str(box["J_hi"]), "q_lo": str(box["q_lo"]),
            "delta_hi": str(box["delta_hi"]),
            "sigma_lo": str(box["sigma_lo"]),
            "sigma_bridge_lo": str(box["sigma_bridge_lo"]),
            "massfloor_int": box["massfloor_int"], "lm_int": box["lm_int"],
        },
        "diagnostic": {
            "theta": [str(x) for x in diagnostic["exact_theta"]],
            "kappa_float": diagnostic["kappa"],
            "float_fixed": diagnostic["value"] * U,
            "corner_count": diagnostic["corner_count"],
            "warning": "Float search only; not a certificate",
        },
        "exact_lower": {
            "fixed": fixed_record(lower["scaled"]),
            "kappa": str(lower["kappa"]), "atom_mass": str(lower["mass"]),
            "budget_exact": str(lower["budget"]), "J_exact": str(lower["J"]),
            "theta": [str(x) for x in lower["theta"]],
            "subdivisions_per_original_cell": lower["nsub"],
            "zero_gaps": lower["zero_gaps"],
            "cap_clamps": lower["cap_clamps"],
            "negative_to_zero": lower["negative_to_zero"],
            "min_cap_margin": str(lower["min_cap_margin"]),
            "seller_coefficient": "inherited full-box lower lm/U",
        },
        "old_finite_R": {
            "directed_upper_fixed": fraction_record(old_upper),
            "lower_minus_old_upper_fixed": fraction_record(excess),
            "replacement_refuted_by_feasible_continuous_point": True,
        },
        "accounting": {
            "baseline_gap_fixed": BASELINE_GAP_FIXED,
            "optimize_sum_fixed": OPT_SUM_FIXED,
            "old_upper_reduction_percent": fraction_record(
                100 * reduction_fixed(old_upper) / BASELINE_GAP_FIXED),
            "continuous_reduction_at_most_percent_from_exact_lower": fraction_record(
                100 * reduction_fixed(lower["fixed"]) / BASELINE_GAP_FIXED),
        },
    }

    if not args.skip_upper:
        envelopes = []
        nsub = args.upper_subdivisions
        for i in indices:
            for j in range(nsub):
                ylo = Fraction(i * nsub + j, N * nsub)
                yhi = Fraction(i * nsub + j + 1, N * nsub)
                envelopes.append(make_envelope(box, ylo, yhi))
        print("upper envelopes:", len(envelopes), flush=True)
        upper = adaptive_upper(box, envelopes, lower["scaled"],
                               initial_grid=args.upper_initial_grid,
                               max_iter=args.upper_max_iter)
        upper_fixed = fixed_fraction(upper["upper"])
        print("exact full-box upper fixed:", decimal_string(upper_fixed),
              "iterations:", upper["iterations"], flush=True)
        output["exact_upper"] = {
            "fixed": fixed_record(upper["upper"]),
            "lower": fixed_record(upper["lower"]),
            "upper_minus_lower": fixed_record(upper["gap"]),
            "iterations": upper["iterations"],
            "intervals_evaluated": upper["intervals_evaluated"],
            "initial_grid": upper["initial_grid"],
            "subdivisions_per_original_cell": nsub,
            "stopped_at_requested_tolerance": upper["stopped_at_requested_tolerance"],
            "maximizing_kappa_interval": upper["maximizing_kappa_interval"],
            "continuous_reduction_at_least_percent": fraction_record(
                100 * reduction_fixed(upper_fixed) / BASELINE_GAP_FIXED),
        }

    out = os.path.join(HERE, args.output)
    with open(out, "w") as handle:
        json.dump(output, handle, indent=1)
    print("wrote", out, flush=True)


if __name__ == "__main__":
    main()
