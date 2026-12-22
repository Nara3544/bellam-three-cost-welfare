#!/usr/bin/env python3
"""Joint seller--buyer bound at the [30,32] seam leaf.

The fixed-g calculation in ../two-cell-buyer/README.md section 8 is extended
to the finite-cell relaxation in which one buyer measure and independent
cell seller gaps are optimized together.  The buyer budget is

    integral (1 + q*kappa) dnu(kappa) <= J,

and cell i has f_i(g,kappa) = min(g*K_i(kappa), h_i*(1-K_i(kappa))),
K_i(kappa) = (1-exp(s_i/p)*(1-kappa))_+.  With inherited cell weight W_i,
seller coefficient B_i, price P_i, and cap C_i, the variable objective is

    sum_i W_i integral f_i(g_i,kappa) dnu(kappa)
        - sum_i B_i*g_i/(P_i-g_i),       0 <= g_i <= C_i.

For fixed g, the buyer LP is attained by one atom.  Interchanging the
suprema and separating the independent g_i gives

    sup_{g,nu} objective
      <= sup_kappa sum_i phi_i(kappa),
    phi_i(kappa) = max_{0<=g<=C_i}
        [min(T_i(kappa)*g, H_i(kappa)) - B_i*g/(P_i-g)],
    T_i = J*W_i*K_i/(1+q*kappa),
    H_i = J*W_i*h_i*(1-K_i)/(1+q*kappa).

There are no cross-cell seller constraints in this relaxation; adding them
would only make the displayed bound more conservative.  The seller penalty
is inside phi_i, at the same common kappa as the buyer term.

The directed certificate uses outward-quantized rational intervals at scale
2^60.  On a kappa interval, monotone upper bounds for T_i and H_i and the
monotone directions in B_i, P_i, and C_i give a cellwise upper bound for
phi_i.  The capped concave g maximization is solved by exact rational regime
tests; square roots are directed with integer square roots.  Adaptive
subdivision certifies a global upper bound and a feasible point lower bound.

Only this directory is written.  Inherited modules are imported read-only;
run with python3 -B.  No git operations or delegation are used.
"""
import argparse
import heapq
import json
import math
import os
import sys
from fractions import Fraction
from math import isqrt

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(LAB, "startup-decay-valid"))
sys.path.insert(0, os.path.join(LAB, "shared-cell-budget"))
sys.path.insert(0, os.path.join(LAB, "two-cell-buyer"))

from decay_valid import U, LEAF, cu, integral_test  # noqa: E402
from diagnose_cells import cell_params  # noqa: E402
from two_cell_buyer import extract_cells, leaf_params  # noqa: E402

N = 2048
SCALE = 1 << 60
TAYLOR_N = 12
BASELINE_GAP_FIXED = 350354
OPT_SUM_FIXED = 1114876
ZERO = Fraction(0)
ONE = Fraction(1)


# ---------- exact rational directed exponentials ----------

def exp_lo(y, n=TAYLOR_N):
    """Lower Taylor bound for exp(y), rational y >= 0."""
    assert y >= 0
    total = ZERO
    term = ONE
    for k in range(n + 1):
        if k:
            term = term * y / k
        total += term
    return total


def exp_hi(y, n=TAYLOR_N):
    """Upper Taylor bound for exp(y), rational 0 <= y < n+2."""
    assert 0 <= y < n + 2
    lo = exp_lo(y, n)
    term = ONE
    for k in range(1, n + 2):
        term = term * y / k
    # The tail after degree n is at most the geometric bound below.
    rem = term * Fraction(n + 2) / (Fraction(n + 2) - y)
    return lo + rem


def exp_iv(x, n=TAYLOR_N):
    """Directed rational interval for exp(x), for either sign of x."""
    if x >= 0:
        return exp_lo(x, n), exp_hi(x, n)
    lo, hi = exp_iv(-x, n)
    return ONE / hi, ONE / lo


def iv_add(a, b):
    return a[0] + b[0], a[1] + b[1]


def iv_sub(a, b):
    return a[0] - b[1], a[1] - b[0]


def iv_mul(a, b):
    products = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return min(products), max(products)


def pt(x):
    return x, x


# ---------- outward quantization to the dyadic working scale ----------

def floor_scaled(x):
    return (x.numerator * SCALE) // x.denominator


def ceil_scaled(x):
    return -((-x.numerator * SCALE) // x.denominator)


def qlo(x):
    return Fraction(floor_scaled(x), SCALE)


def qhi(x):
    return Fraction(ceil_scaled(x), SCALE)


def qiv_point(x):
    return qlo(x), qhi(x)


def qiv(iv):
    return qlo(iv[0]), qhi(iv[1])


def sqrt_iv_scaled(x):
    """Return (floor(sqrt(x)*SCALE), ceil(sqrt(x)*SCALE)) exactly."""
    assert x >= 0
    if not x:
        return 0, 0
    n = x.numerator * SCALE * SCALE
    d = x.denominator
    lo = isqrt(n // d)
    # These adjustments also make the rounding proof independent of the
    # implementation detail of isqrt(n//d).
    while (lo + 1) * (lo + 1) * d <= n:
        lo += 1
    while lo * lo * d > n:
        lo -= 1
    hi = lo if lo * lo * d == n else lo + 1
    return lo, hi


# ---------- leaf and diagnostic cells ----------

def build_cells():
    """Build the 323 inherited-weight cells and their directed parameters."""
    decimal_cells, pars = extract_cells()
    p, k, L, r, q, J = leaf_params()
    assert len(decimal_cells) == 323
    assert [c["i"] for c in decimal_cells] == list(range(1725, 2048))
    cells = []
    for dc in decimal_cells:
        i = dc["i"]
        cp = cell_params(LEAF, i, N)
        assert cp["active"] == "opt"
        s = dc["s_frac"]
        e_raw = exp_iv(s / p)
        h_raw = iv_mul(pt(p), iv_sub(exp_iv((L - s) / p), pt(ONE)))
        W = Fraction(cp["mult"], U)
        B = Fraction(cp["mult"] * cp["lam"], U * U)
        P = Fraction(cp["P"], U)
        cap = Fraction(cp["cap"], U)
        # Float values are used only for the diagnostic maximization and for
        # choosing a feasible point at which the directed lower bound is
        # evaluated.  They never enter an upper certificate.
        fc = {
            "i": i,
            "s": float(dc["s"]),
            "h": float(dc["h"]),
            "g": float(dc["g"]),
            "rho": float(dc["rho"]),
            "e_ps": math.exp(float(dc["s"]) / float(p)),
            "W": float(W),
            "B": float(B),
            "P": float(P),
            "cap": float(cap),
        }
        dcell = {
            "i": i,
            "e": qiv(e_raw),
            "h": qiv(h_raw),
            "W": qiv_point(W),
            "B": qiv_point(B),
            "P": qiv_point(P),
            "cap": qiv_point(cap),
        }
        cells.append((fc, dcell))
    return cells, (p, k, L, r, q, J), pars


def phi_float(c, kappa, p, q, J, with_g=False):
    """Diagnostic value of phi_i, and optionally its maximizing g."""
    K = 1.0 - c["e_ps"] * (1.0 - kappa)
    if K <= 0.0:
        return (0.0, 0.0) if with_g else 0.0
    omega = 1.0 + q * kappa
    T = J * c["W"] * K / omega
    H = J * c["W"] * c["h"] * (1.0 - K) / omega
    if T <= 0.0 or H <= 0.0 or c["cap"] <= 0.0:
        return (0.0, 0.0) if with_g else 0.0
    gbar = min(c["cap"], H / T)
    if gbar <= 0.0 or T <= c["B"] / c["P"]:
        return (0.0, 0.0) if with_g else 0.0
    # On the rising branch F(g)=T*g-B*g/(P-g) is concave.  Beyond
    # gbar=H/T the buyer term is constant and the penalty increases, so the
    # falling branch is dominated by gbar.
    gstat = c["P"] - math.sqrt(c["B"] * c["P"] / T)
    g = min(gbar, max(0.0, gstat))
    value = max(0.0, T * g - c["B"] * g / (c["P"] - g))
    return (value, g) if with_g else value


def reopt_float(cells, kappa, p, q, J, with_g=False):
    values = [phi_float(c, kappa, p, q, J, with_g) for c, _ in cells]
    if with_g:
        return sum(v[0] for v in values), [v[1] for v in values]
    return sum(values)


def fixed_joint_float(cells, kappa, p, q, J):
    total = 0.0
    for c, _ in cells:
        K = max(0.0, 1.0 - c["e_ps"] * (1.0 - kappa))
        f = min(c["g"] * K, c["h"] * (1.0 - K))
        total += c["W"] * J * f / (1.0 + q * kappa)
        total -= c["B"] * c["g"] / (c["P"] - c["g"])
    return total


def grid_maximum(function, grid=12000, refine=16, iterations=72):
    """Deterministic diagnostic grid plus local ternary refinement.

    This is not used as a proof.  The directed certificate independently
    covers the whole interval, so a missed diagnostic local maximum can only
    increase refinement work, never invalidate the upper bound.
    """
    xs = [j / grid for j in range(grid + 1)]
    ys = [function(x) for x in xs]
    order = sorted(range(len(xs)), key=lambda j: ys[j], reverse=True)
    best_x = xs[order[0]]
    best_y = ys[order[0]]
    used = set()
    for ix in order[:refine]:
        lo = xs[max(0, ix - 1)]
        hi = xs[min(grid, ix + 1)]
        if (lo, hi) in used or not hi > lo:
            continue
        used.add((lo, hi))
        # Ternary refinement is only a diagnostic local search.
        for _ in range(iterations):
            m1 = lo + (hi - lo) / 3.0
            m2 = hi - (hi - lo) / 3.0
            y1 = function(m1)
            y2 = function(m2)
            if y1 < y2:
                lo = m1
            else:
                hi = m2
        x = (lo + hi) / 2.0
        y = function(x)
        if y > best_y:
            best_x, best_y = x, y
    return best_x, best_y


# ---------- directed cellwise certificate ----------

class DirectedCertificate:
    def __init__(self, cells, p, q, J):
        self.cells = [d for _, d in cells]
        self.p_lo, self.p_hi = qiv_point(p)
        self.q_lo, self.q_hi = qiv_point(q)
        self.J_lo, self.J_hi = qiv_point(J)

    def K_iv(self, c, lo, hi):
        """Directed K_i(kappa) on the rational kappa interval [lo,hi]."""
        elo, ehi = c["e"]
        lower = ONE - ehi * (ONE - lo)
        upper = ONE - elo * (ONE - hi)
        return max(ZERO, lower), min(ONE, max(ZERO, upper))

    def phi_upper_scaled(self, c, lo, hi):
        """Outward scaled upper bound for phi_i on [lo,hi].

        phi is nondecreasing in T,H,C and P, and nonincreasing in B.  Thus
        evaluating the exact capped formula at (T^hi,H^hi,B^lo,P^hi,C^hi)
        is a valid cellwise envelope.  All regime tests below are exact
        rational tests at those directed parameters.
        """
        kl, kh = self.K_iv(c, lo, hi)
        if kh <= 0:
            return 0
        omega_lo = ONE + self.q_lo * lo
        T = self.J_hi * c["W"][1] * kh / omega_lo
        H = self.J_hi * c["W"][1] * c["h"][1] * (ONE - kl) / omega_lo
        B = c["B"][0]
        P = c["P"][1]
        cap = c["cap"][1]
        assert P > cap >= 0
        if T <= 0 or H <= 0 or cap <= 0 or T * P <= B:
            return 0
        gbar = min(cap, H / T)
        if gbar <= 0:
            return 0
        derivative_at_bar = T - B * P / (P - gbar) ** 2
        if derivative_at_bar >= 0:
            value = T * gbar - B * gbar / (P - gbar)
            return max(0, ceil_scaled(value))
        # The stationary point is interior.  Its value is
        # (sqrt(P*T)-sqrt(B))^2; directed sqrt intervals give an upper bound.
        sx = sqrt_iv_scaled(P * T)
        sb = sqrt_iv_scaled(B)
        dlo = Fraction(sx[0] - sb[1], SCALE)
        dhi = Fraction(sx[1] - sb[0], SCALE)
        if dhi <= 0:
            return 0
        value = max(dlo * dlo, dhi * dhi)
        return max(0, ceil_scaled(value))

    def upper_scaled(self, lo, hi):
        return sum((self.phi_upper_scaled(c, lo, hi) for c in self.cells), 0)

    def point_lower_scaled(self, kappa_int, g_ints):
        """Directed lower bound at one atom and one feasible g per cell."""
        kappa = Fraction(kappa_int, SCALE)
        total = 0
        for c, g_int in zip(self.cells, g_ints):
            g = Fraction(g_int, SCALE)
            assert 0 <= g_int < c["P"][0] * SCALE
            kl, kh = self.K_iv(c, kappa, kappa)
            omega_hi = ONE + self.q_hi * kappa
            T = self.J_lo * c["W"][0] * kl / omega_hi
            H = self.J_lo * c["W"][0] * c["h"][0] * (ONE - kh) / omega_hi
            buyer_lo = min(T * g, H)
            penalty_hi = (c["B"][1] * g / (c["P"][0] - g)) if g else ZERO
            # phi_i is nonnegative because g=0 is always feasible.
            value_lo = max(ZERO, buyer_lo - penalty_hi)
            total += floor_scaled(value_lo)
        return total

    def feasible_point(self, cells, kappa, p, q, J):
        """Choose scaled rational kappa and g values from the diagnostic."""
        _, g_values = reopt_float(cells, kappa, p, q, J, with_g=True)
        kappa_int = min(SCALE, max(0, int(kappa * SCALE)))
        g_ints = []
        for (_, d), g in zip(cells, g_values):
            # Rounding down and clamping to directed lower cap/price bounds
            # makes this a feasible point, independently of float error.
            cap_lo_int = floor_scaled(d["cap"][0])
            price_lo_int = floor_scaled(d["P"][0])
            g_int = min(cap_lo_int, price_lo_int - 1,
                        max(0, int(g * SCALE)))
            g_ints.append(g_int)
        return kappa_int, g_ints


# ---------- output helpers ----------

def fixed_fraction(scaled_int):
    """Convert a scaled real integer to exact fixed units (U=1e9)."""
    return Fraction(scaled_int * U, SCALE)


def decimal_string(x, precision=80):
    from decimal import Decimal, getcontext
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


def diagnostic_records(cells, p, q, J, grid):
    p_f, q_f, J_f = float(p), float(q), float(J)
    reopt_x, reopt_y = grid_maximum(
        lambda x: reopt_float(cells, x, p_f, q_f, J_f), grid=grid)
    fixed_x, fixed_y = grid_maximum(
        lambda x: fixed_joint_float(cells, x, p_f, q_f, J_f), grid=grid)
    buyer_sep = 0.0
    penalty = 0.0
    for c, _ in cells:
        buyer_sep += c["W"] * J_f * c["rho"]
        penalty += c["B"] * c["g"] / (c["P"] - c["g"])
    separable_full = buyer_sep - penalty
    return {
        "buyer_separable_fixed_g": buyer_sep,
        "seller_penalty_fixed_g": penalty,
        "separable_full_fixed_g": separable_full,
        "joint_full_fixed_g": fixed_y,
        "joint_full_fixed_g_kappa": fixed_x,
        "joint_full_reoptimized_g": reopt_y,
        "joint_full_reoptimized_g_kappa": reopt_x,
        "fixed_g_gap_B": separable_full - fixed_y,
        "reoptimization_giveback": reopt_y - fixed_y,
        "net_reduction_separable_to_reoptimized": separable_full - reopt_y,
    }, reopt_x


# ---------- adaptive global certificate ----------

def adaptive_certificate(cert, cells, p, q, J, diagnostic_kappa,
                         tol_fixed=5, max_iter=3000, initial_grid=32):
    p_f, q_f, J_f = float(p), float(q), float(J)
    diagnostic_value, _ = reopt_float(cells, diagnostic_kappa, p_f, q_f, J_f,
                                      with_g=True)
    kappa_int, g_ints = cert.feasible_point(cells, diagnostic_kappa, p, q, J)
    lower = cert.point_lower_scaled(kappa_int, g_ints)
    best_lower = lower
    best_kappa_int = kappa_int
    best_diagnostic = diagnostic_value
    tol_scaled = (int(tol_fixed) * SCALE + U - 1) // U
    heap = []
    counter = 0
    for j in range(initial_grid):
        lo = Fraction(j, initial_grid)
        hi = Fraction(j + 1, initial_grid)
        upper = cert.upper_scaled(lo, hi)
        heapq.heappush(heap, (-upper, counter, lo, hi, upper))
        counter += 1
    iterations = 0
    stopped = False
    while heap and iterations < max_iter:
        neg_upper, _, lo, hi, upper = heap[0]
        assert upper >= best_lower, (upper, best_lower)
        if upper - best_lower <= tol_scaled:
            stopped = True
            break
        heapq.heappop(heap)
        mid = (lo + hi) / 2
        # Improve the feasible lower bound if the diagnostic finds a better
        # point.  This is optional for soundness and only reduces work.
        mid_float = float(mid)
        mid_value, _ = reopt_float(cells, mid_float, p_f, q_f, J_f,
                                   with_g=True)
        if mid_value > best_diagnostic:
            mi, mg = cert.feasible_point(cells, mid_float, p, q, J)
            ml = cert.point_lower_scaled(mi, mg)
            if ml > best_lower:
                best_lower = ml
                best_kappa_int = mi
                best_diagnostic = mid_value
        for a, b in ((lo, mid), (mid, hi)):
            child_upper = cert.upper_scaled(a, b)
            heapq.heappush(heap, (-child_upper, counter, a, b, child_upper))
            counter += 1
        iterations += 1
    assert heap
    global_upper = -heap[0][0]
    assert global_upper >= best_lower
    point_upper = cert.upper_scaled(Fraction(best_kappa_int, SCALE),
                                    Fraction(best_kappa_int, SCALE))
    assert point_upper >= best_lower
    return {
        "stopped_at_requested_tolerance": stopped,
        "iterations": iterations,
        "intervals_evaluated": initial_grid + 2 * iterations,
        "initial_grid": initial_grid,
        "tolerance_fixed_units": tol_fixed,
        "upper": global_upper,
        "lower": best_lower,
        "gap": global_upper - best_lower,
        "lower_kappa_scaled": best_kappa_int,
        "point_upper": point_upper,
        "diagnostic_value_at_lower_point": best_diagnostic,
    }


# ---------- driver ----------

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--grid", type=int, default=12000)
    parser.add_argument("--initial-grid", type=int, default=32)
    parser.add_argument("--max-iter", type=int, default=3000)
    parser.add_argument("--tol-fixed", type=int, default=5)
    parser.add_argument("--diagnostic-only", action="store_true")
    args = parser.parse_args()

    cells, (p, k, L, r, q, J), _ = build_cells()
    ok, total, rhs, _ = integral_test(LEAF, N, mode="exp", early_stop=False)
    assert not ok and total - rhs == BASELINE_GAP_FIXED
    all_params = [cell_params(LEAF, i, N) for i in range(N)]
    opt_sum = sum(c["contrib"] for c in all_params if c["active"] == "opt")
    slope_sum = sum(c["contrib"] for c in all_params if c["active"] == "slope")
    assert opt_sum == OPT_SUM_FIXED
    print("leaf cells:", len(cells), "baseline gap:", total - rhs,
          "opt sum:", opt_sum, "slope sum:", slope_sum, flush=True)

    diagnostic, reopt_kappa = diagnostic_records(cells, p, q, J, args.grid)
    print("diagnostic (fixed units):", flush=True)
    for name, value in diagnostic.items():
        if name.endswith("kappa"):
            print(" ", name, value, flush=True)
        else:
            print(" ", name, value * U, flush=True)
    if args.diagnostic_only:
        return

    cert = DirectedCertificate(cells, p, q, J)
    result = adaptive_certificate(
        cert, cells, p, q, J, reopt_kappa,
        tol_fixed=args.tol_fixed, max_iter=args.max_iter,
        initial_grid=args.initial_grid)
    upper = result["upper"]
    lower = result["lower"]
    diagnostic_scaled = int(diagnostic["joint_full_reoptimized_g"] * SCALE)
    print("directed certificate:", flush=True)
    print("  stopped:", result["stopped_at_requested_tolerance"],
          "iterations:", result["iterations"],
          "intervals:", result["intervals_evaluated"], flush=True)
    print("  upper fixed:", decimal_string(fixed_fraction(upper)), flush=True)
    print("  lower fixed:", decimal_string(fixed_fraction(lower)), flush=True)
    print("  upper-lower fixed:", decimal_string(fixed_fraction(result["gap"])),
          flush=True)
    print("  upper-diagnostic fixed:",
          decimal_string(fixed_fraction(upper - diagnostic_scaled)), flush=True)
    print("  diagnostic-lower fixed:",
          decimal_string(fixed_fraction(diagnostic_scaled - lower)), flush=True)

    # This is an accounting comparison for the explicitly stated finite-cell
    # relaxation, not a claim that the midpoint cell relaxation has already
    # been proved to replace the inherited C++ cell integral.
    rigorous_replacement_gap = (BASELINE_GAP_FIXED + fixed_fraction(upper)
                                - OPT_SUM_FIXED)
    diagnostic_replacement_gap = (BASELINE_GAP_FIXED
                                  + diagnostic["joint_full_reoptimized_g"] * U
                                  - OPT_SUM_FIXED)
    print("  relaxation-accounting leaf gap (rigorous upper):",
          decimal_string(rigorous_replacement_gap), flush=True)
    print("  relaxation-accounting leaf gap (diagnostic):",
          diagnostic_replacement_gap, flush=True)

    output = {
        "scope": "323 optimize-active cells; inherited mult/lam/cap weights; capmid BRIDGE kernel parameters; finite-cell relaxation, not a band-level or C++-replacement proof",
        "leaf": {
            "p": str(p), "k": str(k), "L": str(L), "r": str(r),
            "q": str(q), "J": str(J), "N": N,
            "baseline_total_fixed": total, "baseline_rhs_fixed": rhs,
            "baseline_gap_fixed": total - rhs,
            "optimize_sum_fixed": opt_sum, "slope_sum_fixed": slope_sum,
        },
        "diagnostic": {key: (value if key.endswith("kappa") else value * U)
                       for key, value in diagnostic.items()},
        "directed": {
            "scale": SCALE, "taylor_degree": TAYLOR_N,
            "stopped_at_requested_tolerance": result["stopped_at_requested_tolerance"],
            "iterations": result["iterations"],
            "intervals_evaluated": result["intervals_evaluated"],
            "tolerance_fixed_units": result["tolerance_fixed_units"],
            "upper": fixed_record(upper),
            "lower": fixed_record(lower),
            "upper_minus_lower": fixed_record(result["gap"]),
            "upper_minus_diagnostic": fixed_record(upper - diagnostic_scaled),
            "diagnostic_minus_lower": fixed_record(diagnostic_scaled - lower),
            "lower_kappa": str(Fraction(result["lower_kappa_scaled"], SCALE)),
            "point_upper": fixed_record(result["point_upper"]),
        },
        "relaxation_accounting": {
            "rigorous_upper_leaf_gap": decimal_string(rigorous_replacement_gap),
            "diagnostic_leaf_gap": diagnostic_replacement_gap,
            "rigorous_upper_reduction_from_opt_sum": decimal_string(
                OPT_SUM_FIXED - fixed_fraction(upper)),
            "diagnostic_reduction_from_opt_sum": (
                OPT_SUM_FIXED - diagnostic["joint_full_reoptimized_g"] * U),
            "warning": "Accounting only for the stated finite-cell relaxation; no inherited source or certificate was changed.",
        },
    }
    out = os.path.join(HERE, "joint_results.json")
    with open(out, "w") as handle:
        json.dump(output, handle, indent=1)
    print("wrote", out, flush=True)


if __name__ == "__main__":
    main()
