#!/usr/bin/env python3
"""Independent sanity checks for joint_seller_buyer.py.

The global upper bound is produced by joint_seller_buyer.py's directed
interval calculation.  This script checks the scalar seller maximization
against brute force, checks directed upper/lower directions at deterministic
points and intervals, checks integer-square-root enclosures, and compares
the quantized envelope with an unquantized rational envelope on samples.
It writes only verification_results.json in this directory.
"""
import json
import math
import os
import random
from fractions import Fraction

import joint_seller_buyer as j
from diagnose_cells import cell_params
from decay_valid import U, LEAF


def slow_cell(i, p, L):
    dc = next(c for c in j.extract_cells()[0] if c["i"] == i)
    cp = cell_params(LEAF, i, j.N)
    s = dc["s_frac"]
    return {
        "e": j.exp_iv(s / p),
        "h": j.iv_mul(j.pt(p), j.iv_sub(j.exp_iv((L - s) / p), j.pt(j.ONE))),
        "W": j.pt(Fraction(cp["mult"], U)),
        "B": j.pt(Fraction(cp["mult"] * cp["lam"], U * U)),
        "P": j.pt(Fraction(cp["P"], U)),
        "cap": j.pt(Fraction(cp["cap"], U)),
    }


def slow_phi(cert, c, q, J, lo, hi):
    kl, kh = cert.K_iv(c, lo, hi)
    if kh <= 0:
        return Fraction(0)
    omega = 1 + q * lo
    T = J * c["W"][1] * kh / omega
    H = J * c["W"][1] * c["h"][1] * (1 - kl) / omega
    B, P, cap = c["B"][0], c["P"][1], c["cap"][1]
    if T <= 0 or H <= 0 or T * P <= B:
        return Fraction(0)
    gbar = min(cap, H / T)
    if gbar <= 0:
        return Fraction(0)
    if T - B * P / (P - gbar) ** 2 >= 0:
        return T * gbar - B * gbar / (P - gbar)
    sx = j.sqrt_iv_scaled(P * T)
    sb = j.sqrt_iv_scaled(B)
    dlo = Fraction(sx[0] - sb[1], j.SCALE)
    dhi = Fraction(sx[1] - sb[0], j.SCALE)
    return max(Fraction(0), dlo * dlo, dhi * dhi)


def main():
    cells, (p, k, L, r, q, J), _ = j.build_cells()
    assert len(cells) == 323
    cert = j.DirectedCertificate(cells, p, q, J)
    pf, qf, Jf = float(p), float(q), float(J)
    random.seed(20261219)
    results = {"n_cells": len(cells), "checks": {}}

    # Scalar maximization versus a direct grid over the capped g interval.
    worst = 0.0
    for _ in range(24):
        c, _ = random.choice(cells)
        kappa = random.random()
        value, _ = j.phi_float(c, kappa, pf, qf, Jf, with_g=True)
        K = max(0.0, 1.0 - c["e_ps"] * (1.0 - kappa))
        omega = 1.0 + qf * kappa
        T = Jf * c["W"] * K / omega
        H = Jf * c["W"] * c["h"] * (1.0 - K) / omega
        brute = 0.0
        for n in range(1001):
            g = c["cap"] * n / 1000
            brute = max(brute, min(T * g, H) - c["B"] * g / (c["P"] - g))
        assert value + 1e-12 >= brute
        worst = max(worst, value - brute)
    results["checks"]["scalar_brute_force"] = {"passed": True,
                                                  "max_formula_minus_grid": worst}

    # Every directed interval upper must dominate diagnostic evaluations in
    # that interval.  These are sanity checks, not a substitute for the proof.
    intervals = [(Fraction(0), Fraction(1)),
                 (Fraction(129, 1000), Fraction(130, 1000)),
                 (Fraction(13323, 100000), Fraction(13324, 100000))]
    for _ in range(20):
        lo = random.random()
        hi = min(1.0, lo + random.random() * 0.08)
        intervals.append((Fraction(lo).limit_denominator(10**9),
                          Fraction(hi).limit_denominator(10**9)))
    for lo, hi in intervals:
        if hi < lo:
            lo, hi = hi, lo
        upper = cert.upper_scaled(lo, hi) / j.SCALE
        for x in (float(lo), float((lo + hi) / 2), float(hi)):
            diagnostic = j.reopt_float(cells, x, pf, qf, Jf)
            assert upper + 1e-12 >= diagnostic
    results["checks"]["directed_intervals"] = {"passed": True,
                                                  "n_intervals": len(intervals)}

    # Feasible point lower <= diagnostic <= directed point upper.
    kappa = 0.13323810900848349
    ki, gi = cert.feasible_point(cells, kappa, p, q, J)
    kp = Fraction(ki, j.SCALE)
    lower = cert.point_lower_scaled(ki, gi) / j.SCALE
    diagnostic = j.reopt_float(cells, float(kp), pf, qf, Jf)
    upper = cert.upper_scaled(kp, kp) / j.SCALE
    assert lower <= diagnostic + 1e-12 <= upper + 1e-12
    results["checks"]["point_directions"] = {"passed": True,
                                                "lower": lower,
                                                "diagnostic": diagnostic,
                                                "upper": upper}

    # Integer sqrt enclosures.
    for _ in range(100):
        x = Fraction(random.randrange(1, 10**8), random.randrange(1, 10**5))
        lo, hi = j.sqrt_iv_scaled(x)
        assert Fraction(lo * lo, j.SCALE * j.SCALE) <= x
        assert Fraction(hi * hi, j.SCALE * j.SCALE) >= x
    results["checks"]["sqrt_enclosures"] = {"passed": True, "n": 100}

    # Quantization must be outward relative to the same unquantized rational
    # envelope on deterministic samples.
    for i in (1725, 1800, 1900, 2000, 2047):
        raw = slow_cell(i, p, L)
        quantized = next(d for _, d in cells if d["i"] == i)
        lo, hi = Fraction(133, 1000), Fraction(134, 1000)
        slow = slow_phi(cert, raw, q, J, lo, hi)
        fast = Fraction(cert.phi_upper_scaled(quantized, lo, hi), j.SCALE)
        assert fast >= slow
    results["checks"]["unquantized_envelope_comparison"] = {"passed": True,
                                                               "n_cells": 5}

    # The joint value cannot exceed a separately reoptimized exact-rho sum.
    def rho(c, g):
        A = 1 + qf * (-math.expm1(-c["s"] / pf))
        return g * c["h"] / (A * g + (1 + qf) * c["h"])

    def value(c, g):
        return Jf * c["W"] * rho(c, g) - c["B"] * g / (c["P"] - g)

    separable = 0.0
    for c, _ in cells:
        lo, hi = 0.0, c["cap"]
        for _ in range(160):
            m1 = lo + (hi - lo) / 3
            m2 = hi - (hi - lo) / 3
            if value(c, m1) < value(c, m2):
                lo = m1
            else:
                hi = m2
        x = (lo + hi) / 2
        separable += max(value(c, x), value(c, 0), value(c, c["cap"]))
    joint = j.reopt_float(cells, kappa, pf, qf, Jf)
    assert joint <= separable + 1e-12
    results["checks"]["separable_reoptimized_dominance"] = {
        "passed": True, "joint_at_check_kappa_fixed": joint * U,
        "separable_fixed": separable * U,
    }

    out = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       "verification_results.json")
    with open(out, "w") as handle:
        json.dump(results, handle, indent=1)
    print(json.dumps(results, indent=1))
    print("ALL INDEPENDENT SANITY CHECKS PASSED")
    print("wrote", out)


if __name__ == "__main__":
    main()
