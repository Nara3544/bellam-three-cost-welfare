#!/usr/bin/env python3
"""Independent sanity checks for the directed continuous-cell pilot.

The calculus proofs are in README.md.  These checks test implementation
 directions on deterministic random instances, positive-part activation,
the scalar seller maximum, JSON arithmetic, and the recorded upper interval.
Only verification.json in this directory is written.
"""
import json
import math
import os
import random
from decimal import Decimal, getcontext
from fractions import Fraction

import joint_continuous as j

HERE = os.path.dirname(os.path.abspath(__file__))


def as_decimal(x):
    getcontext().prec = 90
    return Decimal(x.numerator) / Decimal(x.denominator)


def close_leq(a, b, tol=2e-10):
    return a <= b + tol * max(1.0, abs(a), abs(b))


def main():
    random.seed(20261219)
    box = j.box_data()
    indices = j.optimize_indices()
    with open(os.path.join(HERE, "results.json")) as handle:
        results = json.load(handle)
    checks = {}

    # Directed exponentials against high-precision Decimal, including signs.
    for _ in range(120):
        x = Fraction(random.randrange(-10000, 10001), 100000)
        lo, hi = j.exp_iv(x)
        xd = as_decimal(x)
        actual = xd.exp()
        assert as_decimal(lo) <= actual <= as_decimal(hi)
    checks["directed_exp"] = {"passed": True, "count": 120}

    # Full-box D/h/K/cap/J/q/width directions at actual parameter points.
    for _ in range(100):
        i = random.choice(indices)
        nsub = random.choice((1, 2, 4, 8))
        k = random.randrange(nsub)
        ylo = Fraction(i * nsub + k, j.N * nsub)
        yhi = Fraction(i * nsub + k + 1, j.N * nsub)
        env = j.make_envelope(box, ylo, yhi)
        # Choose independent convex combinations, hence points inside the box.
        def inside(key):
            lo, hi = box[key + "_lo"], box[key + "_hi"]
            w = Fraction(random.randrange(1001), 1000)
            return lo + (hi - lo) * w
        p, kk, L, r = (inside("p"), inside("k"), inside("L"), inside("r"))
        y = ylo + (yhi - ylo) * Fraction(random.randrange(1001), 1000)
        s = L * y
        klo = Fraction(random.randrange(1001), 2000)
        khi = min(Fraction(1), klo + Fraction(random.randrange(1001), 2000))
        kappa = klo + (khi - klo) * Fraction(random.randrange(1001), 1000)
        Klo, Khi = j.K_interval(env, klo, khi)

        pf, Lf, sf, kf = map(float, (p, L, s, kappa))
        qf = pf / (1.0 + float(r))
        Jf = pf * float(kk) - Lf
        Df = (1 + sf - pf * (-math.expm1(-sf / pf))) / (1 + sf) ** 2
        hf = pf * math.expm1((Lf - sf) / pf)
        Kf = max(0.0, 1.0 - math.exp(sf / pf) * (1.0 - kf))
        capf = pf * float(r) / (1.0 + float(r)) + sf
        assert close_leq(float(env["D_lo"]), Df) and close_leq(Df, float(env["D_hi"]))
        assert close_leq(float(env["h_lo"]), hf) and close_leq(hf, float(env["h_hi"]))
        assert close_leq(float(Klo), Kf) and close_leq(Kf, float(Khi))
        assert capf <= float(env["cap_hi"]) + 1e-12
        assert Jf <= float(box["J_hi"]) + 1e-12
        assert qf + 1e-12 >= float(box["q_lo"])
        assert float(L * (yhi - ylo)) <= float(env["width_hi"]) + 1e-15
        bridge_actual = float(box["price"]) * math.exp(float(kk)) * (1 + 1 / qf)
        assert float(box["sigma_bridge_lo"]) <= bridge_actual + 1e-12
    checks["full_box_envelopes"] = {"passed": True, "count": 100}

    # Activation and positive-part behavior, including both sides of kappa_act.
    for _ in range(60):
        p = float(box["p_lo"]) + random.random() * float(box["p_hi"] - box["p_lo"])
        L = float(box["L_lo"]) + random.random() * float(box["L_hi"] - box["L_lo"])
        s = random.random() * L
        activation = 1.0 - math.exp(-s / p)
        for kappa in (max(0.0, activation - 1e-10), activation,
                      min(1.0, activation + 1e-10), 0.0, 1.0):
            actual = max(0.0, 1.0 - math.exp(s / p) * (1.0 - kappa))
            if kappa < activation:
                assert actual == 0.0
            env = j.make_envelope(box, Fraction(s) / Fraction(L),
                                  Fraction(s) / Fraction(L))
            # Use a point envelope in s but the full p/L box; this is wider
            # than necessary and still must contain the actual value.
            klo = khi = Fraction(kappa).limit_denominator(10**12)
            Klo, Khi = j.K_interval(env, klo, khi)
            assert float(Klo) <= actual + 2e-9
            assert actual <= float(Khi) + 2e-9
    checks["positive_part_activation"] = {"passed": True, "count": 300}

    # Scalar capped seller maximum versus direct grid search.
    worst = 0.0
    for _ in range(60):
        P = 1.0 + random.random() * 20.0
        C = random.random() * P * 0.8
        B = random.random() * 2.0
        T = random.random() * 3.0
        H = random.random() * 2.0
        upper = float(j.phi_upper(Fraction(T), Fraction(H), Fraction(B),
                                  Fraction(P), Fraction(C)))
        brute = 0.0
        for n in range(1001):
            g = C * n / 1000
            brute = max(brute, min(T * g, H) - B * g / (P - g))
        assert upper + 2e-9 >= brute
        worst = max(worst, upper - brute)
    checks["scalar_seller_maximum"] = {"passed": True, "count": 60,
                                       "max_upper_minus_grid": worst}

    # JSON scaled-integer conversions and exact buyer budget.
    lower = results["exact_lower"]
    lower_scaled = int(lower["fixed"]["scaled_integer"])
    lower_fixed = Fraction(lower["fixed"]["fixed_units_exact"])
    assert lower_fixed == j.fixed_fraction(lower_scaled)
    upper = results["exact_upper"]
    upper_scaled = int(upper["fixed"]["scaled_integer"])
    upper_fixed = Fraction(upper["fixed"]["fixed_units_exact"])
    assert upper_fixed == j.fixed_fraction(upper_scaled)
    assert upper_fixed >= lower_fixed > j.old_upper_fixed()
    theta = [Fraction(x) for x in lower["theta"]]
    p, kk, L, r = theta
    q = p / (1 + r)
    J = p * kk - L
    kappa = Fraction(lower["kappa"])
    mass = Fraction(lower["atom_mass"])
    assert 0 <= kappa <= 1 and mass * (1 + q * kappa) == J
    assert Fraction(lower["budget_exact"]) == J == Fraction(lower["J_exact"])
    assert Fraction(lower["min_cap_margin"]) > 0
    A = Fraction(405, 100)
    S = 1 + p * (1 + kk)
    elo, ehi = j.exp_iv(kk)
    domain_first_hi = (1 + r) * ehi + p * (ehi - 1 - kk)
    domain_second_margin = p * (A * kk - 1) - (1 + A) * (1 + L)
    assert 30 <= S <= 32 and domain_first_hi <= 1 + A
    assert domain_second_margin >= 0 and J > 0 and r > 0 and L > 0
    excess = Fraction(results["old_finite_R"]["lower_minus_old_upper_fixed"]["exact"])
    assert excess == lower_fixed - j.old_upper_fixed() > 0
    checks["result_arithmetic_and_feasibility"] = {
        "passed": True, "excess_fixed": j.decimal_string(excess),
        "S": j.decimal_string(S),
        "bridge_first_lhs_upper": j.decimal_string(domain_first_hi),
        "bridge_second_margin": j.decimal_string(domain_second_margin),
    }

    # Recompute the recorded maximizing upper interval exactly from scratch.
    nsub = upper["subdivisions_per_original_cell"]
    envelopes = []
    for i in indices:
        for k in range(nsub):
            ylo = Fraction(i * nsub + k, j.N * nsub)
            yhi = Fraction(i * nsub + k + 1, j.N * nsub)
            envelopes.append(j.make_envelope(box, ylo, yhi))
    klo, khi = map(Fraction, upper["maximizing_kappa_interval"])
    recomputed = j.upper_sum_scaled(box, envelopes, klo, khi)
    assert recomputed == upper_scaled
    checks["recorded_upper_interval_replay"] = {
        "passed": True, "scaled_integer": str(recomputed),
        "kappa_interval": [str(klo), str(khi)],
    }

    old_reduction = (100 * (Fraction(j.OPT_SUM_FIXED) - j.old_upper_fixed())
                     / j.BASELINE_GAP_FIXED)
    lower_reduction = (100 * (Fraction(j.OPT_SUM_FIXED) - lower_fixed)
                       / j.BASELINE_GAP_FIXED)
    upper_reduction = (100 * (Fraction(j.OPT_SUM_FIXED) - upper_fixed)
                       / j.BASELINE_GAP_FIXED)
    assert lower_reduction < old_reduction
    assert upper_reduction <= lower_reduction
    checks["conditional_accounting"] = {
        "passed": True,
        "old_upper_reduction_percent": j.decimal_string(old_reduction),
        "continuous_reduction_at_most_percent": j.decimal_string(lower_reduction),
        "continuous_reduction_at_least_percent": j.decimal_string(upper_reduction),
    }

    out = {"n_cells": len(indices), "checks": checks}
    path = os.path.join(HERE, "verification.json")
    with open(path, "w") as handle:
        json.dump(out, handle, indent=1)
    print(json.dumps(out, indent=1))
    print("ALL CONTINUOUS-CELL SANITY CHECKS PASSED")
    print("wrote", path)


if __name__ == "__main__":
    main()
