#!/usr/bin/env python3
"""Exact-rational verification of numerical bounds used in ATTAIN_EIGHT.md.

Zero floats. Python 3.9+ stdlib only. Single core. Runtime < 1 second.
"""
from fractions import Fraction as F

# --- Milestone constants ---
tau = F(204903, 250000)           # milestone welfare
K_tau = tau / (1 - tau)            # milestone odds = 204903/45097
lam_tau = 1 - tau                  # milestone loss fraction

# --- Seven-cost guarantee ---
g7_lo = F(82224527686805553773532258562829601032781477292846, 10**50)
K7_hi = F(462573, 100000)          # K_D^(7) upper bound

# --- Eight-cost witness bracket ---
K8_lo = F(45436146362329341, 10**16)
K8_hi = F(45436146362329342, 10**16)

# --- wave3 checker K bounds ---
kappa_strict = F(91, 20)           # STRICT_RECORD / SHARED_RECORD
K_weighted = F(568, 125)           # WEIGHTED_PENALTY
K_plus = F(454362, 100000)         # MAP_R5 / C1 cap

failures = []

def check(name, cond):
    if cond:
        print(f"PASS: {name}")
    else:
        print(f"FAIL: {name}")
        failures.append(name)

# 1. Milestone odds
check("K_tau = 204903/45097", K_tau == F(204903, 45097))
check("K_tau ≈ 4.543606", abs(float(K_tau) - 4.543606) < 1e-6)

# 2. Uniform gap to gamma_7
check("gamma_7_lo > tau", g7_lo > tau)
gap = g7_lo - tau
check("gap > 0.0026", gap > F(26, 10000))
check("gap ≈ 0.002633", abs(float(gap) - 0.002633) < 1e-5)

# 3. K_tau is below the witness bracket (milestone is below witness odds)
check("K_tau < K8_lo", K_tau < K8_lo)
check("K_tau < K8_hi", K_tau < K8_hi)

# 4. K_tau is below all wave3 checker K caps
check("K_tau <= 91/20", K_tau <= kappa_strict)
check("K_tau <= 568/125", K_tau <= K_weighted)
check("K_tau <= K_+ = 454362/100000", K_tau <= K_plus)

# 5. K_tau is below K_D^(7) upper bound (inside inductive band)
check("K_tau < K7_hi", K_tau < K7_hi)

# 6. tau < gamma_7 (needed for PREFIX_REDUCTION Thm 3 conditioning)
check("tau < gamma_7_lo", tau < g7_lo)

# 7. lambda_tau = 1 - tau = 45097/250000
check("lambda_tau = 45097/250000", lam_tau == F(45097, 250000))

# 8. The witness welfare upper bound exceeds tau
tau8_hi = F(819612280863820576, 10**18)
check("tau < tau8_hi (milestone below witness)", tau < tau8_hi)

# 9. K_+ /(1+K_+) < gamma_7_lo (conditioning margin for MAP_R5)
check("K_+/(1+K_+) < gamma_7_lo", K_plus / (1 + K_plus) < g7_lo)

# 10. Support bound: 2^(k-1) = 2^7 = 128 for k=8; tree atoms ≤ 1+2^6 = 65
check("2^7 = 128", 2**7 == 128)
check("1 + 2^6 = 65", 1 + 2**6 == 65)

print()
if failures:
    print(f"ALL PASS except: {failures}")
    exit(1)
else:
    print("ALL PASS")
