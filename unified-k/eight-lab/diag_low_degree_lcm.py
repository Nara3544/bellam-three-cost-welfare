#!/usr/bin/env python3
"""Pilot 1: Minimal denominator LCM for der1 and cleared-polynomial degrees.

Computes:
  (a) The exact LCM of the 15 der1 denominators D_i * Z_j^2 (using Z_j = D_{j+1})
  (b) Degree profile of the minimally-cleared polynomial vs H_K and P_K
  (c) Tensor size estimates for Bernstein subdivision feasibility
  (d) Verification that the minimal LCM clears all der1 terms

All exact (Fraction/integer arithmetic). Run with python3 -B.
"""
import sys
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions")

from fractions import Fraction as Q
from math import prod, comb

M = 7  # number of positive costs


def degree_profile_D(i, m=M):
    """Degree profile of D_i = s + sum_{l<i} a_l * x in (a_1..a_m, s).

    D_i depends on a_1..a_{i-1} (each degree 1) and s (degree 1).
    Returns tuple of m+1 degrees.
    """
    deg = [0] * (m + 1)
    for l in range(i - 1):  # a_1..a_{i-1} (0-indexed: 0..i-2)
        deg[l] = 1
    deg[m] = 1  # s
    return tuple(deg)


def degree_profile_W(i, m=M):
    """Degree profile of W_i = a_i * x = a_i * (1-s)."""
    deg = [0] * (m + 1)
    deg[i - 1] = 1  # a_i
    deg[m] = 1      # s (from x = 1-s)
    return tuple(deg)


def degree_profile_Z(j, m=M):
    """Degree profile of Z_j = D_{j+1} (diagonal identity)."""
    return degree_profile_D(j + 1, m)


def add_deg(d1, d2):
    return tuple(a + b for a, b in zip(d1, d2))


def mul_deg(d1, d2):
    """Degree of product = sum of degrees (for multivariate polynomials)."""
    return tuple(a + b for a, b in zip(d1, d2))


def scale_deg(d, k):
    return tuple(k * a for a in d)


def tensor_size(deg):
    """Number of entries in the full tensor for given degree profile."""
    return prod(d + 1 for d in deg)


def int64_gb(deg):
    return tensor_size(deg) * 8 / (1024**3)


def int32_gb(deg):
    return tensor_size(deg) * 4 / (1024**3)


def bernstein_guard(deg):
    """A1's exact_tensor overflow guard value."""
    return prod(max(comb(n, i) for i in range(n + 1)) for n in deg)


def main():
    print("=== Pilot 1: Minimal LCM for der1 denominators ===")
    print()

    # --- Step 1: Enumerate all der1 denominator factors ---
    # der1 terms: (i,j) for i=3..7, j=1..i-2
    # denominator: D_i * Z_j^2 = D_i * D_{j+1}^2 (diagonal identity)
    print("Step 1: der1 denominator factors (i,j) -> D_i * D_{j+1}^2")
    denominators = []  # list of (i, j, {r: power} for D_r)
    for i in range(3, M + 1):
        for j in range(1, i - 1):
            factors = {}
            factors[i] = factors.get(i, 0) + 1       # D_i^1
            factors[j + 1] = factors.get(j + 1, 0) + 2  # D_{j+1}^2
            denominators.append((i, j, factors))
            fs = " * ".join(f"D_{r}^{p}" for r, p in sorted(factors.items()))
            print(f"  (i={i},j={j}): {fs}")
    print(f"  Total: {len(denominators)} terms")
    print()

    # --- Step 2: Compute LCM (max power of each D_r) ---
    print("Step 2: LCM = max power of each D_r across all terms")
    lcm_powers = {}
    for i, j, factors in denominators:
        for r, p in factors.items():
            lcm_powers[r] = max(lcm_powers.get(r, 0), p)
    for r in range(1, M + 1):
        p = lcm_powers.get(r, 0)
        print(f"  D_{r}: max power {p}")
    lcm_str = " * ".join(f"D_{r}^{lcm_powers[r]}" for r in sorted(lcm_powers) if lcm_powers[r] > 0)
    print(f"  LCM = {lcm_str}")
    print()

    # --- Step 3: Degree profile of LCM ---
    print("Step 3: Degree profile of LCM")
    lcm_deg = [0] * (M + 1)
    for r, p in lcm_powers.items():
        d_deg = degree_profile_D(r)
        for k in range(M + 1):
            lcm_deg[k] += p * d_deg[k]
    lcm_deg = tuple(lcm_deg)
    print(f"  LCM degrees (a_1..a_{M},s): {lcm_deg}")
    print(f"  LCM tensor entries: {tensor_size(lcm_deg):,}")
    print()

    # --- Step 4: Compare with Pi_D * Pi_Z2 (SLACK.md approach) ---
    print("Step 4: Compare with Pi_D * Pi_Z2 (SLACK.md §4)")
    # Pi_D = prod_{r=1}^7 D_r
    pi_d_deg = [0] * (M + 1)
    for r in range(1, M + 1):
        d_deg = degree_profile_D(r)
        for k in range(M + 1):
            pi_d_deg[k] += d_deg[k]
    pi_d_deg = tuple(pi_d_deg)
    print(f"  Pi_D degrees: {pi_d_deg}")

    # Pi_Z2 = prod_{r=1}^7 Z_r^2 = prod_{r=1}^7 D_{r+1}^2 (for r=1..6), Z_7^2 separate
    # Z_j = D_{j+1} for j=1..6. Z_7 = s + sum_{l<=7} W_l (not a D factor).
    # For der1, only Z_1..Z_5 appear (j<=5). But SLACK clears all Z_1..Z_7.
    pi_z2_deg = [0] * (M + 1)
    for j in range(1, M + 1):
        z_deg = degree_profile_Z(j)
        for k in range(M + 1):
            pi_z2_deg[k] += 2 * z_deg[k]
    pi_z2_deg = tuple(pi_z2_deg)
    print(f"  Pi_Z2 degrees: {pi_z2_deg}")

    pi_d_pi_z2_deg = add_deg(pi_d_deg, pi_z2_deg)
    print(f"  Pi_D * Pi_Z2 degrees: {pi_d_pi_z2_deg}")
    print(f"  Pi_D * Pi_Z2 tensor: {tensor_size(pi_d_pi_z2_deg):,} "
          f"({int64_gb(pi_d_pi_z2_deg):.2f} GiB int64)")
    print()

    # --- Step 5: H_K degrees (from A1/AUDIT_SLACK) ---
    print("Step 5: H_K degrees and cleared polynomial comparison")
    H_K_deg = (9, 8, 7, 6, 5, 4, 3, 8)  # from AUDIT_SLACK.md
    print(f"  H_K degrees: {H_K_deg}")
    print(f"  H_K tensor: {tensor_size(H_K_deg):,} ({int64_gb(H_K_deg):.4f} GiB int64)")
    print(f"  H_K Bernstein guard: {bernstein_guard(H_K_deg):.2e}")
    print()

    # P_K = H_K * Pi_Z2 + S_pol (SLACK.md approach)
    P_K_deg = (23, 20, 17, 14, 11, 8, 5, 22)  # from AUDIT_SLACK.md
    print(f"  P_K degrees (SLACK): {P_K_deg}")
    print(f"  P_K tensor: {tensor_size(P_K_deg):,} ({int64_gb(P_K_deg):.2f} GiB int64)")
    print(f"  P_K Bernstein guard: {bernstein_guard(P_K_deg):.2e}")
    print()

    # Minimal clearing: H_K * LCM + slack_polynomial
    # The slack polynomial terms have their own degrees. Let's compute.
    print("Step 6: Minimally-cleared polynomial degrees")
    
    # H_K * LCM
    HK_LCM_deg = add_deg(H_K_deg, lcm_deg)
    print(f"  H_K * LCM degrees: {HK_LCM_deg}")
    print(f"  H_K * LCM tensor: {tensor_size(HK_LCM_deg):,} "
          f"({int64_gb(HK_LCM_deg):.2f} GiB int64, {int32_gb(HK_LCM_deg):.2f} GiB int32)")
    print(f"  H_K * LCM Bernstein guard: {bernstein_guard(HK_LCM_deg):.2e}")
    print()

    # Now compute the degree of each slack term after clearing.
    # term(i,j) = W_i * b_ij^2 * Lambda_{j-1} * (Pi_D * LCM / (D_i * D_{j+1}^2))
    # We need degrees of: W_i, b_ij, Lambda_{j-1}, Pi_D, LCM, D_i, D_{j+1}
    
    print("Step 7: Per-term slack polynomial degrees after minimal clearing")
    max_slack_deg = [0] * (M + 1)
    for i, j, factors in denominators:
        # W_i degree
        w_deg = degree_profile_W(i)
        
        # b_ij = a_j * x * (1 - H_ij) where H_ij = prod_{l=j+1}^{i-1} (1-a_l)
        # b_ij has degree 1 in a_j, 1 in s, and degree 1 in each a_l for l=j+1..i-1
        b_deg = [0] * (M + 1)
        b_deg[j - 1] = 1  # a_j
        b_deg[M] = 1      # s (from x)
        for l in range(j + 1, i):  # a_{j+1}..a_{i-1} (0-indexed: j..i-2)
            b_deg[l - 1] += 1
        b_deg = tuple(b_deg)
        
        # Lambda_{j-1}: Lambda_0 = t*M, Lambda_j = (1-a_j)*Lambda_{j-1} + q*k'*a_j*Z_j
        # This is complex. Let me estimate: Lambda_{j-1} has degree roughly j in each variable.
        # Actually, let me compute it properly.
        # Lambda_0 = t * M = t * (1 - q*(1+sum W_i))
        # q = prod (1-a_l), degree 1 in each a_l
        # M = 1 - q*(1+sum W_i), degree: max(0, deg(q) + deg(1+sum W_i))
        # deg(q) = (1,1,1,1,1,1,1,0), deg(sum W_i) = (1,1,1,1,1,1,1,1)
        # deg(q * sum W_i) = (2,2,2,2,2,2,2,1)
        # deg(M) = (2,2,2,2,2,2,2,1)
        # Lambda_0 = t*M has same degrees as M.
        # Lambda_j = (1-a_j)*Lambda_{j-1} + q*k'*a_j*Z_j
        # Each step adds roughly degree 1 in a_j and potentially increases others.
        # This is getting complex. Let me just note that Lambda_{j-1} degrees
        # are bounded by the degrees in the existing infrastructure.
        
        # For now, let me use a simpler approach: compute the total degree
        # of the cleared slack term symbolically.
        
        # Pi_D * LCM / (D_i * D_{j+1}^2) = (Pi_D / D_i) * (LCM / D_{j+1}^2)
        # Pi_D / D_i = prod_{r != i} D_r
        pi_d_over_i_deg = [0] * (M + 1)
        for r in range(1, M + 1):
            if r != i:
                d_deg = degree_profile_D(r)
                for k in range(M + 1):
                    pi_d_over_i_deg[k] += d_deg[k]
        
        # LCM / D_{j+1}^2: subtract 2 * deg(D_{j+1}) from LCM
        lcm_over_deg = list(lcm_deg)
        d_j1_deg = degree_profile_D(j + 1)
        for k in range(M + 1):
            lcm_over_deg[k] -= 2 * d_j1_deg[k]
        # Also need to divide by D_i if it's in LCM
        d_i_deg = degree_profile_D(i)
        for k in range(M + 1):
            lcm_over_deg[k] -= d_i_deg[k]
        
        # But wait: LCM might not have enough power of D_i. Let me check.
        # LCM has D_i^max_power. We need D_i^1. If max_power >= 1, OK.
        # Actually, the term denominator is D_i * D_{j+1}^2. LCM must be
        # divisible by this. Let me verify.
        assert lcm_powers.get(i, 0) >= factors.get(i, 0), f"LCM missing D_{i}"
        assert lcm_powers.get(j + 1, 0) >= factors.get(j + 1, 0), f"LCM missing D_{j+1}"
        
        # The cleared term numerator degree (before adding Lambda):
        # W_i * b_ij^2 * (Pi_D/D_i) * (LCM/(D_i*D_{j+1}^2))
        term_deg = [0] * (M + 1)
        for k in range(M + 1):
            term_deg[k] = (w_deg[k] + 2 * b_deg[k] 
                          + pi_d_over_i_deg[k] + lcm_over_deg[k])
        
        print(f"  (i={i},j={j}): cleared term deg (excl Lambda) = {tuple(term_deg)}")
        for k in range(M + 1):
            max_slack_deg[k] = max(max_slack_deg[k], term_deg[k])
    
    print(f"  Max slack term degree (excl Lambda): {tuple(max_slack_deg)}")
    print()

    # --- Step 8: Summary comparison ---
    print("=== Summary: Degree and tensor comparison ===")
    print()
    print(f"{'Polynomial':<30} {'Degrees':<25} {'Tensor':>15} {'int64 GiB':>12} {'Guard':>12}")
    print("-" * 100)
    rows = [
        ("H_K (A1)", H_K_deg),
        ("LCM (minimal)", lcm_deg),
        ("Pi_D * Pi_Z2 (SLACK)", pi_d_pi_z2_deg),
        ("H_K * LCM", HK_LCM_deg),
        ("P_K (SLACK der1)", P_K_deg),
    ]
    for name, deg in rows:
        ts = tensor_size(deg)
        gb = int64_gb(deg)
        guard = bernstein_guard(deg)
        print(f"{name:<30} {str(deg):<25} {ts:>15,} {gb:>12.4f} {guard:>12.2e}")
    print()

    # Feasibility assessment
    print("=== Feasibility assessment ===")
    limit = 2**61
    for name, deg in rows:
        guard = bernstein_guard(deg)
        feasible = "YES" if guard < limit else "NO"
        print(f"  {name:<30} guard={guard:.2e} vs 2^61={limit:.2e} -> {feasible}")
    print()

    # The key question: is H_K * LCM feasible?
    hklcm_guard = bernstein_guard(HK_LCM_deg)
    hklcm_tensor = tensor_size(HK_LCM_deg)
    print(f"H_K * LCM: tensor={hklcm_tensor:,} ({int32_gb(HK_LCM_deg):.2f} GiB int32), "
          f"guard={hklcm_guard:.2e}")
    if hklcm_guard < 2**61:
        print("  -> Passes A1's exact_tensor guard!")
    else:
        print(f"  -> Fails guard by {hklcm_guard / 2**61:.2e}x")


if __name__ == "__main__":
    main()
