#!/usr/bin/env python3
"""Pilot 3: Degree/margin trade-off for der1 term subsets.

The full der1 has 15 terms with denominators D_{j+1} for j=1..5.
Clearing all requires D_2*D_3*D_4*D_5*D_6 (degrees (14,12,10,8,6,4,3,13)).

By keeping only a subset of terms (those with j in some set J), we only
need to clear prod_{j in J} D_{j+1}, giving lower degree but weaker margin.

This script:
  (a) For each subset J of {1,2,3,4,5}, computes the cleared degree profile
  (b) Evaluates the margin at CENTER for each subset
  (c) Finds the best degree/margin trade-off
  (d) Computes the exact der1 root at CENTER (full precision)
"""
import sys
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions")

from fractions import Fraction as Q
from math import prod, comb
from itertools import combinations

from slack_check import Profile, Evaluation, rounded_center, full_center
from slack_polynomial import Poly, product
from diag_low_degree_pilot1b import (build_quantities_poly, build_Lambda,
                                      build_H_K)
from diag_low_degree_pilot1c import dag_degree, exact_degrees, tensor_size, bernstein_guard

M = 7


def build_R_subset(Q_, Lambda, k_prime, t, j_subset, m=M):
    """Build R using only terms with j in j_subset.

    Returns list of (numerator_poly, denominator_D_index) pairs.
    """
    a, x, W, D, Z = Q_["a"], Q_["x"], Q_["W"], Q_["D"], Q_["Z"]
    one = Q_["one"]

    terms = []
    for i in range(3, m + 1):
        for j in range(1, i - 1):
            if j not in j_subset:
                continue
            H_ij = one
            for ell in range(j, i - 1):
                H_ij = H_ij * (one - a[ell])
            b_ij = a[j - 1] * x * (one - H_ij)

            num = W[i - 1] * b_ij * b_ij * Lambda[j - 1]
            for r in range(1, m + 1):
                if r != i and r != j + 1:
                    num = num * D[r - 1]
            terms.append((num, j))  # denominator is D[j] = D_{j+1} (0-indexed)

    return terms


def build_cleared_subset(Q_, Lambda, H_K, k_prime, t, j_subset, m=M):
    """Build cleared numerator using only der1 terms with j in j_subset.

    Clearing factor = prod_{j in j_subset} D_{j+1} (0-indexed D[j]).
    """
    D = Q_["D"]
    one = Q_["one"]

    # Clearing factor
    clearing = one
    for j in j_subset:
        clearing = clearing * D[j]  # D[j] = D_{j+1} (0-indexed)

    # H_K * clearing
    num = H_K * clearing

    # R_subset * clearing
    r_terms = build_R_subset(Q_, Lambda, k_prime, t, j_subset, m)
    for num_poly, denom_idx in r_terms:
        c_over_d = one
        for j in j_subset:
            if j != denom_idx:
                c_over_d = c_over_d * D[j]
        num = num + num_poly * c_over_d

    return num, clearing


def der1_subset_value(p, K, j_subset):
    """Exact der1 value using only terms with j in j_subset."""
    ev = Evaluation(p, K, max_depth=1, exact_depth=0)
    total = Q(0)
    for i in range(3, p.m + 1):
        for j in range(1, i - 1):
            if j not in j_subset:
                continue
            H = Q(1)
            for ell in range(j, i - 1):
                H *= 1 - p.a[ell]
            B = p.a[j - 1] * p.x * (1 - H)
            total += (p.q * p.W[i - 1] * B * B * ev.L[j - 1]
                      / (p.D[i - 1] * p.Z[j - 1] ** 2))
    return total


def main():
    print("=== Pilot 3: Degree/margin trade-off for der1 subsets ===")
    print()

    k_prime, t = 454, 100  # K = 4.54
    K = Q(k_prime, t)

    center = rounded_center()
    full = full_center()

    # Full der1 value at CENTER for reference
    ev_center = Evaluation(center, K, max_depth=1, exact_depth=0)
    ev_full = Evaluation(full, K, max_depth=1, exact_depth=0)
    print(f"Full der1 at rounded CENTER, K=4.54: {float(ev_center.der1):.6e}")
    print(f"Full der1 at full CENTER, K=4.54: {float(ev_full.der1):.6e}")
    print(f"1-F at rounded CENTER: {float(1 - ev_center.forced):.6e}")
    print(f"1-F+der1 at rounded CENTER: {float(1 - ev_center.forced + ev_center.der1):.6e}")
    print()

    # Test all nonempty subsets of {1,2,3,4,5}
    print("=== Subset analysis ===")
    print(f"{'j-subset':<15} {'#terms':>7} {'clearing':<20} {'degrees':<25} "
          f"{'tensor':>12} {'guard':>10} {'pass?':>6} {'margin@C':>12}")
    print("-" * 120)

    results = []
    all_j = {1, 2, 3, 4, 5}

    for r in range(1, 6):
        for j_subset in combinations(sorted(all_j), r):
            j_set = set(j_subset)

            # Count terms
            n_terms = sum(1 for i in range(3, M + 1) for j in range(1, i - 1) if j in j_set)

            # Build cleared polynomial
            Q_ = build_quantities_poly(M)
            Lambda = build_Lambda(Q_, k_prime, t, M)
            H_K = build_H_K(Q_, k_prime, t, M)
            cleared, clearing = build_cleared_subset(Q_, Lambda, H_K, k_prime, t, j_set, M)

            # DAG degree (fast upper bound)
            deg = dag_degree(cleared, M)
            ts = tensor_size(deg)
            guard = bernstein_guard(deg)
            pass_str = "YES" if guard < 2**61 else "NO"

            # Margin at CENTER (exact)
            der1_sub = der1_subset_value(center, K, j_set)
            margin = 1 - ev_center.forced + der1_sub

            clearing_str = "*".join(f"D_{j+1}" for j in sorted(j_set))
            j_str = ",".join(str(j) for j in sorted(j_set))

            print(f"{j_str:<15} {n_terms:>7} {clearing_str:<20} {str(deg):<25} "
                  f"{ts:>12,} {guard:>10.2e} {pass_str:>6} {float(margin):>12.3e}")

            results.append((j_set, n_terms, deg, ts, guard, margin, der1_sub))

    print()

    # Find the best trade-offs
    print("=== Best trade-offs ===")
    print()

    # Filter to subsets that pass the guard
    feasible = [r for r in results if r[4] < 2**61]
    print(f"Feasible subsets (guard < 2^61): {len(feasible)}")

    # Sort by margin (descending)
    feasible.sort(key=lambda r: r[5], reverse=True)
    print()
    print("Top 5 by margin at CENTER (K=4.54):")
    for j_set, n_terms, deg, ts, guard, margin, der1_sub in feasible[:5]:
        j_str = ",".join(str(j) for j in sorted(j_set))
        print(f"  j={{{j_str}}}: margin={float(margin):.6e}, "
              f"degrees={deg}, tensor={ts:,}")

    # Sort by tensor size (ascending) among those with positive margin
    positive = [r for r in feasible if r[5] > 0]
    positive.sort(key=lambda r: r[3])
    print()
    print("Smallest tensor among positive-margin subsets:")
    for j_set, n_terms, deg, ts, guard, margin, der1_sub in positive[:5]:
        j_str = ",".join(str(j) for j in sorted(j_set))
        print(f"  j={{{j_str}}}: tensor={ts:,}, margin={float(margin):.6e}, "
              f"degrees={deg}")

    print()

    # Exact der1 root at CENTER
    print("=== Exact der1 root at CENTER ===")
    print()

    def der1_root(p, label):
        """Find the exact root of 1-F+der1 (affine in K)."""
        def value(K):
            ev = Evaluation(p, K, max_depth=1, exact_depth=0)
            return 1 - ev.forced + ev.der1
        v0 = value(Q(0))
        v1 = value(Q(8))
        assert v0 > 0 > v1, (label, float(v0), float(v1))
        root = 8 * v0 / (v0 - v1)
        print(f"  {label}: root = {float(root):.15f}")
        print(f"    exact: {root}")
        # Bracket at scale 10^12
        scale = 10**12
        lo = root.numerator * scale // root.denominator
        hi = -((-root.numerator * scale) // root.denominator)
        print(f"    bracket: [{lo}/{scale}, {hi}/{scale}]")
        return root

    root_rounded = der1_root(center, "rounded CENTER")
    root_full = der1_root(full, "full CENTER")

    print()
    print(f"A1 baseline: 907/200 = {float(Q(907,200)):.10f}")
    print(f"der1 root (rounded): {float(root_rounded):.10f}")
    print(f"der1 root (full): {float(root_full):.10f}")
    print(f"cut2 root (rounded, from SLACK.md): 4.543610211083")
    print(f"K* milestone: {float(Q(204903,45097)):.10f}")
    print()
    print(f"Upgrade over A1: {float(root_rounded - Q(907,200)):.10f} (rounded), "
          f"{float(root_full - Q(907,200)):.10f} (full)")
    print(f"Gap to cut2: {float(Q(4543610211083, 10**12) - root_rounded):.10f}")
    print(f"Gap to K*: {float(Q(204903,45097) - root_rounded):.10f}")


if __name__ == "__main__":
    main()
