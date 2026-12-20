#!/usr/bin/env python3
"""Pilot 1b: Factor Pi_D first, then clear only residual single-power denominators.

Key insight: 
  1 - F + der1 = [H_K + R] / (t * Pi_D)   where R = t * Pi_D * der1
  
Each term of R has denominator D_{j+1} (single power, after canceling
Pi_D/D_i against D_i * D_{j+1}^2). The LCM of {D_2,...,D_6} clears R.
So the full cleared polynomial is:
  Num = H_K * (D_2*D_3*D_4*D_5*D_6) + R * (D_2*D_3*D_4*D_5*D_6)
with denominator t * Pi_D * D_2 * ... * D_6 > 0 on the open cube.

This script:
  (a) Builds the cleared polynomial as a Poly DAG (no expansion)
  (b) Computes exact per-variable degrees via finite differences
  (c) Verifies the identity against slack_check.Evaluation at CENTER
      and off-center probes
  (d) Checks Bernstein guard feasibility
"""
import sys
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions")

from fractions import Fraction as Q
from math import prod, comb

from slack_check import Profile, Evaluation, rounded_center, full_center
from slack_polynomial import Poly, product

M = 7


def build_quantities_poly(m=M):
    """Build all basic quantities as Poly DAG nodes."""
    a = [Poly.var(i) for i in range(m)]
    s = Poly.var(m)
    x = Poly.const(1) - s
    one = Poly.const(1)

    P = [one]
    for u in a:
        P.append(P[-1] * (one - u))
    q = P[m]

    W, D, Z = [], [], []
    running = Poly.const(0)
    for j in range(m):
        D.append(s + running)
        W.append(a[j] * x)
        running = running + W[-1]
        Z.append(s + running)

    Mconst = one - q * (one + running)
    return dict(a=a, s=s, x=x, one=one, P=P, q=q, W=W, D=D, Z=Z, M=Mconst)


def build_Lambda(Q_, k_prime, t, m=M):
    """Lambda_j = t*q*L_j as Poly DAG."""
    a, q, Z, Mconst = Q_["a"], Q_["q"], Q_["Z"], Q_["M"]
    Lambda = [t * Mconst]
    for j in range(1, m):
        Lambda.append(Lambda[-1] * (Q_["one"] - a[j - 1])
                      + q * k_prime * a[j - 1] * Z[j - 1])
    return Lambda


def build_H_K(Q_, k_prime, t, m=M):
    """H_K = Pi_D * t * (1-F) as Poly DAG (same as slack_polynomial.build_factored)."""
    a, q, W, D, Z = Q_["a"], Q_["q"], Q_["W"], Q_["D"], Q_["Z"]
    Mconst, one = Q_["M"], Q_["one"]

    L = t * Mconst
    R = [W[0] * L]
    forced = one * t
    for j in range(m):
        forced = forced - q * k_prime * W[j] * (one + sum(a[:j], Poly.const(0)))
        if j < m - 1:
            U = L * a[j] * sum(W[j + 1:], Poly.const(0))
            L = L * (one - a[j]) + q * k_prime * a[j] * Z[j]
            R.append(U + W[j + 1] * L)
    H = forced
    E = one
    for j in range(m):
        H = H * D[j] + E * R[j]
        E = E * D[j]
    return H


def build_R(Q_, Lambda, k_prime, t, m=M):
    """R = t * Pi_D * der1 as Poly DAG (rational: has D_{j+1} denominators).

    Returns (numerator_terms, denominator_factors) where:
      R = sum_i num_i / den_i
    Each den_i is a single D_{j+1} factor.
    """
    a, x, W, D, Z = Q_["a"], Q_["x"], Q_["W"], Q_["D"], Q_["Z"]
    one = Q_["one"]

    pi_d = product(D)

    terms = []  # list of (numerator_poly, denominator_D_index)
    for i in range(3, m + 1):
        for j in range(1, i - 1):
            # H_ij = prod_{l=j+1}^{i-1} (1-a_l)
            H_ij = one
            for ell in range(j, i - 1):
                H_ij = H_ij * (one - a[ell])
            b_ij = a[j - 1] * x * (one - H_ij)

            # Pi_D / (D_i * D_{j+1}^2) = (prod_{r != i, r != j+1} D_r) / D_{j+1}
            # So the term is:
            # W_i * b_ij^2 * Lambda_{j-1} * (prod_{r != i, r != j+1} D_r) / D_{j+1}
            num = W[i - 1] * b_ij * b_ij * Lambda[j - 1]
            for r in range(1, m + 1):
                if r != i and r != j + 1:
                    num = num * D[r - 1]
            # denominator is D_{j+1} (1-indexed j+1, 0-indexed j)
            terms.append((num, j))  # j is 0-indexed: D[j] = D_{j+1}

    return terms


def build_cleared_numerator(Q_, Lambda, H_K, k_prime, t, m=M):
    """Build Num = H_K * clearing + R * clearing where clearing = D_2*...*D_6.

    Returns the Poly DAG for the full cleared numerator.
    """
    D = Q_["D"]

    # Clearing factor: D_2 * D_3 * D_4 * D_5 * D_6 (1-indexed)
    # 0-indexed: D[1] * D[2] * D[3] * D[4] * D[5]
    clearing = product(D[1:6])  # D_2..D_6 (0-indexed 1..5)

    # H_K * clearing
    num = H_K * clearing

    # R * clearing: each term has denominator D_{j+1} (0-indexed D[j])
    # clearing / D[j] = prod_{r in {1..5}, r != j} D[r]
    r_terms = build_R(Q_, Lambda, k_prime, t, m)
    for num_poly, denom_idx in r_terms:
        # clearing / D[denom_idx]
        c_over_d = Q_["one"]
        for r in range(1, 6):  # 0-indexed 1..5 = D_2..D_6
            if r != denom_idx:
                c_over_d = c_over_d * D[r]
        num = num + num_poly * c_over_d

    return num, clearing


def compute_degrees(poly, m=M, num_probes=None):
    """Compute per-variable degrees via exact finite differences.

    For each variable v_k, the degree is the largest d such that the
    (d+1)-th finite difference is nonzero. We probe with enough points.
    """
    if num_probes is None:
        num_probes = 25  # enough for degrees up to 24

    degrees = []
    for k in range(m + 1):
        # Fix all other variables at distinct prime-ish values
        base_vals = [Q(1, 2 + i * 3) for i in range(m + 1)]
        # Evaluate at num_probes+1 points along variable k
        vals = []
        for probe in range(num_probes + 1):
            test_vals = list(base_vals)
            test_vals[k] = Q(1, 2 + probe * 7 + k)
            vals.append(poly.eval(tuple(test_vals)))

        # Compute finite differences until they vanish
        diffs = vals
        degree = 0
        for d in range(1, num_probes + 1):
            diffs = [diffs[i + 1] - diffs[i] for i in range(len(diffs) - 1)]
            if all(v == 0 for v in diffs):
                degree = d - 1
                break
            degree = d
        degrees.append(degree)

    return tuple(degrees)


def tensor_size(deg):
    return prod(d + 1 for d in deg)


def bernstein_guard(deg):
    return prod(max(comb(n, i) for i in range(n + 1)) for n in deg)


def main():
    print("=== Pilot 1b: Factor Pi_D first, clear residual D_2..D_6 ===")
    print()

    k_prime, t = 454, 100  # K = 4.54

    # Build the Poly DAG
    print("Building Poly DAG...")
    Q_ = build_quantities_poly(M)
    Lambda = build_Lambda(Q_, k_prime, t, M)
    H_K = build_H_K(Q_, k_prime, t, M)
    cleared_num, clearing = build_cleared_numerator(Q_, Lambda, H_K, k_prime, t, M)
    print("  DAG built.")
    print()

    # Compute degrees
    print("Computing exact degrees via finite differences...")
    deg = compute_degrees(cleared_num, M)
    print(f"  Cleared numerator degrees: {deg}")
    ts = tensor_size(deg)
    guard = bernstein_guard(deg)
    print(f"  Tensor entries: {ts:,}")
    print(f"  int64: {ts * 8 / 1024**3:.4f} GiB, int32: {ts * 4 / 1024**3:.4f} GiB")
    print(f"  Bernstein guard: {guard:.2e} vs 2^61={2**61:.2e}")
    print(f"  Guard passes: {guard < 2**61}")
    print()

    # Compare with baselines
    print("=== Comparison ===")
    baselines = [
        ("H_K (A1)", (9, 8, 7, 6, 5, 4, 3, 8)),
        ("P_K (SLACK der1)", (23, 20, 17, 14, 11, 8, 5, 22)),
        ("H_K * LCM (pilot 1)", (20, 17, 14, 11, 8, 5, 3, 19)),
        ("Cleared (pilot 1b)", deg),
    ]
    print(f"{'Polynomial':<25} {'Degrees':<25} {'Tensor':>15} {'Guard':>12} {'Pass?':>6}")
    print("-" * 90)
    for name, d in baselines:
        ts2 = tensor_size(d)
        g2 = bernstein_guard(d)
        pass_str = "YES" if g2 < 2**61 else "NO"
        print(f"{name:<25} {str(d):<25} {ts2:>15,} {g2:>12.2e} {pass_str:>6}")
    print()

    # Verify identity at CENTER and off-center probes
    print("=== Identity verification ===")
    test_points = [
        ("rounded CENTER", rounded_center()),
        ("full CENTER", full_center()),
        ("probe 1", Profile([Q(v, 100) for v in (2, 3, 4, 5, 6, 7, 8)], Q(4, 5))),
        ("probe 2", Profile([Q(v, 100) for v in (8, 7, 6, 5, 4, 3, 2)], Q(9, 10))),
        ("probe 3", Profile([Q(v, 1000) for v in (20, 35, 50, 65, 80, 95, 110)], Q(17, 20))),
    ]

    for name, p in test_points:
        values = tuple(p.a) + (p.s,)
        K = Q(k_prime, t)

        # Reference: exact rational evaluation
        ev = Evaluation(p, K, max_depth=1, exact_depth=0)
        pi_d = prod(p.D)
        # cleared denominator: t * Pi_D * D_2 * ... * D_6
        clearing_val = prod(p.D[1:6])  # D_2..D_6 (0-indexed 1..5)
        denom = t * pi_d * clearing_val

        # Our cleared numerator
        num_val = cleared_num.eval(values)

        # Reference: t * Pi_D * clearing * (1 - F + der1)
        ref_val = denom * (1 - ev.forced + ev.der1)

        match = (num_val == ref_val)
        print(f"  {name}: num={float(num_val):.6e} ref={float(ref_val):.6e} match={match}")
        assert match, f"Identity failed at {name}"

        # Also check sign of improved residual
        improved = 1 - ev.forced + ev.der1
        print(f"    1-F+der1 = {float(improved):.6e} (sign: {'+' if improved > 0 else '-'})")

    print()
    print("PASS: all identity checks")

    # Now check at multiple K values
    print()
    print("=== Sign check at various K (rounded CENTER) ===")
    p = rounded_center()
    values = tuple(p.a) + (p.s,)
    for kp, tt in [(907, 200), (454, 100), (4543, 1000), (204903, 45097), (454361, 100000)]:
        K = Q(kp, tt)
        ev = Evaluation(p, K, max_depth=1, exact_depth=0)
        improved = 1 - ev.forced + ev.der1
        # Rebuild for this K
        Q2 = build_quantities_poly(M)
        Lam2 = build_Lambda(Q2, kp, tt, M)
        HK2 = build_H_K(Q2, kp, tt, M)
        cn2, _ = build_cleared_numerator(Q2, Lam2, HK2, kp, tt, M)
        num_val = cn2.eval(values)
        pi_d = prod(p.D)
        clearing_val = prod(p.D[1:6])
        denom = tt * pi_d * clearing_val
        # num_val / denom should equal improved
        ratio = num_val / denom
        match = (ratio == improved)
        print(f"  K={kp}/{tt}={float(K):.6f}: 1-F+der1={float(improved):+.6e} "
              f"num/denom match={match}")
        assert match

    print()
    print("PASS: all K-value checks")


if __name__ == "__main__":
    main()
