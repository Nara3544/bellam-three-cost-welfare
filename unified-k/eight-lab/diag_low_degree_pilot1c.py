#!/usr/bin/env python3
"""Pilot 1c: Exact degree computation via symbolic DAG + proper finite differences.

Two methods:
  (a) Symbolic DAG degree: recursive element-wise max(sum) on the Poly DAG.
      This is an UPPER bound (cancellations in add nodes can lower it).
  (b) Finite differences with equally-spaced integer probes.
      This gives the EXACT degree for generic fixed values of other variables.
"""
import sys
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions")

from fractions import Fraction as Q
from math import prod, comb

from slack_check import Profile, Evaluation, rounded_center
from slack_polynomial import Poly, product
from diag_low_degree_pilot1b import (build_quantities_poly, build_Lambda,
                                      build_H_K, build_cleared_numerator)

M = 7


def dag_degree(poly, m=M, memo=None):
    """Symbolic upper bound on per-variable degrees from DAG structure."""
    if memo is None:
        memo = {}
    key = id(poly)
    if key in memo:
        return memo[key]

    if poly.op == "const":
        result = (0,) * (m + 1)
    elif poly.op == "var":
        result = tuple(1 if i == poly.value else 0 for i in range(m + 1))
    elif poly.op == "neg":
        result = dag_degree(poly.args[0], m, memo)
    elif poly.op == "add":
        d1 = dag_degree(poly.args[0], m, memo)
        d2 = dag_degree(poly.args[1], m, memo)
        result = tuple(max(a, b) for a, b in zip(d1, d2))
    elif poly.op == "mul":
        d1 = dag_degree(poly.args[0], m, memo)
        d2 = dag_degree(poly.args[1], m, memo)
        result = tuple(a + b for a, b in zip(d1, d2))
    else:
        raise ValueError(poly.op)

    memo[key] = result
    return result


def exact_degree_finite_diff(poly, var_idx, m=M, max_degree=30):
    """Exact degree in variable var_idx via forward differences at integer points.

    Fixes other variables at generic rational values, evaluates at
    x = 0, 1, 2, ..., max_degree, and finds where forward differences vanish.
    """
    # Generic fixed values for other variables (distinct primes / small integers)
    base = [Q(1, 3 + 2 * i) for i in range(m + 1)]

    vals = []
    for x in range(max_degree + 2):
        test = list(base)
        test[var_idx] = Q(x)
        vals.append(poly.eval(tuple(test)))

    # Forward differences
    diffs = vals
    for d in range(1, max_degree + 2):
        diffs = [diffs[i + 1] - diffs[i] for i in range(len(diffs) - 1)]
        if all(v == 0 for v in diffs):
            return d - 1
    return max_degree + 1  # exceeds limit


def exact_degrees(poly, m=M, max_degree=30):
    """Exact per-variable degrees via finite differences."""
    return tuple(exact_degree_finite_diff(poly, k, m, max_degree)
                 for k in range(m + 1))


def tensor_size(deg):
    return prod(d + 1 for d in deg)


def bernstein_guard(deg):
    return prod(max(comb(n, i) for i in range(n + 1)) for n in deg)


def main():
    print("=== Pilot 1c: Exact degree computation ===")
    print()

    k_prime, t = 454, 100

    print("Building Poly DAG...")
    Q_ = build_quantities_poly(M)
    Lambda = build_Lambda(Q_, k_prime, t, M)
    H_K = build_H_K(Q_, k_prime, t, M)
    cleared_num, clearing = build_cleared_numerator(Q_, Lambda, H_K, k_prime, t, M)

    # Also build H_K alone for comparison
    print("Computing DAG degrees (upper bounds)...")
    dag_deg_HK = dag_degree(H_K, M)
    dag_deg_cleared = dag_degree(cleared_num, M)
    dag_deg_clearing = dag_degree(clearing, M)

    print(f"  H_K DAG degrees: {dag_deg_HK}")
    print(f"  clearing (D_2..D_6) DAG degrees: {dag_deg_clearing}")
    print(f"  cleared numerator DAG degrees: {dag_deg_cleared}")
    print()

    print("Computing exact degrees via finite differences (this may take a minute)...")
    exact_deg_HK = exact_degrees(H_K, M, max_degree=15)
    print(f"  H_K exact degrees: {exact_deg_HK}")

    exact_deg_cleared = exact_degrees(cleared_num, M, max_degree=30)
    print(f"  cleared numerator exact degrees: {exact_deg_cleared}")
    print()

    # Summary
    print("=== Summary ===")
    rows = [
        ("H_K (A1)", exact_deg_HK),
        ("H_K DAG upper bound", dag_deg_HK),
        ("cleared DAG upper bound", dag_deg_cleared),
        ("cleared exact", exact_deg_cleared),
        ("P_K (SLACK)", (23, 20, 17, 14, 11, 8, 5, 22)),
    ]
    print(f"{'Polynomial':<30} {'Degrees':<25} {'Tensor':>15} {'Guard':>12} {'Pass?':>6}")
    print("-" * 95)
    for name, d in rows:
        ts = tensor_size(d)
        g = bernstein_guard(d)
        pass_str = "YES" if g < 2**61 else "NO"
        print(f"{name:<30} {str(d):<25} {ts:>15,} {g:>12.2e} {pass_str:>6}")
    print()

    # The key question: what's the exact degree of the cleared numerator?
    # If it's close to H_K's degrees, we have a feasible certificate.
    print("=== Feasibility assessment ===")
    exact_ts = tensor_size(exact_deg_cleared)
    exact_guard = bernstein_guard(exact_deg_cleared)
    print(f"Cleared numerator exact: tensor={exact_ts:,} "
          f"({exact_ts * 4 / 1024**3:.4f} GiB int32), guard={exact_guard:.2e}")
    if exact_guard < 2**61:
        print("  -> PASSES Bernstein guard! Feasible for exact_tensor.")
    else:
        print(f"  -> FAILS guard by {exact_guard / 2**61:.2e}x")

    # Also check: what if we only clear a SUBSET of the D factors?
    # E.g., what if some der1 terms are dropped?
    print()
    print("=== Degree contribution analysis ===")
    # Build just H_K * clearing
    HK_clearing = H_K * clearing
    deg_HK_clearing = exact_degrees(HK_clearing, M, max_degree=20)
    print(f"  H_K * clearing exact degrees: {deg_HK_clearing}")
    ts_hk_c = tensor_size(deg_HK_clearing)
    g_hk_c = bernstein_guard(deg_HK_clearing)
    print(f"    tensor={ts_hk_c:,}, guard={g_hk_c:.2e}, pass={g_hk_c < 2**61}")


if __name__ == "__main__":
    main()
