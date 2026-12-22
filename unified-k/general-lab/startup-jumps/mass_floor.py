#!/usr/bin/env python3
"""Mass floor certification: what B can the H-check certify?

The FINITE_GAP mass check modifies verify_startup_length.py's reject
function to `return H>F(6,5)`.  The branch-and-bound then:
- Skips boxes where H > threshold (or infeasible)
- Subdivides boxes where H <= threshold
- FAILS if a box narrower than 1e-6 still has H <= threshold

PASS proves H > threshold on the domain (up to 1e-6 resolution).

The K-decay inequality needs B >= ~1.30 to close the [30,32] leaf.
This script determines the maximum certifiable threshold.

Run: python3 -B mass_floor.py
"""
from fractions import Fraction as F

K = F(501, 124)
L = 1 + K


def reject_mass(t, T, threshold):
    """Return True if box should be SKIPPED (H > threshold or infeasible).

    Matches the pattern: original reject returns True to skip.
    Mass check replacement: `return H>F(6,5)` skips when H > 6/5.
    Early infeasibility returns also skip (return True).
    """
    term = C = F(1)
    for j in range(1, 12):
        term *= t / j
        C += term
    h = max(C / 59, (C - 1 - t) / (K - t))
    z = T * (1 - h)
    if C > L * z or C >= L:
        return True  # infeasible, skip
    D = 1 + z - C / (2 * L) - C / (L * T)
    if D <= 0:
        return True  # infeasible, skip
    H = (C + C / D) / (L - C)
    return H > threshold  # skip if H > threshold, subdivide otherwise


def verify_mass(threshold, verbose=False):
    """Branch-and-bound: PASS if H > threshold everywhere (to 1e-6)."""
    todo = [(F(9, 40), F(11, 10))]
    n = 0
    min_H_seen = None
    while todo:
        t, T = todo.pop()
        n += 1
        if reject_mass(t, T, threshold):
            continue
        # H <= threshold at this point: need to subdivide
        # Record the H value for diagnostics
        term = C = F(1)
        for j in range(1, 12):
            term *= t / j
            C += term
        h = max(C / 59, (C - 1 - t) / (K - t))
        z = T * (1 - h)
        D = 1 + z - C / (2 * L) - C / (L * T)
        H = (C + C / D) / (L - C)
        if min_H_seen is None or H < min_H_seen:
            min_H_seen = H
        if T - t < F(1, 10**6):
            return False, n, min_H_seen, (t, T)
        m = (t + T) / 2
        todo.append((t, m))
        todo.append((m, T))
    return True, n, min_H_seen, None


def main():
    print("=== Mass floor certification for K-decay inequality ===")
    print()
    print("Branch-and-bound on H = (C+C/D)/(L-C) over [9/40,11/10]")
    print("PASS means H > threshold everywhere (to 1e-6 resolution)")
    print()

    print(f"{'threshold':>12} {'boxes':>10} {'result':>8} {'min_H_seen':>14} {'fail_at':>20}")
    print("-" * 70)

    results = {}
    for threshold_val in [1.2, 1.22, 1.24, 1.25, 1.26, 1.28, 1.30, 1.35, 1.40]:
        threshold = F(int(threshold_val * 100), 100)
        passed, n, min_H, fail_at = verify_mass(threshold)
        result = "PASS" if passed else "FAIL"
        min_str = f"{float(min_H):.10f}" if min_H is not None else "-"
        fail_str = f"[{float(fail_at[0]):.6f},{float(fail_at[1]):.6f}]" if fail_at else "-"
        print(f"{threshold_val:>12.2f} {n:>10} {result:>8} {min_str:>14} {fail_str:>20}")
        results[threshold_val] = passed

    print()
    print("=== Conclusion ===")
    max_pass = max((k for k, v in results.items() if v), default=None)
    if max_pass:
        print(f"Maximum certifiable threshold: B = {max_pass:.2f}")
        print(f"K-decay needs B >= ~1.30 to close the [30,32] leaf.")
        if max_pass >= 1.30:
            print("*** The mass check CAN certify the required floor! ***")
            print("*** The K-decay inequality closes the seam! ***")
        else:
            print(f"*** Gap: need 1.30, can certify {max_pass:.2f} ***")
            print("Additional improvement needed (e.g., better lower bound")
            print("on ∫(1-K)dQ, or combining with other inequalities).")
    else:
        print("Even B = 1.20 cannot be certified (unexpected).")


if __name__ == "__main__":
    main()
