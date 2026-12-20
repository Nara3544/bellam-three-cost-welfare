#!/usr/bin/env python3
"""Compare termwise vs mean-value floors for G = Pi_D*t*cut2 near CENTER.

Tests useful box widths at K=4.54 (227/50) and the milestone
K=204903/45097 (tau=819612/1000000).  For each width, reports:
  - exact G and H_K values at center
  - H_K mean-value floor on the box (O(r^2) proxy for OUTER's Bernstein
    min control, which also has O(r^2) error)
  - termwise floor, meanvalue2 floor for G
  - the combined acceptance: H_K_proxy + G_floor >= 0 ?
  - cost (seconds per box)

Run with python3 -B inner_compare.py (assertions enabled).
"""
import time
from fractions import Fraction as Q

from a2_hessian import CENTER
from slack_check import Profile, Evaluation, rounded_center, full_center
from inner_cut2_floor import (
    G_exact, H_K_exact, H_K_meanvalue_floor,
    termwise_floor, meanvalue_floor, floor_on_box,
)

if not __debug__:
    raise RuntimeError("enable assertions; never run with -O")


def center_a1(profile):
    """Convert a Profile to A1 coordinates (a_1..a_7, s)."""
    return tuple(profile.a) + (profile.s,)


def make_box(center_pt, r):
    """Sup-norm box of half-width r around center_pt, clipped to (0,1)^8."""
    lo = tuple(max(Q(1, 10**12), v - r) for v in center_pt)
    hi = tuple(min(Q(1) - Q(1, 10**12), v + r) for v in center_pt)
    return lo, hi


def fmt(q):
    """Format a Fraction for display."""
    return f"{float(q):+.6e}"


def run_at_K(p, k_prime, t, label):
    """Run the width scan at one K value for one center profile."""
    K = Q(k_prime, t)
    pt = center_a1(p)

    # Exact values at center
    g_c = G_exact(p, k_prime, t)
    h_c = H_K_exact(p, k_prime, t)
    total_c = h_c + g_c

    print(f"\n=== {label}: K={k_prime}/{t}={float(K):.10f} ===")
    print(f"  G(center)      = {fmt(g_c)}")
    print(f"  H_K(center)    = {fmt(h_c)}")
    print(f"  H_K+G (center) = {fmt(total_c)}")
    assert total_c > 0, "center sum must be positive for this to be useful"

    widths = [
        Q(1, 100), Q(1, 200), Q(1, 500), Q(1, 1000), Q(1, 2000),
        Q(1, 5000), Q(1, 14000), Q(1, 50000), Q(1, 100000),
    ]

    print(f"  {'r':>10s} {'H_K_mv':>13s} {'termwise':>13s} {'mv2':>13s}"
          f" {'tw+H_K':>13s} {'mv2+H_K':>13s} {'tw s':>6s} {'mv2 s':>6s}")

    for r in widths:
        lo, hi = make_box(pt, r)
        if any(lo[k] >= hi[k] for k in range(8)):
            continue

        t0 = time.monotonic()
        h_proxy = H_K_meanvalue_floor(lo, hi, k_prime, t)
        tw = termwise_floor(lo, hi, k_prime, t)
        t1 = time.monotonic()
        mv2 = meanvalue_floor(lo, hi, k_prime, t, order=2)
        t2 = time.monotonic()

        sum_tw = h_proxy + tw
        sum_mv2 = h_proxy + mv2
        ok_tw = "YES" if sum_tw >= 0 else "no"
        ok_mv2 = "YES" if sum_mv2 >= 0 else "no"

        print(f"  {float(r):>10.2e} {fmt(h_proxy):>13s} {fmt(tw):>13s} "
              f"{fmt(mv2):>13s} {fmt(sum_tw):>13s} {fmt(sum_mv2):>13s} "
              f"{t1-t0:>6.3f} {t2-t1:>6.3f}  tw:{ok_tw} mv2:{ok_mv2}")

        # Rigorous check: floors must be <= true values at probe points.
        import random
        random.seed(12345)
        assert tw <= g_c, (r, "termwise", float(tw), float(g_c))
        assert mv2 <= g_c, (r, "mv2", float(mv2), float(g_c))
        assert h_proxy <= h_c, (r, "H_K proxy", float(h_proxy), float(h_c))
        for _ in range(4):
            pt_r = tuple(lo[k] + (hi[k] - lo[k]) * Q(random.randint(1, 999), 1000)
                         for k in range(8))
            p_r = Profile(list(pt_r[:7]), 1 - pt_r[7])
            g_r = G_exact(p_r, k_prime, t)
            h_r = H_K_exact(p_r, k_prime, t)
            assert tw <= g_r, (r, "termwise", float(tw), float(g_r))
            assert mv2 <= g_r, (r, "mv2", float(mv2), float(g_r))
            assert h_proxy <= h_r, (r, "H_K proxy", float(h_proxy), float(h_r))

    print(f"  (all floors verified <= exact values at center + 4 random points)")


def main():
    print("INNER comparison: termwise vs mean-value floors for Pi_D*t*cut2")
    print("Coordinates: A1 (a_1..a_7, s=1-x).  All bounds exact Fraction.")
    print("H_K_mv = mean-value (O(r^2)) lower bound for H_K on the box,")
    print("         used as proxy for OUTER's minimum Bernstein control.")

    # --- Rounded center (4 decimals), the forced_limit.py point ---
    p_rc = rounded_center()
    run_at_K(p_rc, 227, 50, "rounded CENTER, K=4.54")
    run_at_K(p_rc, 204903, 45097, "rounded CENTER, milestone")

    # --- Full-precision CENTER ---
    p_fc = full_center()
    run_at_K(p_fc, 227, 50, "full CENTER, K=4.54")
    run_at_K(p_fc, 204903, 45097, "full CENTER, milestone")
    run_at_K(p_fc, 454361, 100000, "full CENTER, K=4.54361")

    # --- Summary: what width is useful? ---
    print("\n=== Summary: maximum useful width (H_K_proxy + G_floor >= 0) ===")
    for label, p, kp, t in (
        ("rounded, K=4.54", p_rc, 227, 50),
        ("rounded, milestone", p_rc, 204903, 45097),
        ("full, K=4.54", p_fc, 227, 50),
        ("full, milestone", p_fc, 204903, 45097),
        ("full, K=4.54361", p_fc, 454361, 100000),
    ):
        pt = center_a1(p)
        g_c = G_exact(p, kp, t)
        h_c = H_K_exact(p, kp, t)
        best_r = None
        best_method = None
        for r in (Q(1, 100), Q(1, 200), Q(1, 500), Q(1, 1000), Q(1, 2000),
                  Q(1, 5000), Q(1, 10000), Q(1, 14000), Q(1, 20000),
                  Q(1, 50000), Q(1, 100000), Q(1, 200000),
                  Q(1, 500000), Q(1, 1000000), Q(1, 10000000),
                  Q(1, 100000000)):
            lo, hi = make_box(pt, r)
            if any(lo[k] >= hi[k] for k in range(8)):
                continue
            h_proxy = H_K_meanvalue_floor(lo, hi, kp, t)
            tw = termwise_floor(lo, hi, kp, t)
            mv2 = meanvalue_floor(lo, hi, kp, t, order=2)
            for val, method in ((tw, "termwise"), (mv2, "meanvalue2")):
                if h_proxy + val >= 0:
                    if best_r is None or r > best_r:
                        best_r = r
                        best_method = method
        if best_r is not None:
            print(f"  {label:24s}: r <= {float(best_r):.2e} ({best_method})"
                  f"  [H_K(c)={fmt(h_c)}, G(c)={fmt(g_c)}]")
        else:
            print(f"  {label:24s}: no tested width works"
                  f"  [H_K(c)={fmt(h_c)}, G(c)={fmt(g_c)}]")

    print("\nPASS: all floor validity checks passed")
    print("SCOPE: box-local bounds only; not a global certificate")
    print("NOTE: H_K_mv is a mean-value proxy, not the actual Bernstein")
    print("      control.  Bernstein controls may be tighter or looser.")


if __name__ == "__main__":
    main()
