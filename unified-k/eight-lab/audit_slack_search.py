#!/usr/bin/env python3
"""Random search for counterexamples to 1-F+der1 >= 0 at K=4.54 on the cube.

Also: demonstrate that cut2's second-generation denominators are rational
(not polynomial) in (a,s), quantifying the extra clearance burden.
"""
from fractions import Fraction as Q
import random
import sys

sys.path.insert(0, ".")
from audit_slack_independent import (make_profile, forced_val, der1_closed,
                                      cut2_closed, build_L, e_val, cutoff, M)


def random_search(n_trials=500, K=Q(454, 100)):
    print(f"=== Random search: 1-F+der1 at K={float(K)} ===")
    random.seed(12345)
    worst = None
    for trial in range(n_trials):
        a = [Q(random.randint(1, 999), 1000) for _ in range(M)]
        x = Q(random.randint(1, 999), 1000)
        try:
            p = make_profile(a, x)
        except AssertionError:
            continue
        if p["d"] <= 0:
            continue
        try:
            F = forced_val(p, K)
            d1 = der1_closed(p, K)
        except (AssertionError, ZeroDivisionError):
            continue
        r = 1 - F + d1
        if worst is None or r < worst[0]:
            worst = (r, a, x)
        if r < 0:
            print(f"  *** NEGATIVE at trial {trial}: {float(r):.6e} ***")
            print(f"    a={[float(v) for v in a]}")
            print(f"    x={float(x)}")
            return
    print(f"  min over {n_trials} trials: {float(worst[0]):.6e}")
    print(f"  at a={[float(v) for v in worst[1]]}")
    print(f"  x={float(worst[2])}")


def random_search_near_center(n_trials=200, K=Q(454361, 100000)):
    """Search near the center where the margin is smallest."""
    from a2_hessian import CENTER
    print(f"\n=== Random search near CENTER at K={float(K)} ===")
    random.seed(999)
    a_c = [float(v) for v in CENTER[:7]]
    x_c = float(CENTER[7])
    worst = None
    for trial in range(n_trials):
        # perturb by up to +/- 0.05
        a = [Q(int((ac + random.uniform(-0.05, 0.05)) * 10000), 10000)
             for ac in a_c]
        x = Q(int((x_c + random.uniform(-0.05, 0.05)) * 10000), 10000)
        if not all(0 < v < 1 for v in a) or not (0 < x < 1):
            continue
        try:
            p = make_profile(a, x)
            if p["d"] <= 0:
                continue
            F = forced_val(p, K)
            c2 = cut2_closed(p, K)
        except (AssertionError, ZeroDivisionError):
            continue
        r = 1 - F + c2
        if worst is None or r < worst[0]:
            worst = (r, a, x)
        if r < 0:
            print(f"  *** NEGATIVE cut2 margin at trial {trial}: "
                  f"{float(r):.6e} ***")
            return
    if worst:
        print(f"  min cut2 margin over {n_trials} trials: "
              f"{float(worst[0]):.6e}")


def cut2_rational_denominators():
    """Show that cut2's b_l(u_ij) introduces non-polynomial denominators."""
    print("\n=== cut2 second-generation denominators are rational ===")
    a = [Q(v, 20) for v in (1, 2, 3, 4, 5, 6, 7)]
    x = Q(1, 2)
    p = make_profile(a, x)
    K = Q(454, 100)
    L = build_L(p, K)

    # Pick i=4, j=2.  u = t_2(U_4).  Children l with c_l < u.
    i, j = 4, 2
    u = cutoff(p, j, p["U"][i - 1])
    print(f"  i={i} j={j}: u = t_{j}(U_{i}) = {float(u):.10f}")
    print(f"  c_1={float(p['c'][1]):.10f} c_2={float(p['c'][2]):.10f} "
          f"c_3={float(p['c'][3]):.10f}")
    for l in range(1, M + 1):
        if p["c"][l] < u:
            bl = p["f"][l] * (u - p["c"][l])
            # b_l(u) = (a_l/P_l) * (u - c_l)
            # u - c_l = c_j - rho_j*(U_i - c_j) - c_l
            #         = (P_l - P_j)*x - (a_j/(1-a_j))*(P_j - P_{i-1})*x
            # has denominator (1-a_j).  And f_l = a_l/P_l has denominator P_l.
            # So b_l(u) has denominator P_l * (1-a_j).
            denom = p["P"][l] * (1 - p["a"][j - 1])
            print(f"    l={l}: b_l(u)={float(bl):.10f}  "
                  f"denominator factors: P_{l}*(1-a_{j}) "
                  f"= {float(denom):.10f}")
    print("  => clearing cut2 for a global certificate requires multiplying")
    print("     by prod_l P_l^2 * prod_j (1-a_j)^2 on top of Pi_D * Pi_Z2,")
    print("     further increasing degree beyond the der1-only P_K.")


if __name__ == "__main__":
    random_search(500)
    random_search_near_center(200)
    cut2_rational_denominators()
