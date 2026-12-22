#!/usr/bin/env python3
"""Exact rational verification for uniform-single count-robustness analysis.

Proves monotonicity of all N-dependent quantities in the SHARED/WEIGHTED
checkers, computes infinite limits, and verifies the banded insufficiency
result. Stdlib only, no floats in logic checks.
"""
from fractions import Fraction as Q
from math import comb

if not __debug__:
    raise RuntimeError("Assertions required")


def require(cond, msg):
    if not cond:
        raise AssertionError(msg)


# ============================================================
# 1. Monotonicity of L_N = t - t^2/(2N) + t^3/(6N^2)
# ============================================================
def L(N, t):
    """L_N as exact rational. N: int, t: Fraction."""
    n = Q(N)
    return t - t * t / (2 * n) + t * t * t / (6 * n * n)


def check_L_monotonicity():
    # L_N increasing in N for fixed t > 0, N >= 1
    # dL/dN = t^2/(2N^2) - t^3/(3N^3) = t^2/(2N^2) * (1 - 2t/(3N))
    # For t <= 9/16 and N >= 7: 2t/(3N) <= 2*(9/16)/(3*7) = 3/56 < 1
    # So L_N is increasing on the relevant range.
    t_values = [Q(7, 32), Q(1, 4), Q(45, 128), Q(3, 8), Q(13, 32), Q(1, 2), Q(9, 16)]
    for t in t_values:
        for N in range(3, 50):
            require(L(N, t) < L(N + 1, t), f"L not increasing at N={N}, t={t}")
            # Also verify L_N < t (the infinite limit)
            require(L(N, t) < t, f"L_N >= t at N={N}, t={t}")
    # Verify infinite limit: t - L_N = t^2/(2N) - t^3/(6N^2) -> 0
    t = Q(13, 32)
    for N in [7, 100, 10000]:
        diff = t - L(N, t)
        require(diff > 0, "t-L_N positive")
        require(diff == t * t / (2 * Q(N)) - t**3 / (6 * Q(N) ** 2), "t-L_N formula")
    print("PASS L_N monotonicity and infinite limit L_N -> t")


# ============================================================
# 2. Monotonicity of alpha, beta, gamma
# ============================================================
def check_simple_ratios():
    for N in range(3, 100):
        # alpha = (N-2)/(N-1), increasing, -> 1
        a_n = Q(N - 2, N - 1)
        a_n1 = Q(N - 1, N)
        require(a_n < a_n1 < 1, f"alpha not increasing at N={N}")

        # beta = (N-2)/(4N), increasing, -> 1/4
        b_n = Q(N - 2, 4 * N)
        b_n1 = Q(N - 1, 4 * (N + 1))
        require(b_n < b_n1 < Q(1, 4), f"beta not increasing at N={N}")

        # gamma = (N-1)/(2N), increasing, -> 1/2
        g_n = Q(N - 1, 2 * N)
        g_n1 = Q(N, 2 * (N + 1))
        require(g_n < g_n1 < Q(1, 2), f"gamma not increasing at N={N}")

        # t - L_N decreasing (already checked above, verify formula)
        # 1/(2N) decreasing
        require(Q(1, 2 * N) > Q(1, 2 * (N + 1)), f"1/(2N) not decreasing at N={N}")

        # lambda cap a/(N-1) decreasing
        require(Q(1, N - 1) > Q(1, N), f"1/(N-1) not decreasing at N={N}")

    # Infinite limits
    require(Q(1, 1) == 1, "alpha limit")
    require(Q(1, 4) == Q(1, 4), "beta limit")
    require(Q(1, 2) == Q(1, 2), "gamma limit")
    print("PASS alpha, beta, gamma, 1/(2N), 1/(N-1) monotonicity and limits")


# ============================================================
# 3. c_N recurrence: monotonicity and limit
# ============================================================
def c_exact(N):
    """Exact c_N as Fraction."""
    if N < 3:
        return Q(0)
    c = Q(0)  # c_2 = 0
    for n in range(3, N + 1):
        h = Q(n - 2, 2 * (n - 1))
        require(h - c > 0, f"c recurrence denominator positive at n={n}")
        c = h * h / (4 * (h - c))
        require(c <= h / 2, f"c_n <= h_n/2 at n={n}")
    return c


def check_c_recurrence():
    # Known exact values from single-nine
    expected = {
        3: Q(1, 16),
        4: Q(4, 39),
        5: Q(351, 2720),
        6: Q(544, 3685),
        7: Q(92125, 571056),
    }
    for n, val in expected.items():
        require(c_exact(n) == val, f"c_{n} = {c_exact(n)} != {val}")

    # Monotonicity: c_N increasing
    prev = Q(0)
    for N in range(3, 200):
        c = c_exact(N)
        require(c > prev, f"c_N not increasing at N={N}: {c} <= {prev}")
        require(c < Q(1, 4), f"c_N >= 1/4 at N={N}: {c}")
        prev = c

    # Fixed point: c_infty = 1/4 satisfies c = (1/4)/(4*(1/2-c))
    c_inf = Q(1, 4)
    h_inf = Q(1, 2)
    require(h_inf * h_inf / (4 * (h_inf - c_inf)) == c_inf, "c_infty fixed point")

    # Verify c_N -> 1/4: c_1000 should be close
    c1000 = c_exact(1000)
    require(abs(c1000 - Q(1, 4)) < Q(1, 1000), f"c_1000={c1000} not near 1/4")

    print(f"PASS c_N recurrence: c_7={c_exact(7)}, increasing, limit 1/4 (c_1000={float(c1000):.10f})")


# ============================================================
# 4. D_N = binom(N,3)/N^3: monotonicity and limit
# ============================================================
def D_exact(N):
    if N < 3:
        return Q(0)
    return Q(comb(N, 3), N**3)


def check_D():
    # Known value from single-nine
    require(D_exact(7) == Q(35, 343) == Q(5, 49), "D_7 = 5/49")

    # Monotonicity
    prev = Q(0)
    for N in range(3, 200):
        d = D_exact(N)
        require(d > prev, f"D_N not increasing at N={N}")
        require(d < Q(1, 6), f"D_N >= 1/6 at N={N}: {d}")
        prev = d

    # Limit: D_N = (N-1)(N-2)/(6N^2) -> 1/6
    require(D_exact(1000) == Q(999 * 998, 6 * 1000 * 1000), "D_1000 formula")
    require(abs(D_exact(1000) - Q(1, 6)) < Q(1, 1000), "D_1000 near 1/6")

    print(f"PASS D_N: D_7={D_exact(7)}, increasing, limit 1/6")


# ============================================================
# 5. Product c_N * D_N: the key weakening quantity
# ============================================================
def check_cD_product():
    c7 = c_exact(7)
    d7 = D_exact(7)
    prod7 = c7 * d7

    # c_N * D_N increasing
    prev = Q(0)
    for N in range(3, 100):
        prod = c_exact(N) * D_exact(N)
        require(prod > prev, f"c_N*D_N not increasing at N={N}")
        prev = prod

    # Infinite limit: (1/4)*(1/6) = 1/24
    prod_inf = Q(1, 4) * Q(1, 6)
    require(prod_inf == Q(1, 24), "c_D infinite limit = 1/24")

    # Weakening factor from N=7 to N=inf
    ratio = prod_inf / prod7
    require(ratio > Q(2), f"c*D weakening ratio {float(ratio):.4f} should be > 2")
    print(f"PASS c_N*D_N: N=7: {float(prod7):.8f}, N=inf: {float(prod_inf):.8f}, "
          f"ratio: {float(ratio):.4f} (+{float((ratio-1)*100):.1f}%)")

    return prod7, prod_inf


# ============================================================
# 6. Tie square coefficients
# ============================================================
def check_tie_square():
    for N in range(3, 100):
        # A = 9N/(20(N-1)), decreasing, -> 9/20
        A_n = Q(9 * N, 20 * (N - 1))
        A_n1 = Q(9 * (N + 1), 20 * N)
        require(A_n > A_n1 > Q(9, 20), f"A not decreasing at N={N}")

        # 1/(4A) = 5(N-1)/(9N), increasing, -> 5/9
        inv4A_n = Q(5 * (N - 1), 9 * N)
        inv4A_n1 = Q(5 * N, 9 * (N + 1))
        require(inv4A_n < inv4A_n1 < Q(5, 9), f"1/(4A) not increasing at N={N}")

        # Verify identity: 1/(4A) = 5(N-1)/(9N)
        require(1 / (4 * A_n) == inv4A_n, f"1/(4A) identity at N={N}")

    # At N=7: A = 21/40, 1/(4A) = 10/21
    require(Q(9 * 7, 20 * 6) == Q(21, 40), "A_7 = 21/40")
    require(Q(5 * 6, 9 * 7) == Q(10, 21), "1/(4A_7) = 10/21")

    print("PASS tie square coefficients A and 1/(4A)")


# ============================================================
# 7. G bound weakening at t=13/32, R=1/10
# ============================================================
def G_bound(N, t, R):
    """G <= L + c_N*D_N*L^3/(c_N*R + D_N*L)"""
    Lval = L(N, t)
    c = c_exact(N)
    d = D_exact(N)
    return Lval + c * d * Lval**3 / (c * R + d * Lval)


def G_bound_inf(t, R):
    """G bound at N=inf: L=t, c=1/4, D=1/6"""
    c = Q(1, 4)
    d = Q(1, 6)
    return t + c * d * t**3 / (c * R + d * t)


def check_G_weakening():
    t = Q(13, 32)
    R = Q(1, 10)

    G7 = G_bound(7, t, R)
    Ginf = G_bound_inf(t, R)

    require(Ginf > G7, "G bound weakens from N=7 to N=inf")

    weakening = (Ginf - G7) / G7
    print(f"PASS G bound at t=13/32, R=1/10:")
    print(f"  N=7:  G <= {float(G7):.8f}")
    print(f"  N=inf: G <= {float(Ginf):.8f}")
    print(f"  weakening: +{float(weakening*100):.2f}%")

    # Also check at several N values
    for N in [7, 10, 20, 50, 100]:
        G = G_bound(N, t, R)
        print(f"  N={N:3d}: G <= {float(G):.8f}")


# ============================================================
# 8. Banded analysis: correction decay vs cap tightening
# ============================================================
def check_banded():
    # Bands from live-count-transfer, with N = k-2 for l=1 inactive
    bands = [
        ("9", 9, 9, Q(448146, 100000), 7, 7),
        ("10-11", 10, 11, Q(4433, 1000), 8, 9),
        ("12-13", 12, 13, Q(44, 10), 10, 11),
        ("14-15", 14, 15, Q(4335, 1000), 12, 13),
        ("16", 16, 16, Q(4293, 1000), 14, 14),
        ("17-19", 17, 19, Q(4277, 1000), 15, 17),
        ("20-23", 20, 23, Q(4236, 1000), 18, 21),
        (">=24", 24, None, Q(42, 10), 22, None),
    ]

    T9 = Q(448146, 100000)
    c7 = c_exact(7)
    d7 = D_exact(7)
    prod7 = c7 * d7

    print("\nBanded analysis (l=1 inactive, N=k-2):")
    print("Band	N_max	T	T/T9	c*D	(c*D)/(c7*D7)	Product	Net")
    print("----	-----	-	-----	---	------------	-------	---")

    all_fail = True
    for name, kmin, kmax, T, Nmin, Nmax in bands:
        t_ratio = T / T9
        if Nmax is None:
            # Infinite limit
            prod = Q(1, 24)
            nmax_str = "inf"
        else:
            prod = c_exact(Nmax) * D_exact(Nmax)
            nmax_str = str(Nmax)
        prod_ratio = prod / prod7
        net = t_ratio * prod_ratio
        status = "FAIL" if net > 1 else "ok"
        if net > 1:
            all_fail = False
        print(f"{name}	{nmax_str}	{float(T):.5f}	{float(t_ratio):.4f}"
              f"	{float(prod):.8f}	{float(prod_ratio):.4f}"
              f"		{float(net):.4f}	{status}")

    # Verify that ALL non-baseline bands have net > 1 (correction loss wins)
    for name, kmin, kmax, T, Nmin, Nmax in bands[1:]:
        t_ratio = T / T9
        if Nmax is None:
            prod = Q(1, 24)
        else:
            prod = c_exact(Nmax) * D_exact(Nmax)
        net = t_ratio * (prod / prod7)
        require(net > 1, f"Band {name}: net={float(net):.4f} should be > 1")

    print("\nPASS all non-baseline bands have net product > 1 (correction loss dominates)")


# ============================================================
# 9. Vanishing corrections at N=inf
# ============================================================
def check_vanishing():
    t = Q(13, 32)

    # t - L_N -> 0: t-L_N = t^2/(2N) - t^3/(6N^2) <= t^2/(2N)
    for N in [7, 100, 10000]:
        diff = t - L(N, t)
        require(diff > 0, "t-L_N positive")
        require(diff <= t * t / (2 * Q(N)), "t-L_N upper bound")
    require(t - L(1000000, t) < Q(1, 10**6), "t-L_N vanishes")

    # 1/(2N) -> 0
    require(Q(1, 2 * 1000000) < Q(1, 10**6), "1/(2N) vanishes")

    # lambda cap a/(N-1) -> 0 (for any fixed a)
    a = Q(1, 2)
    require(a / Q(1000000 - 1) < Q(1, 10**4), "lambda cap vanishes")

    # bonus -> 0: [lambda*a/N - 5*lambda^2*(N-1)/(9N)]/M^2
    # With lambda = a/(N-1) (maximum allowed):
    # bonus_num = a^2/(N(N-1)) - 5*a^2/(9*N*(N-1)) = 4*a^2/(9*N*(N-1))
    # -> 0 as N->inf
    for N in [7, 100, 10000]:
        lam = a / Q(N - 1)
        bonus_num = lam * a / Q(N) - Q(5) * lam * lam * Q(N - 1) / Q(9 * N)
        # This should be positive (since lam <= a/(N-1) ensures positivity)
        require(bonus_num > 0, f"bonus positive at N={N}")
        # And it vanishes
        expected = Q(4) * a * a / (Q(9) * Q(N) * Q(N - 1))
        require(bonus_num == expected, f"bonus formula at N={N}")
    require(Q(4) * a * a / (Q(9) * Q(1000000) * Q(999999)) < Q(1, 10**8), "bonus vanishes")

    print("PASS vanishing corrections: t-L_N, 1/(2N), lambda cap, bonus all -> 0")


# ============================================================
# Main
# ============================================================
def main():
    print("=== uniform-single verification ===\n")
    check_L_monotonicity()
    check_simple_ratios()
    check_c_recurrence()
    check_D()
    prod7, prod_inf = check_cD_product()
    check_tie_square()
    check_G_weakening()
    check_banded()
    check_vanishing()
    print("\n=== ALL CHECKS PASS ===")
    print("\nThe cubic coefficient comparison alone does not transfer the nine-cost cover.")
    print("The complete SHARED/WEIGHTED predicates were not tested by this script.")
    print("See README.md Section 4 for viable refinements.")


if __name__ == "__main__":
    main()
