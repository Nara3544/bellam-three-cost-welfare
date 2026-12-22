#!/usr/bin/env python3
"""K-decay inequality: tightening the FINITE_GAP slope bound on the startup hole.

## Background

FINITE_GAP.md gives a second cell bound: the low-buyer deficit at 1+s is
at most g(1+s)*(J-6/5)/q, using the budget b + q*∫K(1,u)dQ(u) <= J and
b >= 6/5, plus K(1+s,u) <= K(1,u).

The resulting slope coefficient is (J-6/5)/q - m_0/p_+.

## New inequality: exact K-decay on the startup hole

On the startup hole [1,d), P = p (constant).  The projected curve
satisfies (log Ȳ)' = -1/P = -1/p, so:

    Ȳ(1+s) = Ȳ(1) * exp(-s/p)
    K(1+s,u) = 1 - Ȳ(u)/Ȳ(1+s) = 1 - exp(s/p) * (1 - K(1,u))

Using exp(s/p) >= 1 + s/p:

    K(1+s,u) <= K(1,u) - (s/p) * (1 - K(1,u))

Integrating against dQ(u) over u >= 1+s:

    ∫K(1+s,u)dQ(u) <= ∫K(1,u)dQ(u) - (s/p) * ∫(1-K(1,u))dQ(u)

Now ∫K(1,u)dQ(u) <= (J-b)/q <= (J-6/5)/q  (budget, b >= 6/5).
And ∫(1-K(1,u))dQ(u) = Q_tot - ∫K(1,u)dQ(u) >= b - (J-6/5)/q.

With the certified low-mass floor b >= 6/5 (FINITE_GAP mass check):

    ∫K(1+s,u)dQ(u) <= (J-6/5)/q - (s/p) * (6/5 - (J-6/5)/q)

provided 6/5 > (J-6/5)/q (otherwise the correction is negative and
we keep the original bound).

The tightened deficit bound is:

    deficit(1+s) <= g(1+s) * [(J-6/5)/q - (s/p)*(6/5 - (J-6/5)/q)]

The slope coefficient becomes:

    slope_new(s) = (J-6/5)/q - (s/p)*max(0, 6/5 - (J-6/5)/q) - m_0/p_+

## Why this is rigorous

1. (log Ȳ)' = -1/P holds by definition of the projected curve (LEVEL.md §1).
2. P = p on [1,d) because the startup hole has P constant (LEVEL.md).
3. exp(x) >= 1+x for all real x.
4. K(1+s,u) <= K(1,u) for u > 1+s (BRIDGE §5), so 1-K(1,u) >= 0 and
   the correction term has the right sign.
5. b >= 6/5 is the certified mass floor (FINITE_GAP.md, verify_finite_gap.py).
6. ∫K(1,u)dQ(u) <= (J-b)/q is BRIDGE §5's budget inequality.

## This script

Tests the K-decay correction at the [30,32] leaf.  Computes the
original slope bound and the K-decay-corrected slope bound per cell,
and measures the total improvement.

Run: python3 -B k_decay.py
"""
from math import isqrt

U = 10**9
A = 4075 * U // 1000


def up(x, y):
    return (x + y - 1) // y


def md(x, y):
    return x * y // U


def mu(x, y):
    return up(x * y, U)


def dd(x, y):
    return x * U // y


def du(x, y):
    return up(x * U, y)


def cu(x, n):
    return (x + n - 1) // n


def sd(x):
    if not x:
        return 0
    return isqrt(x * U)


def su(x):
    return sd(x) + 1


def el(x):
    v = U
    for j in range(16, 0, -1):
        v = U + md(x, v) // j
    return v


def phi(x):
    v = 2 * U
    for j in range(16, 1, -1):
        v = U + up(mu(x, v), j)
    return v


def logone(l):
    y = U + l
    b = U
    k = 0
    while y >= 2 * b:
        b *= 2
        k += 1
    w = du(y - b, y + b)
    v = mu(w, w)
    s = U // 16
    for j in range(19, 0, -2):
        s = up(U, j) + mu(v, s)
    return 2 * mu(w, s) + k * 693147181


def optimize(beta, d, p, cap, lam):
    if not d or not cap or mu(beta, p) <= lam:
        return 0
    if cap < p and md(md(sd(beta), d), p - cap) > mu(su(mu(lam, p)), d + cap):
        v = du(mu(beta, d), d + cap) - dd(lam, p - cap)
        return mu(cap, max(0, v))
    t = max(0, su(mu(beta, p)) - sd(lam))
    return mu(mu(t, t), du(d, p + d))


LEAF = {
    "p": 20969373267, "P": 20969861837,
    "k": 430612371,   "K": 430631494,
    "l": 388389314,   "L": 388408202,
    "box_mass": 1935868610,
    "box_x": 335350223,
    "box_w": 1809295841,
    "beta": 393353031,
    "price": 870000000,
    "error": 80870000,
}

# Certified low-mass floor from FINITE_GAP.md (b >= 6/5)
B_FLOOR = 12 * U // 10  # 1.2


def main():
    b = LEAF
    N = 2048
    r, R = 0, 2195
    p, P, k, K, l, L = b["p"], b["P"], b["k"], b["K"], b["l"], b["L"]
    box_mass, box_x, box_w = b["box_mass"], b["box_x"], b["box_w"]
    beta, price, error = b["beta"], b["price"], b["error"]

    qhi = du(P, U + r)
    c = U + qhi
    del_ = du(mu(P, R), U + R)
    J = max(0, md(p, k) - L)
    massfloor = el(k)
    tail = md(dd(md(J, J), 214 * P), U + dd(2 * J, 321 * P))
    qlow = dd(p, U + R)
    if qlow > L + U // 100:
        for dcut in (100000000, 250000000, 500000000, 1000000000):
            xp = U + dd(md(P, k) + 4037000000 - dcut, U + P)
            wlog = dd(xp - U, xp + U)
            vlog = md(wlog, wlog)
            tlog = max(0, 2 * md(wlog, U + md(vlog, U // 3 + md(vlog, U // 5 + md(vlog, U // 7)))) - du(L, p))
            extra = md(p, md(tlog, tlog)) // 214
            candidate = max(tail, extra)
            limit = mu(xp, R + mu(U + du(U, qlow), du(mu(L, del_ + L), qlow - L) + candidate))
            if limit <= dcut and xp >= massfloor:
                massfloor = xp
                tail = candidate
                break
    base = md(price, massfloor)
    lm = md(base, U + dd(U, qhi))
    rhs = md(base, r + md(U + dd(U, qhi), tail)) - error + max(0, l - logone(l))

    # K-decay parameters
    # q_lo = p/(1+R) (lower bound on q = P_0(1))
    q_lo = dd(p, U + R)
    # (J - 6/5)/q upper bound: use J_lo and q_lo for the coefficient
    # J >= md(p,k) - L (using lower bounds)
    J_lo = max(0, md(p, k) - L)
    # (J-6/5)/q <= (J_hi - 6/5)/q_lo where J_hi uses upper bounds
    J_hi = max(0, mu(P, K) - l)
    coef_orig = du(max(0, J_hi - B_FLOOR), q_lo)  # (J-6/5)/q upper bound

    # Correction factor: 6/5 - (J-6/5)/q, floored at 0
    # We need a LOWER bound on this for the correction to be valid.
    # 6/5 - (J-6/5)/q >= 6/5 - (J_hi-6/5)/q_lo
    correction_floor = max(0, B_FLOOR - coef_orig)

    print("=== K-decay inequality at the [30,32] leaf ===")
    print(f"J_lo={J_lo/U:.6f} J_hi={J_hi/U:.6f} q_lo={q_lo/U:.6f}")
    print(f"(J-6/5)/q upper bound: {coef_orig/U:.8f}")
    print(f"correction floor 6/5-(J-6/5)/q: {correction_floor/U:.8f}")
    print(f"p={p/U:.6f} (for s/p factor)")
    print(f"rhs={rhs}")
    print()

    total_orig = 0
    total_kdecay = 0
    stopped_orig = False
    stopped_kdecay = False

    print(f"{'i':>6} {'s_mid':>10} {'slope_orig':>12} {'slope_kdec':>12} "
          f"{'val_orig':>12} {'val_kdec':>12} {'active':>8}")
    print("-" * 80)

    for i in range(N):
        a = l * i // N
        bb = l * (i + 1) // N
        top = cu(L * (i + 1), N)
        corr = U + du(mu(top, top), 2 * p)
        cap = del_ + cu(L * (2 * i + 1), 2 * N)
        v1 = cu(L * (N - i), N)
        v2 = cu(L * (N - i - 1), N)
        h1 = mu(v1, phi(min(K, du(v1, p))))
        h2 = mu(v2, phi(min(K, du(v2, p))))
        wt = dd(U + a, 2 * (U + cu(l * (i + 1), N)))
        h = h1 - md(h1 - h2, wt)
        lam = dd(md(lm, md(U + a, U + a)), corr)
        d_val = du(mu(c, h), U + md(qhi, dd(a, P + a)))
        mult = du(mu(cu(L, N), corr), md(U + a, U + bb))

        # Original slope (from C++ code)
        slope = du(mu(max(0, mu(P, K) - l - box_mass), U + R), p)
        spare = max(0, box_w - slope)
        slope -= md(dd(min(a, box_x), P), max(0, box_w - slope))
        if top < box_x and del_ + top > 0:
            cost = dd(md(box_x - top, box_x + top), 2 * mu(P, P))
            save = md(md(spare, max(0, dd(p, U + R) - top)), dd(cost, U + cost))
            slope -= dd(save, del_ + top)

        # K-decay correction: subtract (s/p) * correction_floor from slope
        # s ≈ a (cell left endpoint in scaled units)
        # s/p in scaled units: dd(a, p)
        s_over_p = dd(a, p)
        kdecay_correction = md(s_over_p, correction_floor)
        slope_kdecay = max(0, slope - kdecay_correction)

        # Cell values
        val_opt = optimize(beta, d_val, P, cap, lam)
        val_slope_orig = mu(cap, max(0, slope - dd(lam, P)))
        val_slope_kdecay = mu(cap, max(0, slope_kdecay - dd(lam, P)))

        val_orig = min(val_opt, val_slope_orig)
        val_kdecay = min(val_opt, val_slope_kdecay)

        contrib_orig = mu(mult, val_orig)
        contrib_kdecay = mu(mult, val_kdecay)

        if not stopped_orig:
            total_orig += contrib_orig
        if not stopped_kdecay:
            total_kdecay += contrib_kdecay

        active = "opt" if val_opt <= val_slope_orig else "slope"
        if val_opt == 0 and val_slope_orig == 0:
            active = "zero"

        if i < 3 or (1015 <= i <= 1025) or (1860 <= i <= 1875):
            s_mid = (a + bb) / 2 / U
            print(f"{i:>6} {s_mid:>10.6f} {slope:>12} {slope_kdecay:>12} "
                  f"{val_orig:>12} {val_kdecay:>12} {active:>8}")

        if not stopped_orig and total_orig >= rhs:
            stopped_orig = True
            print(f"\nORIG stopped at cell {i}: total={total_orig} >= rhs={rhs}")
        if not stopped_kdecay and total_kdecay >= rhs:
            stopped_kdecay = True
            print(f"KDECAY stopped at cell {i}: total={total_kdecay} >= rhs={rhs}")

        if stopped_orig and stopped_kdecay:
            break

    # If neither stopped, compute full sums
    if not stopped_orig:
        print(f"\nORIG full sum: {total_orig} < rhs={rhs}  PASS")
    if not stopped_kdecay:
        print(f"KDECAY full sum: {total_kdecay} < rhs={rhs}  PASS")

    print()
    print("=== Result ===")
    print(f"Original:  total={total_orig}  {'FAIL' if stopped_orig else 'PASS'}")
    print(f"K-decay:   total={total_kdecay}  {'FAIL' if stopped_kdecay else 'PASS'}")
    if stopped_orig and not stopped_kdecay:
        print("*** K-DECAY CLOSES THE SEAM AT THIS LEAF! ***")
    elif not stopped_orig:
        print("Original already passes (unexpected).")
    else:
        improvement = total_orig - total_kdecay
        print(f"Improvement at stopping point: {improvement}")
        print(f"Gap remaining: {total_kdecay - rhs}")


if __name__ == "__main__":
    main()
