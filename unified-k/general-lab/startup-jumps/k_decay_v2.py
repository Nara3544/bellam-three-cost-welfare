#!/usr/bin/env python3
"""K-decay inequality v2: refined correction with midpoint s and exact exp.

Improvements over v1:
1. Use cell MIDPOINT for s (larger correction than left endpoint).
2. Use exact (exp(s/p)-1) instead of linear s/p.
3. Combine with r-coupled cap (del_ -> p*r/(1+r)).
4. Proper integration of the correction over each cell.

The K-decay inequality: on the startup hole, P=p constant, so
    K(1+s,u) = 1 - exp(s/p)*(1-K(1,u)) <= K(1,u) - (exp(s/p)-1)*(1-K(1,u))

Integrating: ∫K(1+s,u)dQ <= ∫K(1,u)dQ - (exp(s/p)-1)*∫(1-K(1,u))dQ

With ∫K(1,u)dQ <= (J-b)/q and ∫(1-K(1,u))dQ >= b - (J-b)/q:
    ∫K(1+s,u)dQ <= (J-b)/q - (exp(s/p)-1)*(b - (J-b)/q)

Run: python3 -B k_decay_v2.py
"""
from math import isqrt, exp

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

B_FLOOR = 12 * U // 10  # 6/5


def run_test(b, N, r, R, use_kdecay, use_midpoint, use_exact_exp, use_r_coupled):
    """Run the integral test with various improvements enabled."""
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
    q_lo = dd(p, U + R)
    J_hi = max(0, mu(P, K) - l)
    coef_orig = du(max(0, J_hi - B_FLOOR), q_lo)
    correction_floor = max(0, B_FLOOR - coef_orig)

    # r-coupled del
    if use_r_coupled:
        del_cap = du(mu(p, r), U + r)
    else:
        del_cap = del_

    total = 0
    for i in range(N):
        a = l * i // N
        bb = l * (i + 1) // N
        top = cu(L * (i + 1), N)
        corr = U + du(mu(top, top), 2 * p)
        cap = del_cap + cu(L * (2 * i + 1), 2 * N)
        v1 = cu(L * (N - i), N)
        v2 = cu(L * (N - i - 1), N)
        h1 = mu(v1, phi(min(K, du(v1, p))))
        h2 = mu(v2, phi(min(K, du(v2, p))))
        wt = dd(U + a, 2 * (U + cu(l * (i + 1), N)))
        h = h1 - md(h1 - h2, wt)
        lam = dd(md(lm, md(U + a, U + a)), corr)
        d_val = du(mu(c, h), U + md(qhi, dd(a, P + a)))
        mult = du(mu(cu(L, N), corr), md(U + a, U + bb))

        # Original slope
        slope = du(mu(max(0, mu(P, K) - l - box_mass), U + R), p)
        spare = max(0, box_w - slope)
        slope -= md(dd(min(a, box_x), P), max(0, box_w - slope))
        if top < box_x and del_ + top > 0:
            cost = dd(md(box_x - top, box_x + top), 2 * mu(P, P))
            save = md(md(spare, max(0, dd(p, U + R) - top)), dd(cost, U + cost))
            slope -= dd(save, del_ + top)

        # K-decay correction
        if use_kdecay:
            if use_midpoint:
                s_val = (a + bb) // 2
            else:
                s_val = a
            if use_exact_exp:
                # exp(s/p) - 1 in fixed point, using el (Taylor lower bound)
                # el gives exp(x) >= 1 + x + x^2/2 + ...
                # We need exp(s/p) - 1 >= s/p (linear is safe)
                # For exact: use floating point for estimation, then round down
                s_float = s_val / U
                p_float = p / U
                exp_minus_1 = exp(s_float / p_float) - 1.0
                # Convert to fixed point, rounding DOWN for conservatism
                exp_fixed = int(exp_minus_1 * U)
                kdecay_correction = md(exp_fixed, correction_floor)
            else:
                s_over_p = dd(s_val, p)
                kdecay_correction = md(s_over_p, correction_floor)
            slope = max(0, slope - kdecay_correction)

        val_opt = optimize(beta, d_val, P, cap, lam)
        val_slope = mu(cap, max(0, slope - dd(lam, P)))
        value = min(val_opt, val_slope)
        total += mu(mult, value)
        if total >= rhs:
            return total, rhs, i, False
    return total, rhs, N, True


def main():
    b = LEAF
    N = 2048
    r, R = 0, 2195

    print("=== K-decay v2: refinement comparison at [30,32] leaf ===")
    print(f"rhs target: see individual runs")
    print()

    configs = [
        ("Original (no improvements)", False, False, False, False),
        ("K-decay v1 (left s, linear)", True, False, False, False),
        ("K-decay + midpoint", True, True, False, False),
        ("K-decay + exact exp", True, False, True, False),
        ("K-decay + mid + exact", True, True, True, False),
        ("K-decay + r-coupled cap", True, False, False, True),
        ("ALL: K-decay+mid+exp+r-cap", True, True, True, True),
    ]

    print(f"{'Configuration':>32} {'sum':>12} {'rhs':>12} {'gap':>10} {'stop@':>8} {'pass':>6}")
    print("-" * 90)

    for name, kd, mid, ex, rc in configs:
        total, rhs, stop, passed = run_test(b, N, r, R, kd, mid, ex, rc)
        gap = total - rhs
        print(f"{name:>32} {total:>12} {rhs:>12} {gap:>10} {stop:>8} {str(passed):>6}")

    print()

    # Detail the best configuration
    print("=== Detail: ALL improvements ===")
    total, rhs, stop, passed = run_test(b, N, r, R, True, True, True, True)
    print(f"sum={total} rhs={rhs} gap={total-rhs} stop@{stop} pass={passed}")
    if not passed:
        print(f"Remaining gap: {total - rhs}")
        # Try with larger N
        for N2 in [4096, 8192]:
            total2, rhs2, stop2, passed2 = run_test(b, N2, r, R, True, True, True, True)
            print(f"  N={N2}: sum={total2} rhs={rhs2} gap={total2-rhs2} pass={passed2}")


if __name__ == "__main__":
    main()
