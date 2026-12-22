#!/usr/bin/env python3
"""K-decay final: effect of mass floor B on closing the [30,32] leaf gap.

The K-decay correction is proportional to (B - (J-B)/q) where B is the
certified low-mass floor.  FINITE_GAP certifies B > 6/5.  This script
measures how the full-sum gap decreases as B increases, to determine
what mass floor would close the seam.

Run: python3 -B k_decay_mass.py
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


def run_full(b, N, r, R, b_floor):
    """Full integral sum with K-decay at mass floor b_floor."""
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

    q_lo = dd(p, U + R)
    J_hi = max(0, mu(P, K) - l)
    coef_orig = du(max(0, J_hi - b_floor), q_lo)
    correction_floor = max(0, b_floor - coef_orig)
    del_cap = du(mu(p, r), U + r)  # r-coupled cap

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

        slope = du(mu(max(0, mu(P, K) - l - box_mass), U + R), p)
        spare = max(0, box_w - slope)
        slope -= md(dd(min(a, box_x), P), max(0, box_w - slope))
        if top < box_x and del_ + top > 0:
            cost = dd(md(box_x - top, box_x + top), 2 * mu(P, P))
            save = md(md(spare, max(0, dd(p, U + R) - top)), dd(cost, U + cost))
            slope -= dd(save, del_ + top)

        # K-decay with exact exp and midpoint
        s_val = (a + bb) // 2
        exp_fixed = int((exp(s_val / U / (p / U)) - 1.0) * U)
        kdecay_correction = md(exp_fixed, correction_floor)
        slope = max(0, slope - kdecay_correction)

        val_opt = optimize(beta, d_val, P, cap, lam)
        val_slope = mu(cap, max(0, slope - dd(lam, P)))
        value = min(val_opt, val_slope)
        total += mu(mult, value)

    return total, rhs, correction_floor


def main():
    b = LEAF
    N = 2048
    r, R = 0, 2195

    print("=== K-decay: mass floor sensitivity at [30,32] leaf ===")
    print(f"N={N}  r={r/U:.8f}  R={R/U:.8f}")
    print()
    print(f"{'B_floor':>10} {'corr_floor':>12} {'sum':>12} {'rhs':>12} {'gap':>10} {'pass':>6}")
    print("-" * 70)

    for b_val in [1.2, 1.25, 1.3, 1.35, 1.4, 1.5, 1.6, 1.8, 2.0]:
        b_floor = int(b_val * U)
        total, rhs, cf = run_full(b, N, r, R, b_floor)
        gap = total - rhs
        print(f"{b_val:>10.2f} {cf/U:>12.8f} {total:>12} {rhs:>12} {gap:>10} {str(gap < 0):>6}")

    print()
    print("=== Analysis ===")
    print("FINITE_GAP certifies B > 6/5 = 1.2 via the mass check.")
    print("The table shows the B floor needed to close the gap.")
    print("If the true minimum of H in the mass check exceeds the")
    print("required B, the seam closes with the K-decay inequality.")


if __name__ == "__main__":
    main()
