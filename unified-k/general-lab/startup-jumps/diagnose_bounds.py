#!/usr/bin/env python3
"""Diagnose which cell bound is active at the leaf: optimize() vs slope.

The cell value is min(optimize(...), mu(cap, max(0, slope - lam/P))).
If the slope bound is active, cap improvements don't help that cell.
If optimize() is active, cap improvements directly reduce the value.

Run: python3 -B diagnose_bounds.py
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

    print(f"rhs={rhs}  del_={del_} ({del_/U:.8f})  base={base} ({base/U:.6f})")
    print(f"box_mass={box_mass/U:.6f} box_x={box_x/U:.6f} box_w={box_w/U:.6f}")
    print()

    total = 0
    n_opt_active = 0
    n_slope_active = 0
    n_both_zero = 0
    sum_opt = 0
    sum_slope = 0

    print(f"{'i':>6} {'s_mid':>10} {'cap':>10} {'opt':>12} {'slope_bd':>12} "
          f"{'active':>8} {'contrib':>10} {'cum':>10}")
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

        val_opt = optimize(beta, d_val, P, cap, lam)

        slope = du(mu(max(0, mu(P, K) - l - box_mass), U + R), p)
        spare = max(0, box_w - slope)
        slope -= md(dd(min(a, box_x), P), max(0, box_w - slope))
        if top < box_x and del_ + top > 0:
            cost = dd(md(box_x - top, box_x + top), 2 * mu(P, P))
            save = md(md(spare, max(0, dd(p, U + R) - top)), dd(cost, U + cost))
            slope -= dd(save, del_ + top)
        val_slope = mu(cap, max(0, slope - dd(lam, P)))

        value = min(val_opt, val_slope)
        mult = du(mu(cu(L, N), corr), md(U + a, U + bb))
        contrib = mu(mult, value)
        total += contrib

        if val_opt <= val_slope and val_opt > 0:
            active = "opt"
            n_opt_active += 1
            sum_opt += contrib
        elif val_slope < val_opt and val_slope > 0:
            active = "slope"
            n_slope_active += 1
            sum_slope += contrib
        else:
            active = "zero"
            n_both_zero += 1

        if i < 5 or (1015 <= i <= 1030) or (1860 <= i <= 1880) or i >= N - 3:
            s_mid = (a + bb) / 2 / U
            print(f"{i:>6} {s_mid:>10.6f} {cap/U:>10.6f} {val_opt:>12} "
                  f"{val_slope:>12} {active:>8} {contrib:>10} {total:>10}")

        if total >= rhs:
            print(f"\nSTOPPED at cell {i}: total={total} >= rhs={rhs}")
            break

    print()
    print(f"=== Summary ===")
    print(f"Cells with optimize() active: {n_opt_active}  (sum={sum_opt})")
    print(f"Cells with slope bound active: {n_slope_active}  (sum={sum_slope})")
    print(f"Cells with both zero: {n_both_zero}")
    print(f"Total: {total}  rhs: {rhs}  gap: {total - rhs}")
    print()
    print("If optimize() dominates, cap improvements (r-coupling) help.")
    print("If slope bound dominates, need to improve box_mass/box_x/box_w")
    print("or the slope formula itself.")


if __name__ == "__main__":
    main()
