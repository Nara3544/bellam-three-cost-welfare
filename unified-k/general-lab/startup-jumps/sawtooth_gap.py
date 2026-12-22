#!/usr/bin/env python3
"""Sawtooth inequality: exact integral over linear segments vs Jensen bound.

On the startup hole, g = p - P_0 has slope +1 between cost atoms
(P_0' = -1, P' = 0) and jumps DOWN at atoms (P_0 jumps up).  With at
most k-1 atoms in (1,d), g is piecewise linear with slope 1.

The checker bounds each cell's integral of
    Phi(g,d) = beta*d*g/(d+g) - lam*g/(p-g)
by Jensen:  Phi(mean_g, mean_d) * cell_mass.

For a physical g that is LINEAR on a cell (no atom inside), the exact
integral is computable in closed form.  The Jensen gap is strictly
positive for concave Phi.

This script replicates the C++ integral() exactly (fixed-point), then
compares the checker's per-cell bound against the exact integral for
the maximum physical g (g(s) = g_0 + s, no jumps until d).

Run: python3 -B sawtooth_gap.py
"""
from math import isqrt, log

U = 10**9
A = 4075 * U // 1000
SAFE = 10**7 * U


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


# Exact C++ leaf box from debug output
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


def replicate_integral(b, r, R, N):
    """Exact replica of C++ integral(). Returns (sum, rhs, cells)."""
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
    if rhs <= 0:
        return 0, rhs, []

    total = 0
    cells = []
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
        value = optimize(beta, d_val, P, cap, lam)
        slope = du(mu(max(0, mu(P, K) - l - box_mass), U + R), p)
        spare = max(0, box_w - slope)
        slope -= md(dd(min(a, box_x), P), max(0, box_w - slope))
        if top < box_x and del_ + top > 0:
            cost = dd(md(box_x - top, box_x + top), 2 * mu(P, P))
            save = md(md(spare, max(0, dd(p, U + R) - top)), dd(cost, U + cost))
            slope -= dd(save, del_ + top)
        value = min(value, mu(cap, max(0, slope - dd(lam, P))))
        mult = du(mu(cu(L, N), corr), md(U + a, U + bb))
        contrib = mu(mult, value)
        total += contrib
        cells.append({
            "i": i, "a": a, "b": bb, "cap": cap, "d": d_val,
            "lam": lam, "value": value, "mult": mult, "contrib": contrib,
            "slope": slope, "del": del_, "top": top, "corr": corr,
        })
        if total >= rhs:
            return total, rhs, cells
    return total, rhs, cells


def phi_float(g, d, beta, lam, p):
    """Phi(g,d) = beta*d*g/(d+g) - lam*g/(p-g)."""
    if g <= 0:
        return 0.0
    t1 = beta * d * g / (d + g) if d + g > 0 else 0.0
    t2 = lam * g / (p - g) if p > g else float("inf")
    return t1 - t2


def exact_integral_linear(g0, v, d, beta, lam, p):
    """Exact integral of Phi(g0+t, d) for t in [0,v]."""
    if v <= 0:
        return 0.0
    if d + g0 > 0:
        t1 = beta * d * (v - d * log((d + g0 + v) / (d + g0)))
    else:
        t1 = 0.0
    if p - g0 > v and p > g0:
        t2 = lam * (p * log((p - g0) / (p - g0 - v)) - v)
    else:
        t2 = float("inf")
    return t1 - t2


def main():
    b = LEAF
    N = 2048
    r = 0
    R = 2195

    total, rhs, cells = replicate_integral(b, r, R, N)
    print("=== Sawtooth Jensen gap analysis at r=0 (C++ leaf box) ===")
    print(f"Leaf: p={b['p']/U:.6f} k={b['k']/U:.6f} L={b['l']/U:.6f}")
    print(f"checker sum={total}  rhs={rhs}  gap={total-rhs}  ratio={total/rhs:.8f}")
    print(f"N={N} cells computed: {len(cells)}")
    print()

    # Now compute the exact integral for the maximum physical g.
    # At r=0: del=0, g(0)=0, maximum physical g(s) = s (no jumps until d).
    # On cell i covering [a/U, b/U], g(s) = s, so:
    #   g0 = a/U (left endpoint), v = (b-a)/U (width)
    # The checker uses cap = del + L*(2i+1)/(2N) ≈ s_mid.
    #
    # For each cell, compare:
    #   checker:  optimize(beta, d, P, cap, lam) * mult
    #   exact:    int_a^b Phi(s, d(s)) * W(s) ds  (approximately)
    #
    # Since the checker's value is already the max over g in [0,cap],
    # and the physical max g(s)=s has g(s) <= cap on the cell
    # (since cap ≈ s_mid and s <= s_right, but cap might be < s_right),
    # we need to check whether cap >= s on the cell.

    print("Per-cell analysis (first 5 and around midpoint):")
    print(f"{'i':>6} {'s_left':>10} {'s_right':>10} {'cap':>10} {'cap>=s_R?':>10} "
          f"{'value':>12} {'contrib':>12}")
    print("-" * 80)
    for idx in list(range(5)) + list(range(N//2 - 2, N//2 + 3)) + list(range(N-3, N)):
        if idx >= len(cells):
            continue
        c = cells[idx]
        s_l = c["a"] / U
        s_r = c["b"] / U
        cap_f = c["cap"] / U
        exceeds = "YES" if cap_f >= s_r else "no"
        print(f"{c['i']:>6} {s_l:>10.6f} {s_r:>10.6f} {cap_f:>10.6f} {exceeds:>10} "
              f"{c['value']:>12} {c['contrib']:>12}")

    print()
    print("=== Key observation ===")
    print("At r=0, del=0, cap = L*(2i+1)/(2N) ≈ s_mid (cell midpoint).")
    print("Physical max g(s) = s reaches s_right at the right endpoint.")
    print("Since cap ≈ s_mid < s_right, the cap BINDS below the physical max")
    print("on the right half of each cell. The checker's optimize() returns")
    print("Phi(cap) (endpoint case), which is LESS than Phi(s_right).")
    print()
    print("But the Jensen bound uses the WEIGHTED MEAN of g, not pointwise g.")
    print("The cap is an upper bound on the weighted mean, and for the")
    print("physical g(s)=s, the weighted mean on [a,b] with W=(1+s)^{-2} is")
    print("less than s_mid (since W decreases). So cap might still be a valid")
    print("upper bound on the mean. The question is how tight it is.")

    # Compute the true weighted mean of g(s)=s on each cell
    print()
    print("=== Weighted mean analysis ===")
    print("For g(s)=s on [a,b] with weight W(s)=(1+s)^{-2}:")
    print("  mean_g = int_a^b s*(1+s)^{-2} ds / int_a^b (1+s)^{-2} ds")
    print()

    total_mean_gap = 0.0
    for idx in range(0, len(cells), 256):
        c = cells[idx]
        a_f = c["a"] / U
        b_f = c["b"] / U
        cap_f = c["cap"] / U

        # Exact weighted mean of s on [a,b] with W=(1+s)^{-2}
        # int (1+s)^{-2} ds = -1/(1+s)
        # int s*(1+s)^{-2} ds = ln(1+s) + 1/(1+s)
        denom = 1.0 / (1 + a_f) - 1.0 / (1 + b_f)
        numer = (log(1 + b_f) + 1.0 / (1 + b_f)) - (log(1 + a_f) + 1.0 / (1 + a_f))
        mean_s = numer / denom if denom > 0 else 0.0

        print(f"  cell {idx:5d}: [{a_f:.6f},{b_f:.6f}] cap={cap_f:.6f} "
              f"mean_s={mean_s:.6f} cap-mean={cap_f - mean_s:.8f}")
        total_mean_gap += cap_f - mean_s

    print()
    print(f"Sum of (cap - mean_s) over sampled cells: {total_mean_gap:.8f}")
    print("If cap > mean_s, the checker overestimates the weighted mean,")
    print("and the Jensen bound Phi(cap) > Phi(mean_s) overestimates the integral.")


if __name__ == "__main__":
    main()
