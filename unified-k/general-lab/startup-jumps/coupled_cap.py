#!/usr/bin/env python3
"""R-coupled cap inequality: closing the [30,32] seam at k=100..109.

## Background

The startup-hole integral test (BRIDGE.md eq. 12, STARTUP.md) bounds
    sum_i mult_i * Phi(cap_i, d_i)  <  rhs(r)
where cap_i = del + L*(2i+1)/(2N) and del = P*R/(U+R) is an upper bound
on g(1) = p*r/(1+r) over the box r in [r_lo, R_hi].

The RHS contains the term md(base, r) which INCREASES with r.
The LHS cap contains del = P*R/(U+R) which also increases with R.

The checker evaluates RHS at r = r_lo (minimum) and LHS at R = R_hi
(maximum).  These worst cases occur at OPPOSITE ends of the r-interval:
    checker bound = LHS(R_hi) - RHS(r_lo) >= max_r [LHS(r) - RHS(r)]

This double conservatism is the residual obstruction at r=0.

## New inequality: r-coupled evaluation

For each r in [r_lo, R_hi], define the coupled cap:
    cap_i(r) = p*r/(1+r) + L*(2i+1)/(2N)

using the ACTUAL r (not the box upper bound R).  Then:
    coupled(r) = sum_i mult_i * Phi(cap_i(r), d_i) - rhs(r)

The checker needs max_r coupled(r) < 0.  Since both LHS(r) and RHS(r)
are monotone increasing in r, coupled(r) is a difference of monotone
functions.  Its maximum over [r_lo, R_hi] is attained at an endpoint
or where the derivatives balance.

The key quantitative question: is
    max_r coupled(r)  <  LHS(R_hi) - RHS(r_lo) ?

If so, the coupled bound is strictly tighter and may close the seam.

## Physical justification

BRIDGE.md eq. (5): g(1+s) <= p - q + s = p*r/(1+r) + s.
The checker replaces p*r/(1+r) by its box maximum P*R/(U+R).
For any specific r, the tight bound is p*r/(1+r), which is smaller
when r < R.  The coupled cap uses this tight bound.

The RHS term md(base, r) = base * r (approximately) is the slack
provided by equation (9): Delta >= e^k * r.  Larger r gives more
slack on the RHS but also allows larger g(1) on the LHS.

## This script

1. Replicates the C++ integral test at the leaf box.
2. Computes coupled(r) on a grid of r values in [0, R_hi].
3. Compares max_r coupled(r) vs the checker's LHS(R_hi) - RHS(r_lo).
4. Determines whether the coupled bound closes the gap at r=0.

Run: python3 -B coupled_cap.py
"""
from math import isqrt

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


def precompute_box(b, r, R):
    """Compute box-level constants (same as C++ integral() prologue)."""
    p, P, k, K, l, L = b["p"], b["P"], b["k"], b["K"], b["l"], b["L"]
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
    base = md(b["price"], massfloor)
    lm = md(base, U + dd(U, qhi))
    return {
        "qhi": qhi, "c": c, "del": del_, "J": J, "massfloor": massfloor,
        "tail": tail, "base": base, "lm": lm,
    }


def compute_rhs(b, pre, r):
    """RHS of the integral test at a specific r."""
    rhs = md(pre["base"], r + md(U + dd(U, pre["qhi"]), pre["tail"]))
    rhs -= b["error"]
    rhs += max(0, b["l"] - logone(b["l"]))
    return rhs


def compute_cell_params(b, pre, r, R, N):
    """Compute per-cell parameters (independent of cap)."""
    p, P, k, K, l, L = b["p"], b["P"], b["k"], b["K"], b["l"], b["L"]
    box_mass, box_x, box_w = b["box_mass"], b["box_x"], b["box_w"]
    cells = []
    for i in range(N):
        a = l * i // N
        bb = l * (i + 1) // N
        top = cu(L * (i + 1), N)
        corr = U + du(mu(top, top), 2 * p)
        v1 = cu(L * (N - i), N)
        v2 = cu(L * (N - i - 1), N)
        h1 = mu(v1, phi(min(K, du(v1, p))))
        h2 = mu(v2, phi(min(K, du(v2, p))))
        wt = dd(U + a, 2 * (U + cu(l * (i + 1), N)))
        h = h1 - md(h1 - h2, wt)
        lam = dd(md(pre["lm"], md(U + a, U + a)), corr)
        d_val = du(mu(pre["c"], h), U + md(pre["qhi"], dd(a, P + a)))
        mult = du(mu(cu(L, N), corr), md(U + a, U + bb))

    # slope reductions
        slope = du(mu(max(0, mu(P, K) - l - box_mass), U + R), p)
        spare = max(0, box_w - slope)
        slope -= md(dd(min(a, box_x), P), max(0, box_w - slope))
        if top < box_x and pre["del"] + top > 0:
            cost = dd(md(box_x - top, box_x + top), 2 * mu(P, P))
            save = md(md(spare, max(0, dd(p, U + R) - top)), dd(cost, U + cost))
            slope -= dd(save, pre["del"] + top)

        cells.append({
            "i": i, "a": a, "b": bb, "top": top, "corr": corr,
            "d": d_val, "lam": lam, "mult": mult, "slope": slope,
            "L_mid": cu(L * (2 * i + 1), 2 * N),
        })
    return cells


def coupled_sum(b, pre, cells, r, R, N, use_coupled_cap):
    """Compute the integral sum at a specific r.

    If use_coupled_cap: cap uses p*r/(1+r) (tight, r-dependent).
    Otherwise: cap uses del = P*R/(U+R) (box upper bound, r-independent).
    """
    p, P = b["p"], b["P"]
    beta = b["beta"]
    total = 0
    for c in cells:
        if use_coupled_cap:
            # Tight cap: g(1) <= p*r/(1+r)
            del_r = du(mu(p, r), U + r)
        else:
            # Box cap: g(1) <= P*R/(U+R)
            del_r = pre["del"]
        cap = del_r + c["L_mid"]
        value = optimize(beta, c["d"], P, cap, c["lam"])
        value = min(value, mu(cap, max(0, c["slope"] - dd(c["lam"], P))))
        total += mu(c["mult"], value)
    return total


def main():
    b = LEAF
    N = 2048
    r_lo = 0
    R_hi = 2195  # from C++ debug output

    print("=== R-coupled cap inequality at the [30,32] leaf ===")
    print(f"Box: p=[{b['p']/U:.6f},{b['P']/U:.6f}] "
          f"r=[{r_lo/U:.8f},{R_hi/U:.8f}] "
          f"L=[{b['l']/U:.6f},{b['L']/U:.6f}]")
    print()

    # Precompute at r_lo (for RHS minimum) and at R_hi (for LHS maximum)
    pre_lo = precompute_box(b, r_lo, R_hi)
    cells = compute_cell_params(b, pre_lo, r_lo, R_hi, N)

    # Checker's bound: LHS at R_hi, RHS at r_lo
    sum_box = coupled_sum(b, pre_lo, cells, r_lo, R_hi, N, use_coupled_cap=False)
    rhs_lo = compute_rhs(b, pre_lo, r_lo)
    checker_gap = sum_box - rhs_lo
    print(f"Checker bound:  sum(R_hi)={sum_box}  rhs(r_lo)={rhs_lo}  "
          f"gap={checker_gap}  ratio={sum_box/rhs_lo:.8f}")
    print()

    # Coupled evaluation: sweep r in [r_lo, R_hi]
    print("Coupled evaluation: coupled(r) = sum(r) - rhs(r)")
    print(f"{'r':>12} {'sum(r)':>12} {'rhs(r)':>12} {'coupled(r)':>14}")
    print("-" * 56)

    best_r = r_lo
    best_coupled = None
    n_grid = 20
    for j in range(n_grid + 1):
        r = r_lo + (R_hi - r_lo) * j // n_grid
        pre_r = precompute_box(b, r, r)  # tight box at r
        cells_r = compute_cell_params(b, pre_r, r, r, N)
        s = coupled_sum(b, pre_r, cells_r, r, r, N, use_coupled_cap=True)
        rhs = compute_rhs(b, pre_r, r)
        coupled = s - rhs
        print(f"{r/U:>12.8f} {s:>12} {rhs:>12} {coupled:>14}")
        if best_coupled is None or coupled > best_coupled:
            best_coupled = coupled
            best_r = r

    print()
    print(f"Max coupled(r) = {best_coupled} at r = {best_r/U:.8f}")
    print(f"Checker gap     = {checker_gap}")
    print(f"Improvement     = {checker_gap - best_coupled}")
    print()

    if best_coupled < 0:
        print("RESULT: The coupled bound is NEGATIVE everywhere.")
        print("The r-coupled cap inequality CLOSES the seam at this leaf!")
    elif best_coupled < checker_gap:
        print(f"RESULT: The coupled bound improves the gap by "
              f"{checker_gap - best_coupled} ({(checker_gap - best_coupled)/checker_gap*100:.2f}%).")
        print(f"But max coupled(r) = {best_coupled} >= 0, so the seam is NOT closed.")
    else:
        print("RESULT: The coupled bound does NOT improve over the checker.")

    print()
    print("=== Analysis of the r-dependence ===")
    print("d(sum)/dr > 0: cap increases with r (through del = p*r/(1+r))")
    print("d(rhs)/dr > 0: RHS increases with r (through md(base, r))")
    print("The coupled maximum is where these derivatives balance.")
    print()
    print("If d(sum)/dr < d(rhs)/dr at r=0, then coupled(r) is decreasing")
    print("at r=0 and the maximum is at r=0. The checker's bound")
    print("sum(R_hi) - rhs(r_lo) is then strictly conservative.")


if __name__ == "__main__":
    main()
