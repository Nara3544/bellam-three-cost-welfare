#!/usr/bin/env python3
"""Per-cell diagnostic: decompose the integral sum at the seam leaf.

Reproduces decay_valid.py's integral_test (exp mode) cell-by-cell and
reports, for each cell:
  - whether optimize() or the slope bound is active (the min)
  - the optimize() parameters (beta, d, cap, lam)
  - the per-cell unrestricted maximizer g* and maximum value
  - the cell's contribution to the total sum

The goal is to understand whether the per-cell optimize() maximizers
are mutually compatible (can a single function g(.) achieve all of them
simultaneously?) and whether a joint bound coupling cells via a shared
moment budget could reduce the total.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "startup-decay-valid"))
from decay_valid import (U, LEAF, up, md, mu, dd, du, cu, sd, su, el, phi,
                         logone, optimize, exp_factor_lo)


def cell_params(b, i, N):
    """Replicate the per-cell parameter computation from integral_test."""
    p, P, k, K = b["p"], b["P"], b["k"], b["K"]
    r, R, l, L = b["r"], b["R"], b["l"], b["L"]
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

    # slope (exp mode)
    slope = du(mu(max(0, mu(P, K) - l - box_mass), U + R), p)
    spare = max(0, box_w - slope)
    y = dd(min(a, box_x), P)
    slope -= md(exp_factor_lo(y), max(0, box_w - slope))
    if top < box_x and del_ + top > 0:
        cost = dd(md(box_x - top, box_x + top), 2 * mu(P, P))
        save = md(md(spare, max(0, dd(p, U + R) - top)), dd(cost, U + cost))
        slope -= dd(save, del_ + top)

    val_opt = optimize(beta, d_val, P, cap, lam)
    val_slope = mu(cap, max(0, slope - dd(lam, P)))
    value = min(val_opt, val_slope)

    return {
        "i": i, "a": a, "bb": bb, "top": top, "cap": cap, "lam": lam,
        "d_val": d_val, "mult": mult, "h": h, "corr": corr,
        "slope": slope, "spare": spare,
        "val_opt": val_opt, "val_slope": val_slope, "value": value,
        "beta": beta, "P": P,
        "active": "opt" if val_opt <= val_slope else "slope",
        "contrib": mu(mult, value),
    }


def unrestricted_max(beta, d, p, lam):
    """Compute the unrestricted maximum of beta*d*g/(d+g) - lam*g/(p-g).

    Returns (g_star, f_star) as floats (scaled by U).
    The closed form: f* = d/(p+d) * (sqrt(beta*p) - sqrt(lam))^2_+
    achieved at g* = d*(sqrt(beta*p) - sqrt(lam)) / (sqrt(beta*d/p) + sqrt(lam)) ... see derivation.
    """
    import math
    if d == 0 or mu(beta, p) <= lam:
        return 0.0, 0.0
    beta_f = beta / U
    d_f = d / U
    p_f = p / U
    lam_f = lam / U
    # f(g) = beta*d*g/(d+g) - lam*g/(p-g)
    # f'(g) = beta*d^2/(d+g)^2 - lam*p/(p-g)^2 = 0
    # sqrt(beta)*d/(d+g) = sqrt(lam*p)/(p-g)
    # Let A = sqrt(beta)*d, B = sqrt(lam*p)
    # A*(p-g) = B*(d+g) => A*p - A*g = B*d + B*g => g*(A+B) = A*p - B*d
    A = math.sqrt(beta_f) * d_f
    B = math.sqrt(lam_f * p_f)
    if A * p_f <= B * d_f:
        return 0.0, 0.0
    g_star = (A * p_f - B * d_f) / (A + B)
    # f(g*) = beta*d*g*/(d+g*) - lam*g*/(p-g*)
    f_star = beta_f * d_f * g_star / (d_f + g_star) - lam_f * g_star / (p_f - g_star)
    return g_star, f_star


def main():
    N = 2048
    b = LEAF
    print(f"=== Per-cell diagnostic at leaf, N={N}, exp mode ===")
    print(f"box_mass={b['box_mass']/U:.6f} box_x={b['box_x']/U:.6f} box_w={b['box_w']/U:.6f}")
    print(f"beta={b['beta']/U:.6f} price={b['price']/U:.6f} error={b['error']/U:.6f}")
    print()

    cells = []
    total = 0
    for i in range(N):
        cp = cell_params(b, i, N)
        cells.append(cp)
        total += cp["contrib"]

    # Summary statistics
    n_opt = sum(1 for c in cells if c["active"] == "opt")
    n_slope = sum(1 for c in cells if c["active"] == "slope")
    sum_opt = sum(c["contrib"] for c in cells if c["active"] == "opt")
    sum_slope = sum(c["contrib"] for c in cells if c["active"] == "slope")

    print(f"Total sum: {total}")
    print(f"optimize-active cells: {n_opt} (contrib {sum_opt})")
    print(f"slope-active cells:    {n_slope} (contrib {sum_slope})")
    print()

    # For optimize-active cells, compute the unrestricted maximizer
    print("=== Optimize-active cells: unrestricted maximizer analysis ===")
    print(f"{'i':>5} {'a/U':>8} {'cap/U':>8} {'lam/U':>10} {'d/U':>10} "
          f"{'g*/U':>8} {'f*/U':>10} {'val_opt/U':>10} {'cap?':>5}")
    opt_cells = [c for c in cells if c["active"] == "opt"]
    # Show a sample: first 10, middle 10, last 10
    indices = list(range(min(10, len(opt_cells)))) + \
              list(range(max(0, len(opt_cells)//2 - 5), min(len(opt_cells), len(opt_cells)//2 + 5))) + \
              list(range(max(0, len(opt_cells) - 10), len(opt_cells)))
    seen = set()
    for idx in indices:
        if idx in seen or idx >= len(opt_cells):
            continue
        seen.add(idx)
        c = opt_cells[idx]
        g_star, f_star = unrestricted_max(c["beta"], c["d_val"], c["P"], c["lam"])
        capped = "yes" if g_star * U > c["cap"] else "no"
        print(f"{c['i']:>5} {c['a']/U:>8.4f} {c['cap']/U:>8.4f} {c['lam']/U:>10.6f} "
              f"{c['d_val']/U:>10.4f} {g_star:>8.4f} {f_star:>10.6f} "
              f"{c['val_opt']/U:>10.6f} {capped:>5}")

    # Check: how many optimize-active cells are cap-limited vs unrestricted?
    n_capped = 0
    n_unrestricted = 0
    g_stars = []
    for c in opt_cells:
        g_star, f_star = unrestricted_max(c["beta"], c["d_val"], c["P"], c["lam"])
        g_stars.append((c["i"], c["a"], g_star, c["cap"]))
        if g_star * U >= c["cap"]:
            n_capped += 1
        else:
            n_unrestricted += 1
    print(f"\nCap-limited: {n_capped}, unrestricted: {n_unrestricted}")

    # Check compatibility: are the g* values monotone? Continuous?
    print("\n=== Maximizer compatibility ===")
    print("g* values across optimize-active cells (sampled):")
    for i in range(0, len(g_stars), max(1, len(g_stars) // 20)):
        idx, a, g_star, cap = g_stars[i]
        print(f"  cell {idx:>5} a={a/U:.4f}  g*={g_star:.6f}  cap={cap/U:.6f}")

    # Check if g* is monotone in a
    monotone = all(g_stars[i][2] <= g_stars[i+1][2] + 1e-12
                   for i in range(len(g_stars)-1))
    print(f"\ng* monotone nondecreasing in cell index: {monotone}")

    # The key question: can a single function g(s) achieve all per-cell maxima?
    # g must satisfy: 0 <= g < p, g <= p - q + s (the cap)
    # From BRIDGE: g(1+s) <= p - q + s
    # Also g is related to P - P_0 where P is 1-Lipschitz nonincreasing

    # Check the variation of g* between adjacent cells
    print("\n=== Adjacent-cell g* variation ===")
    max_jump = 0.0
    max_jump_idx = -1
    for i in range(len(g_stars) - 1):
        jump = abs(g_stars[i+1][2] - g_stars[i][2])
        if jump > max_jump:
            max_jump = jump
            max_jump_idx = i
    print(f"Max |g*_{i+1} - g*_i|: {max_jump:.6f} at index {max_jump_idx}")
    if max_jump_idx >= 0:
        c1 = opt_cells[max_jump_idx]
        c2 = opt_cells[max_jump_idx + 1]
        print(f"  cell {c1['i']}: a={c1['a']/U:.6f} g*={g_stars[max_jump_idx][2]:.6f}")
        print(f"  cell {c2['i']}: a={c2['a']/U:.6f} g*={g_stars[max_jump_idx+1][2]:.6f}")
        da = (c2['a'] - c1['a']) / U
        print(f"  cell width da={da:.8f}, jump/da={max_jump/da:.2f}")

    # Now compute: what would the joint bound give?
    # If g must be L-Lipschitz (from P being 1-Lipschitz and P_0 having bounded derivative),
    # then |g(s1) - g(s2)| <= L*|s1-s2|.
    # From BRIDGE: P is 1-Lipschitz, P_0(z) = Y(z)/x(z).
    # g = P - P_0, so g' = P' - P_0'. |P'| <= 1. P_0' = ?
    # Actually from BRIDGE: g(z) <= p - q + s where z = 1+s, so g(1+s) <= p - q + s.
    # This means g grows at most linearly with slope 1.
    # Also g >= 0.

    print("\n=== Moment budget analysis ===")
    # From BRIDGE eq (9): integral of g/(p-g) ds is bounded.
    # Compute the per-cell g*/(p-g*) and see the total "moment" used.
    p_f = b["P"] / U
    total_moment = 0.0
    for idx, a, g_star, cap in g_stars:
        if g_star < p_f:
            total_moment += g_star / (p_f - g_star) * (b["l"] / U / N)
    print(f"Total moment sum g*/(p-g*) * ds over optimize-active cells: {total_moment:.6f}")
    print(f"(cell width ds = L/N = {b['l']/U/N:.8f})")

    # What does BRIDGE eq (9) allow?
    # Delta >= e^k * [r + (1+1/q) * integral g/(p-g) ds]
    # At the leaf: k=0.4306, r=0, q = p/(1+r) = p (since r=0)
    import math
    k_f = b["k"] / U
    p_f = b["p"] / U
    q_f = p_f / (1 + b["r"] / U)  # q = p/(1+r)
    e_k = math.exp(k_f)
    # Delta <= A_+ = 4.05 (from domain constraints)
    # So: integral g/(p-g) ds <= (Delta * e^{-k} - r) / (1 + 1/q)
    # With Delta <= 4.05, r=0:
    A_plus = 4.05
    max_moment = (A_plus * math.exp(-k_f) - b["r"]/U) / (1 + 1/q_f)
    print(f"BRIDGE eq(9) moment budget (Delta<={A_plus}): {max_moment:.6f}")
    print(f"Moment used by per-cell maximizers: {total_moment:.6f}")
    print(f"Ratio: {total_moment/max_moment:.4f}")

    # Save detailed results
    import json
    results = {
        "N": N,
        "total": total,
        "n_opt": n_opt,
        "n_slope": n_slope,
        "sum_opt": sum_opt,
        "sum_slope": sum_slope,
        "n_capped": n_capped,
        "n_unrestricted": n_unrestricted,
        "total_moment": total_moment,
        "max_moment_bridge": max_moment,
        "g_stars": [(int(idx), int(a), float(g), int(cap)) for idx, a, g, cap in g_stars],
    }
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "diagnose_results.json")
    with open(out, "w") as f:
        json.dump(results, f, indent=1)
    print(f"\nWrote {out}")


if __name__ == "__main__":
    main()
