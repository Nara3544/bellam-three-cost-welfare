#!/usr/bin/env python3
"""Valid later-level decay deduction at the [30,32] startup seam.

Exact fixed-point replica of the inherited C++ integral() (same primitives
and rounding as generated_source.cpp / reconcile_threshold.py), with the
WINDOW slope subtraction replaced by the corrected deduction of
startup-jumps/README.md's last section:

    Z(s) <= B - (exp(min(s,x0)/p) - 1) * max(0, W - B)

where B >= Z(0) is the budget upper bound (J_hi - box_mass)*(1+R)/p,
W = box_w is the certified first-level mass at level >= 1 + box_x, and the
exp factor is bounded below DIRECTED by el(y)-U with y = dd(min(a,box_x),P)
(a = cell left endpoint; el is the inherited degree-16 Taylor lower bound,
so el(y)-U <= exp(y)-1 <= exp(min(s,x0)/p)-1; md rounds the product down).

Modes:
  linear  C++ baseline: factor = dd(min(a,box_x),P)  (exp(x)-1 >= x).
  exp     valid exponential refinement (README last section).
  multi   nested multi-threshold form (summation by parts, no double
          count); with the single actual certificate [(box_x,box_w)] it
          must reproduce exp exactly (consistency check).

The full-mass subtraction of startup-jumps section 2 is NOT implemented
here: verify_deduction.py proves it unsound (atom at u=1), and its 91%
figure is not used anywhere in this directory.

Subcommands:
  leaf       leaf box at r=0: linear vs exp vs multi, N in {2048,4096,8192},
             early-stop result plus full-sum gap.
  rsweep     binary-search the pointwise r threshold at the leaf box
             (diagnostic: box params held at leaf values), linear vs exp.
  neighbors  test boxes extracted near the seam by extract_neighbor_boxes.py
             (real per-box box_mass/box_x/box_w); validates the linear mode
             against the C++-printed result, then reports exp mode.
  all        leaf + rsweep + neighbors (if the JSON exists).

Run: python3 -B decay_valid.py all
"""
from math import isqrt
import json
import os
import sys

U = 10**9
A = 4075 * U // 1000
HERE = os.path.dirname(os.path.abspath(__file__))


def up(x, y):
    return (x + y - 1) // y


def md(x, y):
    assert x >= 0 and y >= 0
    return x * y // U


def mu(x, y):
    assert x >= 0 and y >= 0
    return up(x * y, U)


def dd(x, y):
    assert x >= 0 and y > 0
    return x * U // y


def du(x, y):
    assert x >= 0 and y > 0
    return up(x * U, y)


def cu(x, n):
    assert x >= 0 and n > 0
    return (x + n - 1) // n


def sd(x):
    assert x >= 0
    if not x:
        return 0
    return isqrt(x * U)


def su(x):
    return sd(x) + 1


def el(x):
    assert 0 <= x <= 2 * U
    v = U
    for j in range(16, 0, -1):
        v = U + md(x, v) // j
    return v


def phi(x):
    assert 0 <= x <= 2 * U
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


# Reported seam leaf (startup-jumps README section 1.3, C++ debug extract):
LEAF = {
    "p": 20969373267, "P": 20969861837,
    "k": 430612371,   "K": 430631494,
    "l": 388389314,   "L": 388408202,
    "r": 0,           "R": 2195,
    "box_mass": 1935868610,
    "box_x": 335350223,
    "box_w": 1809295841,
    "beta": 393353031,
    "price": 870000000,
    "error": 80870000,
}


def exp_factor_lo(y):
    """Directed lower bound on exp(y/U)-1; falls back to linear y/U."""
    if y <= 2 * U:
        return el(y) - U
    return y


def exp_factor_hi(y):
    """Directed upper bound on exp(y/U)-1 (None outside phi's domain)."""
    if y <= 2 * U:
        return mu(y, phi(y))
    return None


def integral_test(b, N, mode="linear", thresholds=None, early_stop=True):
    """Exact replica of C++ integral() with configurable WINDOW subtraction.

    b: dict with p,P,k,K,r,R,l,L,box_mass,box_x,box_w,beta,price,error.
    mode: "linear" | "exp" | "multi".
    thresholds: for "multi", list of (x_i, W_i) with x increasing and W
        nonincreasing (nested certificates).  Defaults to [(box_x,box_w)].
    Returns (ok, total, rhs, stopped_cell_or_None).
    """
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
    rhs = md(base, r + md(U + dd(U, qhi), tail)) - error + max(0, l - logone(l))
    if rhs <= 0:
        return False, 0, rhs, None

    if mode == "multi":
        if thresholds is None:
            thresholds = [(box_x, box_w)]
        # INITIAL_RATIO below still uses the first threshold's certificate.
        box_x, box_w = thresholds[0]

    total = 0
    stopped = None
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

        # B0: budget upper bound on Z(0) = integral K(1,u) dnu.
        slope = du(mu(max(0, mu(P, K) - l - box_mass), U + R), p)
        spare = max(0, box_w - slope)

        if mode == "linear":
            y = dd(min(a, box_x), P)
            slope -= md(y, max(0, box_w - slope))
        elif mode == "exp":
            y = dd(min(a, box_x), P)
            slope -= md(exp_factor_lo(y), max(0, box_w - slope))
        elif mode == "multi":
            B0 = slope
            cs_lo, cs_hi = [], []
            ok_domain = True
            for (xi, _Wi) in thresholds:
                yi = dd(min(a, xi), P)
                cs_lo.append(exp_factor_lo(yi))
                hi = exp_factor_hi(yi)
                if hi is None:
                    ok_domain = False
                cs_hi.append(hi)
            if ok_domain:
                sub = md(cs_lo[0], max(0, thresholds[0][1] - B0))
                for i2 in range(1, len(thresholds)):
                    dlo = max(0, cs_lo[i2] - cs_hi[i2 - 1])
                    sub += md(dlo, max(0, thresholds[i2][1] - B0))
                slope -= sub
            else:
                # sound fallback: first threshold only, exp factor
                y0 = dd(min(a, thresholds[0][0]), P)
                slope -= md(exp_factor_lo(y0), max(0, thresholds[0][1] - B0))
        else:
            raise ValueError(mode)

        # INITIAL_RATIO reduction (inherited, unchanged; uses spare stored
        # before the WINDOW subtraction).
        if top < box_x and del_ + top > 0:
            cost = dd(md(box_x - top, box_x + top), 2 * mu(P, P))
            save = md(md(spare, max(0, dd(p, U + R) - top)), dd(cost, U + cost))
            slope -= dd(save, del_ + top)

        val_opt = optimize(beta, d_val, P, cap, lam)
        val_slope = mu(cap, max(0, slope - dd(lam, P)))
        value = min(val_opt, val_slope)
        total += mu(mult, value)
        if early_stop and total >= rhs:
            stopped = i
            return False, total, rhs, stopped
    return total < rhs, total, rhs, stopped


def show(label, res):
    ok, total, rhs, stopped = res
    gap = total - rhs
    print(f"  {label:34s} ok={str(ok):5s} sum={total:>12d} rhs={rhs:>12d} "
          f"gap={gap:>10d} stop@{stopped}")


def cmd_leaf():
    print("=== Leaf box (reported seam), r=0, R=2195 ===")
    print(f"  p=[{LEAF['p']/U:.6f},{LEAF['P']/U:.6f}] "
          f"k=[{LEAF['k']/U:.6f},{LEAF['K']/U:.6f}] "
          f"L=[{LEAF['l']/U:.6f},{LEAF['L']/U:.6f}]")
    print(f"  box_mass={LEAF['box_mass']/U:.6f} box_x={LEAF['box_x']/U:.6f} "
          f"box_w={LEAF['box_w']/U:.6f}")
    for N in (2048, 4096, 8192):
        print(f"  --- N={N} ---")
        for mode in ("linear", "exp", "multi"):
            res_es = integral_test(LEAF, N, mode=mode, early_stop=True)
            res_full = integral_test(LEAF, N, mode=mode, early_stop=False)
            show(f"{mode} early-stop", res_es)
            show(f"{mode} full-sum ", res_full)
        # consistency: multi with the single actual certificate == exp
        r_exp = integral_test(LEAF, N, mode="exp", early_stop=False)
        r_multi = integral_test(LEAF, N, mode="multi",
                                thresholds=[(LEAF["box_x"], LEAF["box_w"])],
                                early_stop=False)
        assert r_exp == r_multi, "multi(single) != exp: consistency failure"
        print(f"  consistency: multi([(box_x,box_w)]) == exp exactly: OK")
    print()


def cmd_rsweep():
    print("=== Pointwise r threshold at the leaf box (diagnostic; box params")
    print("    held at leaf values, R = r + 2195, N=2048, early stop) ===")
    results = {}
    for mode in ("linear", "exp"):
        lo, hi = 0, 50_000_000
        for _ in range(22):
            mid = (lo + hi) // 2
            b = dict(LEAF)
            b["r"] = mid
            b["R"] = mid + 2195
            ok, total, rhs, _ = integral_test(b, 2048, mode=mode, early_stop=True)
            if ok:
                hi = mid
            else:
                lo = mid
        results[mode] = hi
        print(f"  {mode:8s} threshold r* ~= {hi/U:.8f}")
    d = results["exp"] - results["linear"]
    print(f"  exp - linear threshold shift: {d} fixed units ({d/U:.8f})")
    print("  NOTE: diagnostic only -- in the real checker box_mass/box_x/box_w")
    print("  are recomputed per box; see 'neighbors' for per-box certification.")
    print()
    return results


def cmd_neighbors(limit=60):
    path = os.path.join(HERE, "neighbor_boxes.json")
    if not os.path.exists(path):
        print("neighbor_boxes.json not found; run extract_neighbor_boxes.py first.")
        return None
    raw = json.load(open(path))
    # translate extraction keys (bm/bx/bw/pr/er) to replica keys
    boxes = []
    for b in raw:
        boxes.append({
            "p": b["p"], "P": b["P"], "k": b["k"], "K": b["K"],
            "r": b["r"], "R": b["R"], "l": b["l"], "L": b["L"],
            "box_mass": b["bm"], "box_x": b["bx"], "box_w": b["bw"],
            "beta": b["beta"], "price": b["pr"], "error": b["er"],
            "ok": b["ok"], "dep": b.get("dep", -1),
        })
    print(f"=== Neighbor boxes near the seam: {len(boxes)} extracted ===")
    # nearest first
    def dist(b):
        return (abs(b["p"] - LEAF["p"]) + abs(b["k"] - LEAF["k"])
                + abs(b["l"] - LEAF["l"]))
    boxes.sort(key=dist)
    boxes = boxes[:limit]
    n_val_ok = 0
    n_val_bad = 0
    rows = []
    for b in boxes:
        lin = integral_test(b, 2048, mode="linear", early_stop=True)
        lin_full = integral_test(b, 2048, mode="linear", early_stop=False)
        exp_es = integral_test(b, 2048, mode="exp", early_stop=True)
        exp_full = integral_test(b, 2048, mode="exp", early_stop=False)
        cpp_ok = bool(b.get("ok", False))
        match = (lin[0] == cpp_ok)
        if match:
            n_val_ok += 1
        else:
            n_val_bad += 1
        rows.append({
            "p": b["p"], "P": b["P"], "k": b["k"], "K": b["K"],
            "r": b["r"], "R": b["R"], "l": b["l"], "L": b["L"],
            "box_mass": b["box_mass"], "box_x": b["box_x"], "box_w": b["box_w"],
            "cpp_ok": cpp_ok, "replica_linear_ok": lin[0], "match": match,
            "exp_ok": exp_es[0], "exp_full_gap": exp_full[1] - exp_full[2],
            "lin_full_gap": lin_full[1] - lin_full[2],
        })
    print(f"  replica(linear) vs C++ deep result: {n_val_ok} match, "
          f"{n_val_bad} MISMATCH")
    print(f"  {'p':>12} {'k':>11} {'l':>11} {'bm':>8} {'bx':>8} {'bw':>8} "
          f"{'cpp':>5} {'lin':>5} {'exp':>5} {'exp_gap':>10}")
    for r in rows:
        print(f"  {r['p']/U:>12.6f} {r['k']/U:>11.6f} {r['l']/U:>11.6f} "
              f"{r['box_mass']/U:>8.4f} {r['box_x']/U:>8.4f} {r['box_w']/U:>8.4f} "
              f"{str(r['cpp_ok']):>5} {str(r['replica_linear_ok']):>5} "
              f"{str(r['exp_ok']):>5} {r['exp_full_gap']:>10d}")
    n_exp_pass = sum(1 for r in rows if r["exp_ok"])
    n_lin_pass = sum(1 for r in rows if r["replica_linear_ok"])
    print(f"  linear-mode passes: {n_lin_pass}/{len(rows)}; "
          f"exp-mode passes: {n_exp_pass}/{len(rows)}")
    print(f"  CERTIFICATION SCOPE: only the {len(rows)} boxes listed above were")
    print(f"  tested, each with its own C++-extracted box_mass/box_x/box_w;")
    print(f"  exp-mode passes: {n_exp_pass} boxes (listed). No band claim.")
    out = os.path.join(HERE, "neighbor_results.json")
    json.dump(rows, open(out, "w"), indent=1)
    print(f"  wrote {out}")
    print()
    return rows


def main():
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which in ("leaf", "all"):
        cmd_leaf()
    if which in ("rsweep", "all"):
        cmd_rsweep()
    if which in ("neighbors", "all"):
        cmd_neighbors()


if __name__ == "__main__":
    main()
