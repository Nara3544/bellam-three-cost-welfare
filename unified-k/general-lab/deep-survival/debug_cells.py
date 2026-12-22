#!/usr/bin/env python3
"""Per-cell diagnostic at the seam leaf (supports leaf_test.py section 4).

Replicates decay_valid.py's integral_test cell loop verbatim (primitives
imported from decay_valid.py, unmodified) with per-cell instrumentation, and
VALIDATES the copy by asserting it reproduces mode="exp" and
mode="multi" single-certificate totals exactly.  Then reports, for the
hypothetical deeper certificate [(box_x,box_w),(x1,W2)]:

  - per-cell increment dlo = max(0, cs_lo[1]-cs_hi[0]) and its mass factor,
  - whether the cell is optimize()-active (val_opt < val_slope),
  - whether the slope bound is already floored (slope - dd(lam,P) <= 0),
  - the resulting per-cell value change vs exp mode.

Diagnostic only; no certificate is claimed.  Run: python3 -B debug_cells.py
"""
import importlib.util
import os

HERE = os.path.dirname(os.path.abspath(__file__))
SDV = os.path.normpath(os.path.join(HERE, "..", "startup-decay-valid"))
_spec = importlib.util.spec_from_file_location(
    "decay_valid", os.path.join(SDV, "decay_valid.py"))
dv = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(dv)

U = dv.U
LEAF = dv.LEAF
md, mu, dd, du, cu = dv.md, dv.mu, dv.dd, dv.du, dv.cu
el, phi, logone, optimize = dv.el, dv.phi, dv.logone, dv.optimize
exp_factor_lo, exp_factor_hi = dv.exp_factor_lo, dv.exp_factor_hi


def cell_loop(b, N, mode="exp", thresholds=None, collect=False,
             early_stop=False):
    """Verbatim copy of decay_valid.integral_test's loop (validated below)."""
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
        return False, 0, rhs, None, []

    if mode == "multi":
        if thresholds is None:
            thresholds = [(box_x, box_w)]
        box_x, box_w = thresholds[0]

    total = 0
    stopped = None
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
        mult = du(mu(cu(L, N), corr), md(U + a, U + bb))

        slope = du(mu(max(0, mu(P, K) - l - box_mass), U + R), p)
        spare = max(0, box_w - slope)
        B0 = slope
        info = {}
        if mode == "linear":
            y = dd(min(a, box_x), P)
            slope -= md(y, max(0, box_w - slope))
        elif mode == "exp":
            y = dd(min(a, box_x), P)
            slope -= md(exp_factor_lo(y), max(0, box_w - slope))
        elif mode == "multi":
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
                incs = []
                for i2 in range(1, len(thresholds)):
                    dlo = max(0, cs_lo[i2] - cs_hi[i2 - 1])
                    incs.append((dlo, md(dlo, max(0, thresholds[i2][1] - B0))))
                    sub += md(dlo, max(0, thresholds[i2][1] - B0))
                slope -= sub
                info["incs"] = incs
                info["sub"] = sub
            else:
                y0 = dd(min(a, thresholds[0][0]), P)
                slope -= md(exp_factor_lo(y0), max(0, thresholds[0][1] - B0))
        else:
            raise ValueError(mode)

        if top < box_x and del_ + top > 0:
            cost = dd(md(box_x - top, box_x + top), 2 * mu(P, P))
            save = md(md(spare, max(0, dd(p, U + R) - top)), dd(cost, U + cost))
            slope -= dd(save, del_ + top)

        val_opt = optimize(beta, d_val, P, cap, lam)
        val_slope = mu(cap, max(0, slope - dd(lam, P)))
        value = min(val_opt, val_slope)
        total += mu(mult, value)
        if collect:
            info.update({"i": i, "a": a, "val_opt": val_opt,
                         "val_slope": val_slope, "value": value,
                         "slope_after": slope, "lam_div": dd(lam, P),
                         "mult": mult, "cap": cap})
            cells.append(info)
        if early_stop and total >= rhs:
            stopped = i
            return False, total, rhs, stopped, cells
    return total < rhs, total, rhs, stopped, cells


def main():
    box_x, box_w = LEAF["box_x"], LEAF["box_w"]
    L = LEAF["L"]
    B0 = du(mu(max(0, mu(LEAF["P"], LEAF["K"]) - LEAF["l"] - LEAF["box_mass"]), U + LEAF["R"]), LEAF["p"])

    for N in (2048, 4096):
        # validation: the copy reproduces decay_valid exactly
        for mode, thr in (("exp", None), ("linear", None),
                          ("multi", [(box_x, box_w)])):
            mine = cell_loop(LEAF, N, mode=mode, thresholds=thr)
            theirs = dv.integral_test(LEAF, N, mode=mode, thresholds=thr,
                                      early_stop=False)
            assert mine[:4] == theirs, (mode, mine[:4], theirs)
        print(f"validation N={N}: cell-loop copy reproduces "
              f"linear/exp/multi-single totals exactly. OK")

        _, tot_exp, rhs, _, cells_exp = cell_loop(LEAF, N, mode="exp",
                                                 collect=True)
        right = [c for c in cells_exp if c["a"] > box_x]
        n_opt_right = sum(1 for c in right if c["val_opt"] < c["val_slope"])
        print(f"  exp mode N={N}: {len(cells_exp)} cells; cells with "
              f"a > box_x: {len(right)}, of which optimize-active: "
              f"{n_opt_right}")
        for frac in (1, 2, 4):
            x1 = box_x + (L - box_x) * frac // 4
            if x1 <= box_x:
                continue
            for W2, tag in ((107712356, "W2_diag"), (LEAF["box_mass"], "box_mass")):
                thr = [(box_x, box_w), (x1, W2)]
                ok, tot, rhs2, stop, cells = cell_loop(
                    LEAF, N, mode="multi", thresholds=thr, collect=True)
                n_pos_sub = sum(1 for c in cells
                                if c.get("incs") and c["incs"][0][1] > 0)
                changed = sum(1 for c, e in zip(cells, cells_exp)
                              if c["value"] != e["value"])
                masked = sum(1 for c in cells
                             if c.get("incs") and c["incs"][0][1] > 0
                             and c["val_opt"] <= c["val_slope"])
                print(f"  x1={x1/U:.6f} W2={tag}: full_gap={tot - rhs} "
                      f"(exp {tot_exp - rhs}); positive-increment cells: "
                      f"{n_pos_sub}, value changed vs exp: {changed}, "
                      f"optimize-masked: {masked}")
        print()
    print("B0 =", B0, f"({B0/U:.6f})")


if __name__ == "__main__":
    main()
