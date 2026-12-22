#!/usr/bin/env python3
"""Targeted follow-up for C2:
1. Verify k=7 no_collapse_flatten hit at n_grid=512 and check k=4,5,6 for simpler no_collapse hits.
2. Hunt aggressively for ANY no_collapse BOTH-ACTIVE (theta_1(1) > ell_F AND c_1^X > ell_X) failure (k=4..8),
   including single retained holes l >= c_1!
3. Verify C2a all_raise hits at t_frac in {1e-5, 1e-4, 1e-3, 1e-2} and check whether k=5,6,7 all_raise
   can also lie strictly inside (K_D^(k), K_D^(k-1)) (k=3,4 already do!).
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
BREAKER_DIR = HERE.parent.parent / "breaker"
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(BREAKER_DIR))
import canonical_k as ck  # noqa: E402
import primal_lp as pl  # noqa: E402
import attack_c2_primal as c2  # noqa: E402


def main() -> None:
    t0 = time.time()
    rng = np.random.default_rng(20261224)
    d2 = json.loads((HERE / "c2_results.json").read_text())
    refs = c2.load_ref_staircases()

    print("=== 1. Re-checking k=7 no_collapse_flatten hit at n_grid=512 ===")
    rec7 = d2["c2b_hole_flattening"]["best_by_category"]["no_collapse_flatten"]
    s7 = ck.float_seller_from_aY(rec7["a"], rec7["Y"])
    X7 = pl.build_contact_competitor(s7, mode="flatten_all")
    kF7 = pl.solve_K_star(s7, n_grid=512)
    kX7 = pl.solve_K_star(X7, n_grid=512)
    lp7 = pl.solve_worst_buyer_lp(s7, max_cg_iters=15, n_grid=512)
    e10_7 = pl.evaluate_eq10(s7, X7, lp7["M1"], 1.0 - lp7["gamma_lp"], n_grid=512, also_decompose=True)
    print(f"  k=7 gF(512)={kF7['gamma']:.12f} lp={lp7['gamma_lp']:.12f} gX(512)={kX7['gamma']:.12f} dg={kX7['gamma']-lp7['gamma_lp']:+.8f}")
    print(f"  S_X(K_F)={e10_7['S_X_at_K']:.10f} rhs_dir={e10_7['rhs_direct']:+.6e} rhs_dec={e10_7['rhs_decomp']:+.6e} H2={e10_7['H2_holds']}")

    print("\n=== 2. Hunting for simpler k=4,5 no_collapse_flatten failures (at K = K(F)) ===")
    extra_nocoll = {}
    for k in (4, 5, 6):
        m = k - 1
        best = None
        for trial in range(40):
            # Hole (0, r) with r = 2 or 3, forcing l < ell_F while c_1^X just near ell_X!
            a0 = 10.0 ** rng.uniform(-2.0, -0.4, m)
            a0[0] = float(rng.uniform(0.02, 0.15))
            a0[1] = float(rng.uniform(0.15, 0.55))
            # Y_1 < Y_2 (bypass!) and Y_2 near 1 - tiny
            y2 = float(rng.uniform(0.90, 0.995))
            y1 = y2 * float(rng.uniform(0.45, 0.92))
            YY0 = [y1, y2] + [y2 * float(rng.uniform(0.4, 0.95)) for _ in range(m - 2)]
            if k >= 4 and trial % 2 == 0:
                YY0[2] = y2 * float(rng.uniform(0.95, 1.0))
            u0 = np.array(list(a0) + YY0, dtype=float)

            def obj(u):
                aa = [float(x) for x in u[:m]]
                yy = [float(x) for x in u[m:]]
                if any(x <= 0.003 or x >= 0.85 for x in aa) or any(y <= 0.05 or y >= 0.998 for y in yy):
                    return 10.0
                if yy[0] >= yy[1]:
                    return 10.0
                st = ck.float_seller_from_aY(aa, yy)
                if st is None:
                    return 10.0
                Xf = pl.build_contact_competitor(st, mode="flatten_all")
                if Xf is None or Xf[0] < k:
                    return 10.0
                gF = pl.solve_K_star(st, n_grid=96)["gamma"]
                gX = pl.solve_K_star(Xf, n_grid=96)["gamma"]
                return -(gX - gF)

            res = minimize(obj, u0, method="Nelder-Mead", options={"maxiter": 250})
            aa_o = [float(x) for x in res.x[:m]]
            yy_o = [float(x) for x in res.x[m:]]
            st_o = ck.float_seller_from_aY(aa_o, yy_o)
            if st_o is None:
                continue
            Xf = pl.build_contact_competitor(st_o, mode="flatten_all")
            if Xf is None or Xf[0] < k:
                continue
            gF = pl.solve_K_star(st_o, n_grid=256)["gamma"]
            gX = pl.solve_K_star(Xf, n_grid=256)["gamma"]
            dg = gX - gF
            if best is None or dg > best["d_gamma"]:
                K_F = gF / (1.0 - gF)
                ell_F = st_o[10] / K_F
                ell_X = Xf[10] / K_F
                th1 = ck.float_theta_at(st_o[5], st_o[6], 1.0)[0][0]
                best = {
                    "k": k, "gamma_F": gF, "gamma_X": gX, "d_gamma": dg, "K_F": K_F,
                    "a": aa_o, "Y": yy_o, "c_F": list(st_o[5]), "c_X": list(Xf[5]),
                    "actF": th1 > ell_F, "actX": Xf[5][1] > ell_X,
                    "ell_F": ell_F, "ell_X": ell_X, "th1": th1,
                }
        print(
            f"  k={k}: best dg={best['d_gamma']:+.6f} (gF={best['gamma_F']:.6f}, gX={best['gamma_X']:.6f}), "
            f"actF={best['actF']}, actX={best['actX']}, a={[round(x,4) for x in best['a']]}, Y={[round(x,4) for x in best['Y']]}",
            flush=True,
        )
        if best["d_gamma"] > 1e-8:
            extra_nocoll[str(k)] = best

    print("\n=== 3. Hunting for BOTH-ACTIVE no-collapse (l >= c_1) failure at k=4,5,6,7 ===")
    bothact_best = {}
    for k in (4, 5, 6, 7):
        m = k - 1
        best = None
        for trial in range(30):
            # Forced retained hole skipping c_2 (or c_3): Y_1 > Y_3 > Y_2, AND keep theta_1(1) = 1 - Y_1 > ell_F!
            a0 = 10.0 ** rng.uniform(-2.0, -0.5, m)
            if trial % 2 == 0:
                a0[1] = float(rng.uniform(0.15, 0.5))
                a0[2] = float(rng.uniform(0.15, 0.5))
            y1 = float(rng.uniform(0.70, 0.90))
            y3 = y1 * float(rng.uniform(0.75, 0.995))
            y2 = y3 * float(rng.uniform(0.35, 0.98))
            yy0 = [y1, y2, y3] + [y3 * float(rng.uniform(0.6, 0.98)) for _ in range(m - 3)]
            u0 = np.array(list(a0) + [y1, y3 / y1, y2 / y3] + [yy0[i] / yy0[i - 1] for i in range(3, m)], dtype=float)

            def unpack(u):
                aa = [float(x) for x in u[:m]]
                y_1 = float(u[m])
                y_3 = y_1 * float(u[m + 1])
                y_2 = y_3 * float(u[m + 2])
                yy = [y_1, y_2, y_3]
                cur = y_3
                for rv in u[m + 3 :]:
                    cur *= float(rv)
                    yy.append(cur)
                return aa, yy

            def obj(u):
                aa, yy = unpack(u)
                if any(x <= 0.003 or x >= 0.8 for x in aa) or any(y <= 0.05 or y >= 0.995 for y in yy):
                    return 10.0
                if not (yy[0] > yy[2] > yy[1]):
                    return 10.0
                st = ck.float_seller_from_aY(aa, yy)
                if st is None:
                    return 10.0
                Xf = pl.build_contact_competitor(st, mode="flatten_all")
                if Xf is None or Xf[0] < k:
                    return 10.0
                kF = pl.solve_K_star(st, n_grid=96)
                K_F = kF["K"]
                ell_F = st[10] / K_F
                ell_X = Xf[10] / K_F
                th1 = ck.float_theta_at(st[5], st[6], 1.0)[0][0]
                pen = 0.0
                if th1 <= ell_F + 1e-4:
                    pen += 10.0 * (ell_F + 1e-4 - th1) + 0.05
                if Xf[5][1] <= ell_X + 1e-4:
                    pen += 10.0 * (ell_X + 1e-4 - Xf[5][1]) + 0.05
                gX = pl.solve_K_star(Xf, n_grid=96)["gamma"]
                return -(gX - kF["gamma"]) + pen

            res = minimize(obj, u0, method="Nelder-Mead", options={"maxiter": 250})
            aa_o, yy_o = unpack(res.x)
            st_o = ck.float_seller_from_aY(aa_o, yy_o)
            if st_o is None:
                continue
            Xf = pl.build_contact_competitor(st_o, mode="flatten_all")
            if Xf is None or Xf[0] < k:
                continue
            kF = pl.solve_K_star(st_o, n_grid=256)
            K_F = kF["K"]
            ell_F = st_o[10] / K_F
            ell_X = Xf[10] / K_F
            th1 = ck.float_theta_at(st_o[5], st_o[6], 1.0)[0][0]
            if th1 > ell_F and Xf[5][1] > ell_X:
                gX = pl.solve_K_star(Xf, n_grid=256)["gamma"]
                dg = gX - kF["gamma"]
                if best is None or dg > best["d_gamma"]:
                    best = {
                        "k": k, "gamma_F": kF["gamma"], "gamma_X": gX, "d_gamma": dg,
                        "a": aa_o, "Y": yy_o, "c_F": list(st_o[5]), "c_X": list(Xf[5]),
                    }
        if best is not None:
            print(f"  k={k}: best BOTH-ACTIVE dg={best['d_gamma']:+.6e} (gF={best['gamma_F']:.6f}, gX={best['gamma_X']:.6f})", flush=True)
            bothact_best[str(k)] = best
        else:
            print(f"  k={k}: no feasible BOTH-ACTIVE retained hole hit", flush=True)

    print("\n=== 4. Checking C2a all_raise across t_frac = 1e-5, 1e-4, 1e-3, 1e-2 ===")
    t_checks = {}
    for r in d2["c2a_motion_disjunction"]["selected_all_raise"]:
        if r["k"] not in (3, 4, 6, 7) or r["d_tau"] > 0.03:
            continue
        st = ck.float_seller_from_aY(r["a"], r["Y"])
        rows = []
        for tf in (1e-5, 1e-4, 1e-3, 1e-2):
            comps = c2.make_motion_competitors(st, r["j"], t_frac=tf)
            g0 = pl.solve_K_star(st, n_grid=256)["gamma"]
            dgs = {nm: pl.solve_K_star(Xm, n_grid=256)["gamma"] - g0 for nm, (Xm, _) in comps.items()}
            rows.append({"t_frac": tf, "dgs": dgs, "all_pos": all(v > 0 for v in dgs.values())})
        t_checks[f"k{r['k']}_j{r['j']}_dt{r['d_tau']:.4f}"] = rows
        print(f"  k={r['k']} j={r['j']} d_tau={r['d_tau']:+.5f}: " + " | ".join(
            f"tf={rw['t_frac']:.0e}:[{rw['dgs']['M1']:+.1e},{rw['dgs']['M2']:+.1e},{rw['dgs']['M3']:+.1e}]" for rw in rows
        ), flush=True)

    out = {
        "k7_nocoll_512": {"gF": kF7["gamma"], "gLP": lp7["gamma_lp"], "gX": kX7["gamma"], "e10": e10_7},
        "extra_nocoll": extra_nocoll,
        "bothact_best": bothact_best,
        "t_checks": t_checks,
        "elapsed_sec": time.time() - t0,
    }
    (HERE / "c2_extra_results.json").write_text(json.dumps(out, indent=2))
    print(f"\nSaved c2_extra_results.json in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
