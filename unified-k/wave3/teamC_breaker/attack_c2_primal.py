#!/usr/bin/env python3
"""(C2) Attack Team A's primal variational inequalities OFF the staircase.

(C2a) Joint Motion 1-2-3 Disjunction at strict drops B_{j-1} > B_j on non-staircase contact sellers (k=3..8).
(C2b) CONTACT.md §3 finite-k same-budget hole-flattening competitor X on bypassed sellers (k=3..8).

Saves candidate counterexamples to c2_results.json for exact Fraction verification.
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
BREAKER_DIR = HERE.parent.parent / "breaker"
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(BREAKER_DIR))
import canonical_k as ck  # noqa: E402
import primal_lp as pl  # noqa: E402


def load_ref_staircases() -> Dict[int, Dict]:
    w_data = json.loads((BREAKER_DIR / "witnesses_k8_9_10.json").read_text())
    out = {}
    for k in range(3, 9):
        b = w_data["benchmarks_k3_to_k10_float"][str(k)]
        out[k] = {"a": b["a_float"], "s": b["s_float"], "tau": b["tau_float"], "K": b["K_float"]}
    return out


def make_motion_competitors(seller, j: int, t_frac: float = 0.005) -> Optional[Dict[str, Tuple]]:
    """Build Motion 1 (c_{j-1}+t), Motion 2 (c_j-t), Motion 3 ((1-t)F_i for i<j) competitors."""
    k, c, F, f = seller[0], seller[5], seller[6], seller[7]
    assert 2 <= j <= k - 1
    B_prev = (1.0 - c[j - 1]) * F[j - 1]
    B_curr = (1.0 - c[j]) * F[j]
    gap = B_prev - B_curr
    if gap <= 1e-10:
        return None
    t1_max = min(c[j] - c[j - 1], gap / F[j - 1])
    t2_max = min(c[j] - c[j - 1], gap / F[j])
    t3_max = min(0.5, gap / B_prev)
    t1 = t_frac * t1_max
    t2 = t_frac * t2_max
    t3 = t_frac * t3_max
    if min(t1, t2, t3) <= 1e-11:
        return None

    # Motion 1: c_{j-1} -> c_{j-1} + t1
    c1 = list(c)
    c1[j - 1] += t1
    X1 = pl.float_seller_from_cf(c1, list(f))
    # Motion 2: c_j -> c_j - t2
    c2 = list(c)
    c2[j] -= t2
    X2 = pl.float_seller_from_cf(c2, list(f))
    # Motion 3: F_i -> (1-t3) F_i for i < j
    f3 = [f[i] * (1.0 - t3) for i in range(j)] + [f[j] + t3 * F[j - 1]] + [f[i] for i in range(j + 1, k)]
    X3 = pl.float_seller_from_cf(list(c), f3)
    if X1 is None or X2 is None or X3 is None:
        return None
    return {"M1": (X1, t1), "M2": (X2, t2), "M3": (X3, t3)}


def check_drop_motions(seller, j: int, tau_D: float, tag: str, t_frac: float = 0.005, full_lp: bool = True) -> Optional[Dict]:
    """Check Joint Motion 1-2-3 at strict drop j on contact seller."""
    k, c, F, f = seller[0], seller[5], seller[6], seller[7]
    B_prev = (1.0 - c[j - 1]) * F[j - 1]
    B_curr = (1.0 - c[j]) * F[j]
    if B_prev - B_curr <= 1e-9:
        return None
    comps = make_motion_competitors(seller, j, t_frac=t_frac)
    if comps is None:
        return None

    # First fast canonical gamma check
    k0 = pl.solve_K_star(seller, n_grid=160)
    g0 = k0["gamma"]
    lam0 = k0["lam"]
    K0 = k0["K"]
    d_tau = g0 - tau_D

    res_m = {}
    all_raise_gamma = True
    all_lower_gamma = True
    for name, (Xm, tm) in comps.items():
        km = pl.solve_K_star(Xm, n_grid=160)
        gm = km["gamma"]
        dg = gm - g0
        env_m = ck.FloatCanonicalEnv(Xm, K0, n_grid=160)
        S_m = env_m.score()[0]
        res_m[name] = {"t": tm, "gamma": gm, "d_gamma": dg, "S_at_K0": S_m, "NK_top": km["NK_top"]}
        if dg <= 0.0:
            all_raise_gamma = False
        if dg >= 0.0:
            all_lower_gamma = False

    if not (all_raise_gamma or all_lower_gamma or full_lp):
        return {
            "k": k, "j": j, "tag": tag, "gamma": g0, "d_tau": d_tau,
            "drop_gap": B_prev - B_curr, "all_raise": False, "all_lower": False,
            "motions": res_m, "a": list(seller[1]), "Y": list(seller[2]),
            "c": list(c), "f": list(f),
        }

    # Full LP + eq. (10) + hatJ/KP check
    lp = pl.solve_worst_buyer_lp(seller, max_cg_iters=10, n_grid=192)
    g_lp = lp["gamma_lp"]
    lam_lp = 1.0 - g_lp
    K_lp = g_lp / lam_lp
    # Re-evaluate d_gamma against g_lp with finer grid if close!
    all_raise_fine = True
    all_lower_fine = True
    all_eq10_hold = True
    all_eq10_viol = True
    for name, (Xm, tm) in comps.items():
        km = pl.solve_K_star(Xm, n_grid=256)
        gm = km["gamma"]
        dg = gm - g_lp
        e10 = pl.evaluate_eq10(seller, Xm, lp["M1"], lam_lp, n_grid=192, also_decompose=False)
        res_m[name].update({
            "gamma_256": gm,
            "d_gamma_vs_lp": dg,
            "S_at_Klp": e10["S_X_at_K"],
            "P_R0": e10["P_R0"],
            "H2_holds": e10["H2_holds"],
            "rhs10": e10["rhs_direct"],
            "eq10_holds": e10["rhs_direct"] <= 1e-11,
        })
        if dg <= 1e-12:
            all_raise_fine = False
        if dg >= -1e-12:
            all_lower_fine = False
        if e10["rhs_direct"] > 1e-11:
            all_eq10_hold = False
        if e10["rhs_direct"] < -1e-11:
            all_eq10_viol = False

    kp = pl.evaluate_hatJ_and_KP(seller, lp["M1"], lam_lp, j=j, n_grid=192)
    return {
        "k": k, "j": j, "tag": tag, "gamma": g_lp, "gamma_can": g0, "d_tau": g_lp - tau_D,
        "K": K_lp, "ratio_chk": lp["ratio_chk"], "m1_mass_norm": lp["m1_mass_norm"],
        "n_buyers_M1": lp["n_buyers_M1"], "binding": lp["binding"],
        "all_mono": lp["all_mono"],
        "drop_gap": B_prev - B_curr,
        "n_drops": sum(1 for r in range(1, k - 1) if (1 - c[r]) * F[r] - (1 - c[r + 1]) * F[r + 1] > 1e-9),
        "all_raise": all_raise_fine,
        "all_lower": all_lower_fine,
        "all_eq10_hold": all_eq10_hold,
        "all_eq10_viol": all_eq10_viol,
        "motions": res_m,
        "first_order": kp,
        "a": list(seller[1]), "Y": list(seller[2]),
        "c": list(c), "f": list(f),
    }


def run_c2a(refs: Dict[int, Dict], rng: np.random.Generator) -> Dict:
    print("=== (C2a) Attacking Joint Motion 1-2-3 Disjunction on non-staircase contact sellers ===")
    stats: Dict[str, Dict] = {}
    hits_raise_all: List[Dict] = []
    hits_lower_all: List[Dict] = []

    # 1. Explicitly seed from Wave 2's Thm 4(3) counterexamples!
    w2_path = BREAKER_DIR / "wave2_counterexamples.json"
    w2_data = json.loads(w2_path.read_text())
    from fractions import Fraction as Q
    seeded_hits = []
    for key, rec in w2_data.items():
        if "a_str" not in rec or "Y_str" not in rec:
            continue
        a_f = [float(Q(x)) for x in rec["a_str"]]
        Y_f = [float(Q(x)) for x in rec["Y_str"]]
        s_t = ck.float_seller_from_aY(a_f, Y_f)
        if s_t is None or not all(Y_f[i] >= Y_f[i + 1] - 1e-12 for i in range(len(Y_f) - 1)):
            continue
        k = len(a_f) + 1
        for j in range(2, k):
            r = check_drop_motions(s_t, j, refs[k]["tau"], tag=f"w2_{key}", t_frac=0.005, full_lp=True)
            if r is not None:
                seeded_hits.append(r)
                if r["all_raise"]:
                    hits_raise_all.append(r)
                if r["all_lower"]:
                    hits_lower_all.append(r)
                print(
                    f"  [W2] {key} j={j}: gamma={r['gamma']:.6f} (d_tau={r['d_tau']:+.5f}), "
                    f"dg=[{r['motions']['M1']['d_gamma_vs_lp']:+.2e}, {r['motions']['M2']['d_gamma_vs_lp']:+.2e}, {r['motions']['M3']['d_gamma_vs_lp']:+.2e}], "
                    f"all_raise={r['all_raise']}, all_lower={r['all_lower']}, "
                    f"hj1+={r['first_order']['hatJ_prev_plus']:+.4f}, hj2-={r['first_order']['hatJ_curr_minus']:+.4f}, "
                    f"KP-R15r={r['first_order']['KP']-r['first_order']['RHS15_r']:+.4f}",
                    flush=True,
                )

    # 2. Systematic sweep across k = 3..8 (single drop j=2, j=k-1, multi-drop, skewed, near-tied, near-opt & far)
    for k in range(3, 9):
        m = k - 1
        a_D = np.array(refs[k]["a"], dtype=float)
        s_D = refs[k]["s"]
        x_D = 1.0 - s_D
        tau_D = refs[k]["tau"]
        n_tested = 0
        n_raise = 0
        n_lower = 0
        n_raise_near = 0
        n_raise_j2 = 0
        n_raise_j2_near = 0
        best_near_raise = None

        n_samples = {3: 450, 4: 400, 5: 250, 6: 180, 7: 110, 8: 70}[k]
        for idx in range(n_samples):
            mode = idx % 6
            if mode == 0:
                # Near-optimal single drop at j=2
                a = np.clip(a_D * np.exp(rng.normal(0.0, 0.35, m)), 0.002, 0.5)
                s0 = float(np.clip(s_D + rng.normal(0.0, 0.02), 0.02, 0.35))
                drop = float(10.0 ** rng.uniform(-4.0, -1.2))
                Y = [1.0 - s0] + [(1.0 - s0) * (1.0 - drop)] * (m - 1)
                tag = "single_j2_near"
            elif mode == 1:
                # Skewed tiny a_1 + single drop at j=2 (far or near)
                a = np.clip(a_D * np.exp(rng.normal(0.0, 0.3, m)), 0.005, 0.55)
                a[0] = float(10.0 ** rng.uniform(-3.0, -0.8))
                if m >= 2:
                    a[1] = float(rng.uniform(0.15, 0.55))
                s0 = float(rng.uniform(0.04, 0.28))
                drop = float(10.0 ** rng.uniform(-3.5, -0.7))
                Y = [1.0 - s0] + [(1.0 - s0) * (1.0 - drop)] * (m - 1)
                tag = "skew_j2"
            elif mode == 2:
                # Pinched pair (r, r+1) + drop at j=r+1
                a = np.clip(a_D * np.exp(rng.normal(0.0, 0.3, m)), 0.005, 0.5)
                rp = int(rng.integers(0, m - 1))
                a[rp] = float(10.0 ** rng.uniform(-3.5, -1.2))
                a[rp + 1] = float(rng.uniform(0.12, 0.45))
                s0 = float(np.clip(s_D + rng.normal(0.0, 0.04), 0.02, 0.35))
                drop = float(10.0 ** rng.uniform(-3.5, -0.9))
                Y = [1.0 - s0 if ii <= rp else (1.0 - s0) * (1.0 - drop) for ii in range(m)]
                tag = f"pinch_j{rp+2}"
            elif mode == 3:
                # Single drop at j=k-1
                a = np.clip(a_D * np.exp(rng.normal(0.0, 0.45, m)), 0.003, 0.5)
                s0 = float(np.clip(s_D + rng.normal(0.0, 0.05), 0.02, 0.40))
                drop = float(10.0 ** rng.uniform(-4.0, -0.8))
                Y = [1.0 - s0] * (m - 1) + [(1.0 - s0) * (1.0 - drop)]
                tag = "single_top"
            elif mode == 4:
                # Multi-drop random ordered
                a = np.clip(a_D * np.exp(rng.normal(0.0, 0.6, m)), 0.002, 0.6)
                s0 = float(rng.uniform(0.02, 0.35))
                Rs = rng.uniform(0.75, 1.0, m - 1)
                Y = [1.0 - s0]
                for rv in Rs:
                    Y.append(Y[-1] * float(rv))
                tag = "multi_drop"
            else:
                # Far-from-optimal wild contact seller (degenerate near-tied & large drops)
                a = 10.0 ** rng.uniform(-2.5, -0.35, m)
                s0 = float(rng.uniform(0.03, 0.50))
                Rs = np.where(rng.random(m - 1) < 0.4, 1.0, rng.uniform(0.5, 0.999, m - 1))
                Y = [1.0 - s0]
                for rv in Rs:
                    Y.append(Y[-1] * float(rv))
                tag = "wild_contact"

            s_t = ck.float_seller_from_aY(list(a), Y)
            if s_t is None:
                continue
            c = s_t[5]
            F = s_t[6]
            drops = [j for j in range(2, k) if (1 - c[j - 1]) * F[j - 1] - (1 - c[j]) * F[j] > 1e-8]
            if not drops:
                continue
            # Check up to 2 drops (always include j=2 if present)
            check_js = drops if len(drops) <= 2 else [drops[0], drops[-1]]
            for j in check_js:
                n_tested += 1
                r = check_drop_motions(s_t, j, tau_D, tag=tag, t_frac=0.005, full_lp=False)
                if r is None:
                    continue
                if r["all_raise"] or r["all_lower"]:
                    # Re-run with full LP + eq. (10) + hatJ/KP!
                    rf = check_drop_motions(s_t, j, tau_D, tag=tag, t_frac=0.005, full_lp=True)
                    if rf is not None and rf["all_raise"]:
                        n_raise += 1
                        if j == 2:
                            n_raise_j2 += 1
                        if rf["d_tau"] <= 0.01:
                            n_raise_near += 1
                            if j == 2:
                                n_raise_j2_near += 1
                        if best_near_raise is None or rf["d_tau"] < best_near_raise["d_tau"]:
                            best_near_raise = rf
                        hits_raise_all.append(rf)
                    elif rf is not None and rf["all_lower"]:
                        n_lower += 1
                        hits_lower_all.append(rf)

        stats[str(k)] = {
            "n_tested": n_tested,
            "n_raise_all": n_raise,
            "n_raise_near_0p01": n_raise_near,
            "n_raise_j2": n_raise_j2,
            "n_raise_j2_near_0p01": n_raise_j2_near,
            "n_lower_all": n_lower,
            "min_d_tau_raise": best_near_raise["d_tau"] if best_near_raise else None,
        }
        print(
            f"  k={k}: tested={n_tested}, all_raise={n_raise} (near={n_raise_near}, j2={n_raise_j2}, j2_near={n_raise_j2_near}), "
            f"all_lower={n_lower}, min_d_tau_raise={best_near_raise['d_tau'] if best_near_raise else None}",
            flush=True,
        )

    # 3. For k=3, 4, 5: actively minimize d_tau = gamma(F) - tau_D^(k) subject to all 3 motions raising gamma(F)!
    min_dtau_opt = {}
    for k in (3, 4, 5):
        seeds_k = [h for h in hits_raise_all if h["k"] == k and h["j"] == 2]
        if not seeds_k:
            seeds_k = [h for h in hits_raise_all if h["k"] == k]
        if not seeds_k:
            continue
        seeds_k.sort(key=lambda h: h["d_tau"])
        seed = seeds_k[0]
        j_target = seed["j"]
        m = k - 1
        tau_D = refs[k]["tau"]

        def obj_min_dtau(u: np.ndarray) -> float:
            aa = [float(x) for x in u[:m]]
            s0 = float(u[m])
            Rs = [float(x) for x in u[m + 1 :]]
            if any(x <= 1e-4 or x >= 0.9 for x in aa) or not (0.01 < s0 < 0.6):
                return 10.0
            if any(x <= 0.1 or x > 1.0 for x in Rs):
                return 10.0
            YY = [1.0 - s0]
            for rv in Rs:
                YY.append(YY[-1] * rv)
            st = ck.float_seller_from_aY(aa, YY)
            if st is None:
                return 10.0
            comps = make_motion_competitors(st, j_target, t_frac=0.002)
            if comps is None:
                return 10.0
            g0 = pl.solve_K_star(st, n_grid=128)["gamma"]
            pen = 0.0
            for nm, (Xm, _) in comps.items():
                gm = pl.solve_K_star(Xm, n_grid=128)["gamma"]
                dg = gm - g0
                if dg <= 1e-6:
                    pen += 50.0 * (1e-6 - dg) + 0.05
            return (g0 - tau_D) + pen

        a0 = seed["a"]
        Y0 = seed["Y"]
        s0 = 1.0 - Y0[0]
        R0 = [Y0[i + 1] / Y0[i] for i in range(m - 1)]
        u0 = np.array(a0 + [s0] + R0, dtype=float)
        res = minimize(obj_min_dtau, u0, method="Nelder-Mead", options={"maxiter": 400})
        aa_o = [float(x) for x in res.x[:m]]
        s_o = float(res.x[m])
        YY_o = [1.0 - s_o]
        for rv in res.x[m + 1 :]:
            YY_o.append(YY_o[-1] * float(rv))
        st_o = ck.float_seller_from_aY(aa_o, YY_o)
        if st_o is not None:
            rf = check_drop_motions(st_o, j_target, tau_D, tag=f"opt_min_dtau_k{k}", t_frac=0.002, full_lp=True)
            if rf is not None:
                print(
                    f"  [OPT k={k} j={j_target}] d_tau={rf['d_tau']:+.6f}, all_raise={rf['all_raise']}, "
                    f"dg=[{rf['motions']['M1']['d_gamma_vs_lp']:+.2e}, {rf['motions']['M2']['d_gamma_vs_lp']:+.2e}, {rf['motions']['M3']['d_gamma_vs_lp']:+.2e}], "
                    f"eq10_hold={rf['all_eq10_hold']}",
                    flush=True,
                )
                min_dtau_opt[str(k)] = rf
                if rf["all_raise"]:
                    hits_raise_all.append(rf)

    # Keep top representative hits (smallest d_tau overall, smallest d_tau j=2, per k, plus any all_lower)
    hits_raise_all.sort(key=lambda h: h["d_tau"])
    selected_raise = []
    for k in range(3, 9):
        hk = [h for h in hits_raise_all if h["k"] == k]
        if hk:
            selected_raise.append(hk[0])
            hk_j2 = [h for h in hk if h["j"] == 2]
            if hk_j2 and hk_j2[0] is not hk[0]:
                selected_raise.append(hk_j2[0])
            hk_far = [h for h in hk if h["d_tau"] > 0.05]
            if hk_far and hk_far[0] not in selected_raise:
                selected_raise.append(hk_far[0])
    # Also ensure best W2 seeded hit is included
    for h in seeded_hits:
        if h["all_raise"] and h not in selected_raise and len(selected_raise) < 20:
            selected_raise.append(h)

    return {
        "stats_by_k": stats,
        "selected_all_raise": selected_raise,
        "n_total_all_raise": len(hits_raise_all),
        "n_total_all_lower": len(hits_lower_all),
        "sample_all_lower": hits_lower_all[:5],
        "min_dtau_opt": min_dtau_opt,
    }


def check_hole_competitors(seller, tau_D: float, tag: str, full_lp: bool = True) -> List[Dict]:
    """Test CONTACT.md §3 competitors on a bypassed seller."""
    k, c, F, f = seller[0], seller[5], seller[6], seller[7]
    cells = pl.find_holes(seller)
    if not any(cell["has_bypass"] for cell in cells):
        return []
    k0 = pl.solve_K_star(seller, n_grid=192)
    g0 = k0["gamma"]
    K0 = k0["K"]
    lam0 = k0["lam"]
    ell = seller[10] / K0  # d / K
    theta1_1 = ck.float_theta_at(c, F, 1.0)[0][0]
    first_active = theta1_1 > ell + 1e-12

    candidates: List[Tuple[str, object, Optional[float]]] = []
    # 1. flatten_all (no collapse unless l < 0)
    Xa = pl.build_contact_competitor(seller, mode="flatten_all")
    if Xa is not None:
        candidates.append(("flatten_all", Xa, None))
    # 2. single_hole flatten for each bypassed cell with l >= 0
    for ci, cell in enumerate(cells):
        if cell["has_bypass"] and cell["l"] is not None and cell["l"] >= 0.0:
            Xs = pl.build_contact_competitor(seller, mode="single_hole", hole_idx=ci)
            if Xs is not None:
                candidates.append((f"single_hole_{ci}", Xs, cell["l"]))
        if cell["has_bypass"]:
            Xc = pl.build_contact_competitor(seller, mode="collapse_single_hole", hole_idx=ci)
            if Xc is not None:
                candidates.append((f"collapse_hole_{ci}", Xc, cell["l"]))
    # 3. contact_md_sec3 with tau in (ell, c_1)
    if c[1] > ell + 1e-12:
        tau_cut = 0.5 * (ell + c[1])
        Xsec = pl.build_contact_competitor(seller, mode="contact_md_sec3", tau_thresh=tau_cut)
        if Xsec is not None:
            candidates.append(("sec3_tau_in_ell_c1", Xsec, tau_cut))
    # 4. contact_md_sec3 with tau = 0.5*(c_1+c_2) (testing l < c_2 collapse)
    if k >= 3:
        tau_cut2 = 0.5 * (c[1] + c[2])
        Xsec2 = pl.build_contact_competitor(seller, mode="contact_md_sec3", tau_thresh=tau_cut2)
        if Xsec2 is not None:
            candidates.append(("sec3_tau_in_c1_c2", Xsec2, tau_cut2))

    # Fast check which competitors strictly RAISE gamma(X) > gamma(F)
    records = []
    lp_cache = None
    for mode, X, extra_l in candidates:
        kX = pl.solve_K_star(X, n_grid=192)
        gX = kX["gamma"]
        dg = gX - g0
        if not full_lp and dg <= 1e-8:
            continue
        if dg > 1e-8 or full_lp:
            if lp_cache is None:
                lp_cache = pl.solve_worst_buyer_lp(seller, max_cg_iters=10, n_grid=192)
            g_lp = lp_cache["gamma_lp"]
            lam_lp = 1.0 - g_lp
            K_lp = g_lp / lam_lp
            kX_f = pl.solve_K_star(X, n_grid=256)
            dg_f = kX_f["gamma"] - g_lp
            e10 = pl.evaluate_eq10(seller, X, lp_cache["M1"], lam_lp, n_grid=192, also_decompose=False)
            ell_X = X[10] / K_lp
            c1_X_active = X[5][1] > ell_X + 1e-12
            has_collapse = X[0] < k
            records.append({
                "k": k, "tag": tag, "mode": mode, "extra_l": extra_l,
                "gamma_F": g_lp, "gamma_X": kX_f["gamma"], "d_gamma": dg_f,
                "d_tau_F": g_lp - tau_D, "K_F": K_lp,
                "S_X_at_KF": e10["S_X_at_K"], "P_R0": e10["P_R0"],
                "rhs10": e10["rhs_direct"], "H2_holds": e10["H2_holds"],
                "first_active_F": first_active, "c1_X_active": c1_X_active,
                "ell_F": ell, "ell_X": ell_X, "k_X": X[0], "has_collapse": has_collapse,
                "hole_cells": cells,
                "a": list(seller[1]), "Y": list(seller[2]),
                "c_F": list(c), "f_F": list(f),
                "c_X": list(X[5]), "f_X": list(X[7]),
                "a_X": list(X[1]), "Y_X": list(X[2]),
            })
    return records


def run_c2b(refs: Dict[int, Dict], rng: np.random.Generator) -> Dict:
    print("\n=== (C2b) Attacking CONTACT.md §3 hole-flattening competitor X on bypassed sellers ===")
    all_viols: List[Dict] = []
    # Categories of interest
    best_by_cat: Dict[str, Dict] = {}
    counts: Dict[str, Dict] = {}

    def consider(rec: Dict):
        if rec["d_gamma"] <= 1e-9:
            return
        all_viols.append(rec)
        # Categorize
        cats = []
        if not rec["has_collapse"]:
            cats.append("no_collapse_flatten")
            if rec["first_active_F"] and rec["c1_X_active"]:
                cats.append("no_collapse_BOTH_ACTIVE")
            if rec["d_tau_F"] <= 0.01:
                cats.append("no_collapse_NEAR_OPT")
            if rec["first_active_F"] and rec["c1_X_active"] and rec["d_tau_F"] <= 0.01:
                cats.append("no_collapse_BOTH_ACTIVE_NEAR_OPT")
        else:
            if rec["mode"] == "sec3_tau_in_ell_c1":
                cats.append("sec3_ell_c1")
                if rec["d_tau_F"] <= 0.01:
                    cats.append("sec3_ell_c1_NEAR_OPT")
            elif rec["mode"] == "sec3_tau_in_c1_c2":
                cats.append("sec3_c1_c2")
            else:
                cats.append("other_collapse")
        for cat in cats:
            cur = best_by_cat.get(cat)
            if cur is None or rec["d_gamma"] > cur["d_gamma"]:
                best_by_cat[cat] = rec

    # Seed Theorem 1.2 seller!
    s4_t12 = ck.float_seller_from_aY([0.068, 0.331, 0.240], [0.829, 0.968, 0.800])
    for rec in check_hole_competitors(s4_t12, refs[4]["tau"], tag="Thm1_2_k4", full_lp=True):
        consider(rec)
        print(
            f"  [Thm1.2] mode={rec['mode']}: gX={rec['gamma_X']:.6f} vs gF={rec['gamma_F']:.6f} "
            f"(dg={rec['d_gamma']:+.5f}), S_X={rec['S_X_at_KF']:.6f}, rhs10={rec['rhs10']:+.3e}, "
            f"both_act={rec['first_active_F'] and rec['c1_X_active']}, collapse={rec['has_collapse']}",
            flush=True,
        )

    for k in range(3, 9):
        m = k - 1
        a_D = np.array(refs[k]["a"], dtype=float)
        s_D = refs[k]["s"]
        x_D = 1.0 - s_D
        tau_D = refs[k]["tau"]
        n_byp = 0
        n_viol_nocoll = 0
        n_viol_bothact = 0
        n_viol_coll = 0
        n_samples = {3: 300, 4: 550, 5: 400, 6: 250, 7: 150, 8: 90}[k]
        for idx in range(n_samples):
            mode = idx % 5
            if mode == 0:
                # Near-optimal small bypass (pinch Y_r slightly below Y_{r+1})
                a = np.clip(a_D * np.exp(rng.normal(0.0, 0.25, m)), 0.005, 0.45)
                Y = [x_D * float(np.exp(rng.normal(0.0, 0.02)))] * m
                r = int(rng.integers(0, m - 1))
                Y[r] *= float(rng.uniform(0.92, 0.998))
                tag = "near_small_byp"
            elif mode == 1:
                # Retained hole (l >= c_1) with active first cost (k >= 4)
                a = np.clip(a_D * np.exp(rng.normal(0.0, 0.5, m)), 0.005, 0.55)
                Y = [float(rng.uniform(0.75, 0.93))]
                for i in range(1, m):
                    Y.append(Y[-1] * float(rng.uniform(0.85, 0.99)))
                if m >= 3:
                    r = int(rng.integers(1, m - 1))  # skip c_{r+1} (1-based r+1 >= 2 -> l >= c_1!)
                    Y[r] = Y[r + 1] * float(rng.uniform(0.75, 0.995))
                    # Make sure Y[r+1] < Y[r-1] so hole stays above c_{r}!
                    Y[r + 1] = min(Y[r + 1], Y[r - 1] * 0.99)
                tag = "retained_hole_active"
            elif mode == 2:
                # Deep low-cost bypass (Y_1 << Y_2)
                a = np.clip(a_D * np.exp(rng.normal(0.0, 0.6, m)), 0.005, 0.6)
                Y = [x_D * float(rng.uniform(0.5, 0.95))] * m
                Y[0] *= float(rng.uniform(0.4, 0.95))
                if m >= 2:
                    Y[1] = min(0.99, Y[1] * float(rng.uniform(1.0, 1.15)))
                tag = "low_bypass"
            elif mode == 3:
                # Forced l=0 bypass (Y_i > 1)
                a = np.clip(a_D * np.exp(rng.normal(0.0, 0.6, m)), 0.005, 0.6)
                Y = [float(rng.uniform(0.7, 0.98))] * m
                r = int(rng.integers(0, m))
                Y[r] = float(rng.uniform(1.005, 1.12))
                tag = "forced_l0"
            else:
                # Wild arbitrary bypass
                a = 10.0 ** rng.uniform(-2.5, -0.35, m)
                gaps = np.exp(rng.normal(0.0, 1.0, k))
                c_tmp = np.cumsum(gaps[:-1]) / np.sum(gaps)
                P_tmp = np.cumprod(1.0 - a)
                Y = list((1.0 - c_tmp) / P_tmp)
                tag = "wild_bypass"

            s_t = ck.float_seller_from_aY(list(a), Y)
            if s_t is None:
                continue
            cells = pl.find_holes(s_t)
            if not any(cell["has_bypass"] for cell in cells):
                continue
            n_byp += 1
            recs = check_hole_competitors(s_t, tau_D, tag=tag, full_lp=False)
            for rec in recs:
                if rec["d_gamma"] > 1e-9:
                    consider(rec)
                    if not rec["has_collapse"]:
                        n_viol_nocoll += 1
                        if rec["first_active_F"] and rec["c1_X_active"]:
                            n_viol_bothact += 1
                    else:
                        n_viol_coll += 1

        counts[str(k)] = {
            "n_bypassed_tested": n_byp,
            "n_viol_no_collapse": n_viol_nocoll,
            "n_viol_no_collapse_BOTH_ACTIVE": n_viol_bothact,
            "n_viol_collapse": n_viol_coll,
        }
        print(
            f"  k={k}: bypassed={n_byp}, viol_no_collapse={n_viol_nocoll} (both_active={n_viol_bothact}), viol_collapse={n_viol_coll}",
            flush=True,
        )

    # 3. Targeted optimization hunting for no_collapse_BOTH_ACTIVE violation at k=4, 5!
    print("  Targeted search for no-collapse BOTH-ACTIVE hole-flattening failure (k=4, 5)...", flush=True)
    for k in (4, 5):
        m = k - 1
        tau_D = refs[k]["tau"]
        a_D = refs[k]["a"]
        s_D = refs[k]["s"]
        x_D = 1.0 - s_D
        # Start from retained hole skipping c_2 (so Y_1 > Y_3 > Y_2)
        best_opt_rec = None
        for trial in range(12):
            a0 = np.clip(np.array(a_D) * np.exp(rng.normal(0.0, 0.7, m)), 0.01, 0.5)
            # Parameterize: a, Y_1, r3 = Y_3/Y_1 in (0.5, 0.999), r2 = Y_2/Y_3 in (0.5, 0.999), rest
            y1_0 = float(rng.uniform(0.75, 0.95))
            r3_0 = float(rng.uniform(0.80, 0.995))
            r2_0 = float(rng.uniform(0.70, 0.98))
            extra_r = [float(rng.uniform(0.85, 0.99)) for _ in range(m - 3)]
            u0 = np.array(list(a0) + [y1_0, r3_0, r2_0] + extra_r, dtype=float)

            def unpack(u):
                aa = [float(x) for x in u[:m]]
                y1 = float(u[m])
                r3 = float(u[m + 1])
                r2 = float(u[m + 2])
                y3 = y1 * r3
                y2 = y3 * r2
                YY = [y1, y2, y3]
                cur = y3
                for rv in u[m + 3 :]:
                    cur *= float(rv)
                    YY.append(cur)
                return aa, YY

            def obj(u):
                aa, YY = unpack(u)
                if any(x <= 0.002 or x >= 0.8 for x in aa) or any(y <= 0.05 or y >= 0.999 for y in YY):
                    return 10.0
                if not (YY[0] > YY[2] > YY[1]):
                    return 10.0
                st = ck.float_seller_from_aY(aa, YY)
                if st is None:
                    return 10.0
                Xf = pl.build_contact_competitor(st, mode="flatten_all")
                if Xf is None or Xf[0] < k:
                    return 10.0
                kF = pl.solve_K_star(st, n_grid=128)
                K_F = kF["K"]
                gF = kF["gamma"]
                ell_F = st[10] / K_F
                ell_X = Xf[10] / K_F
                pen = 0.0
                th1 = ck.float_theta_at(st[5], st[6], 1.0)[0][0]
                if th1 <= ell_F + 1e-4:
                    pen += 5.0 * (ell_F + 1e-4 - th1) + 0.01
                if Xf[5][1] <= ell_X + 1e-4:
                    pen += 5.0 * (ell_X + 1e-4 - Xf[5][1]) + 0.01
                kX = pl.solve_K_star(Xf, n_grid=128)
                return -(kX["gamma"] - gF) + pen

            res = minimize(obj, u0, method="Nelder-Mead", options={"maxiter": 400})
            aa_o, YY_o = unpack(res.x)
            st_o = ck.float_seller_from_aY(aa_o, YY_o)
            if st_o is not None:
                recs = check_hole_competitors(st_o, tau_D, tag=f"opt_bothact_k{k}_t{trial}", full_lp=False)
                for rec in recs:
                    consider(rec)
                    if not rec["has_collapse"] and rec["first_active_F"] and rec["c1_X_active"]:
                        if best_opt_rec is None or rec["d_gamma"] > best_opt_rec["d_gamma"]:
                            best_opt_rec = rec
        if best_opt_rec is not None:
            print(
                f"    k={k} FOUND BOTH-ACTIVE no-collapse failure! dg={best_opt_rec['d_gamma']:+.6f}, "
                f"gF={best_opt_rec['gamma_F']:.6f}, gX={best_opt_rec['gamma_X']:.6f}, rhs10={best_opt_rec['rhs10']:+.3e}",
                flush=True,
            )
        else:
            print(f"    k={k}: no BOTH-ACTIVE no-collapse failure found in targeted opt.", flush=True)

    return {
        "counts_by_k": counts,
        "best_by_category": best_by_cat,
        "n_total_viols": len(all_viols),
    }


def main() -> None:
    t0 = time.time()
    rng = np.random.default_rng(20261221)
    refs = load_ref_staircases()
    c2a = run_c2a(refs, rng)
    c2b = run_c2b(refs, rng)
    out = {
        "c2a_motion_disjunction": c2a,
        "c2b_hole_flattening": c2b,
        "elapsed_sec": time.time() - t0,
    }
    out_path = HERE / "c2_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} in {time.time() - t0:.1f}s")
    print("C2b best categories:", list(c2b["best_by_category"].keys()))
    for cat, rec in c2b["best_by_category"].items():
        print(
            f"  [{cat}] k={rec['k']} mode={rec['mode']}: gF={rec['gamma_F']:.6f} (d_tau={rec['d_tau_F']:+.5f}), "
            f"gX={rec['gamma_X']:.6f}, dg={rec['d_gamma']:+.6f}, rhs10={rec['rhs10']:+.3e}, "
            f"both_act={rec['first_active_F'] and rec['c1_X_active']}, collapse={rec['has_collapse']}"
        )


if __name__ == "__main__":
    main()
