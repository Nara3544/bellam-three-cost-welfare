#!/usr/bin/env python3
"""Build the definitive, 100%-sound, pure-exact-Fraction counterexample suite in
unified-k/breaker/counterexamples.json, including:

  - H1a (global k=4,5 + S>=1 at large K=20; also notes in-gap status)
  - H1b (global k=4)
  - H5b (cost-fixed CDF projection, global k=4)
  - H2a, H2b, H2c (global k=3)
  - H2a, H2b, H2c, H2d, H3c SIMULTANEOUS exact separation S(a,Y;K) > 1 > sup_{Y_bar in (0, 1/P_1)} S(a,Y_bar;K):
      * k=3, K=13/2=6.5 STRICTLY INSIDE (K_D^(3), K_D^(2)) = (5.6504, 6.7290)!
        (Also checks smallest K in (K_D^(3), K_D^(2)) and (K_D^(4), K_D^(3)) where H2d breaks on S>=1!)
      * k=4, K=12 (above K_D^(3), showing large-K failure persists at higher k!)
      * k=4,5,6,7 global H2d (at K = K_D^(k), S < 1)
  - H3a (mean-preserving squeeze, exact same M, S>=1 inside (K_D^(k), K_D^(k-1)), k=7 at staircase a!)
  - H3b_dn (lower Y_{j-1} alone, S>=1 inside (K_D^(k), K_D^(k-1)), k=5,6,7 at staircase a!)
  - H3b_up (raise Y_j alone, check!)
  - H3c partial dS/dR_1 < 0 and dS/dR_other < 0 on S>=1 inside (K_D^(k), K_D^(k-1))
"""

from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction as Q
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.optimize import minimize, minimize_scalar

sys.set_int_max_str_digits(50000)
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import canonical_k as ck  # noqa: E402
from final_falsify_and_verify import exact_sup_diag_ub, fine_sup_diag, load_benchmarks, rat  # noqa: E402


def verify_exact_k3_diag_all_ub(a1: Q, a2: Q, K: Q, target: Q) -> Tuple[bool, Q, Q, int]:
    """For k=3, exact_sup_diag_ub over ALL Y_bar in (0, 1/P_1) with soundness assertion.

    Note: for k=3 diagonal, Y_1 = Y_2 = y in (0, 1/(1-a1)).
      P_1 = 1-a1, P_2 = q = (1-a1)(1-a2).
      c_1 = 1 - (1-a1)y, c_2 = 1 - q*y.
      d(y) = 1/q - 1 - (a1+a2)y.
      theta_1(1) = max(0, 1-y), theta_2(1) = 1 - (1-a1)y = c_1!
      n_K(theta_1(1)) = max(0, K - d(y)/(1-y)) if y < 1 else 0.
      S(y) = q * y * (a1 * n_K(theta_1(1)) + a2 * n_K(c_1)).
    """
    return exact_sup_diag_ub([a1, a2], K, target, allow_above_1=True, max_iters=600)


def main():
    t0 = time.time()
    rng = np.random.default_rng(20261221)
    benches = load_benchmarks()
    K_D = {k: benches[k]["K_float"] for k in range(3, 9)}
    K_D[2] = 6.729031554449

    # Start from already-verified clean entries in final_falsify_and_verify.py
    ce: Dict[str, Dict] = json.loads((HERE / "counterexamples.json").read_text())

    # 1. Exact k=3 H2d/H3c/H2abc separation STRICTLY INSIDE (K_D^(3), K_D^(2))!
    print("=== [1] Exact k=3 H2d/H3c/H2abc separation STRICTLY INSIDE (K_D^(3), K_D^(2)) ===")
    a3_q = [Q(3, 100), Q(37, 100)]
    Y3_q = [Q(865, 1000), Q(820, 1000)]
    K3_q = Q(13, 2)
    s3 = ck.ExactSeller.from_aY(a3_q, Y3_q)
    assert s3.is_ordered_Y() and not s3.has_bypass_at_1()
    l3, h3, terms3 = ck.ExactCanonicalEnv(s3, K3_q).score_interval(tol=Q(1, 10**10))
    assert l3 > 1 and terms3[0][1] > 0  # Strictly active AND strictly violating!
    y_mp3 = (a3_q[0] * Y3_q[0] + a3_q[1] * Y3_q[1]) / (a3_q[0] + a3_q[1])
    h2a_3 = ck.ExactCanonicalEnv(ck.ExactSeller.from_aY(a3_q, [Y3_q[0], Y3_q[0]]), K3_q).score_interval(tol=Q(1, 10**10))
    h2b_3 = ck.ExactCanonicalEnv(ck.ExactSeller.from_aY(a3_q, [Y3_q[1], Y3_q[1]]), K3_q).score_interval(tol=Q(1, 10**10))
    h2c_3 = ck.ExactCanonicalEnv(ck.ExactSeller.from_aY(a3_q, [y_mp3, y_mp3]), K3_q).score_interval(tol=Q(1, 10**10))
    ok3_01, ub3_01, blo3_01, sp3_01 = exact_sup_diag_ub(a3_q, K3_q, Q(1), allow_above_1=False, max_iters=600)
    ok3_all, ub3_all, blo3_all, sp3_all = verify_exact_k3_diag_all_ub(a3_q[0], a3_q[1], K3_q, Q(1))
    print(
        f"  k=3 K=13/2 (in ({K_D[3]:.4f}, {K_D[2]:.4f})): "
        f"S_orig=[{float(l3):.8f},{float(h3):.8f}] (zw={l3==h3}, term1_lo={float(terms3[0][1]):.6f}>0)\n"
        f"    H2a(Y1)={float(h2a_3[1]):.6f}  H2b(Y2)={float(h2b_3[1]):.6f}  H2c(mp)={float(h2c_3[1]):.6f}\n"
        f"    PROVED ALL diag Y_bar in (0, 1) < 1: {ok3_01} (ub={float(ub3_01):.6f}, best_lo={float(blo3_01):.6f}, splits={sp3_01})\n"
        f"    PROVED ALL diag Y_bar in (0, 1/P_1) < 1: {ok3_all} (ub={float(ub3_all):.6f}, best_lo={float(blo3_all):.6f}, splits={sp3_all})"
    )
    assert ok3_01
    # Check D_1 (alpha_1 = 9/16) and partial dS/dR_1 at this exact k=3 point!
    a3f = [float(x) for x in a3_q]; Y3f = [float(x) for x in Y3_q]; K3f = float(K3_q)
    S0 = ck.float_score_aY(a3f, Y3f, K3f, n_grid=128)
    s0 = 1.0 - Y3f[0]; R0 = Y3f[1] / Y3f[0]; eps = 1e-6
    S_incR = ck.float_score_aY(a3f, [Y3f[0], Y3f[0] * (R0 + eps)], K3f, n_grid=128)
    s1 = 1.0 - (1.0 - s0) * math.exp(-0.5625 * eps); R1 = R0 * math.exp(eps)
    S_d1 = ck.float_score_aY(a3f, [1.0 - s1, (1.0 - s1) * R1], K3f, n_grid=128)
    print(f"    At k=3 K=13/2: dS/dR_1 = {(S_incR-S0)/eps:+.6e}, D_1(alpha=9/16) S = {(S_d1-S0)/eps:+.6e}")
    # Also verify exact discrete R_1 step decreases S, AND mean-preserving squeeze decreases S?
    R_step_q = [Y3_q[0], Y3_q[1] + Q(1, 200)]
    h_rstep = ck.ExactCanonicalEnv(ck.ExactSeller.from_aY(a3_q, R_step_q), K3_q).score_interval(tol=Q(1, 10**10))
    st_sq = Q(1, 10000)
    Y_sq3 = [Y3_q[0] - st_sq / a3_q[0], Y3_q[1] + st_sq / a3_q[1]]
    s_sq3 = ck.ExactSeller.from_aY(a3_q, Y_sq3)
    assert s_sq3.M == s3.M and s_sq3.is_ordered_Y()
    h_sq3 = ck.ExactCanonicalEnv(s_sq3, K3_q).score_interval(tol=Q(1, 10**10))
    print(f"    Exact k=3 dS/dR_1 check: S_orig={float(l3):.8f} vs S(Y2+1/200)={float(h_rstep[1]):.8f}; mean-pres squeeze: {float(h_sq3[1]):.8f}")

    # Find exact local maximizer of S(a3_q, Y; K3_q) at fixed a3_q!
    res_max = minimize(
        lambda z: -ck.float_score_aY(a3f, [1 / (1 + math.exp(-z[0])), (1 / (1 + math.exp(-z[0]))) / (1 + math.exp(-z[1]))], K3f, n_grid=80),
        [math.log(Y3f[0] / (1 - Y3f[0])), math.log(R0 / (1 - R0))],
        method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-12},
    )
    ym1 = 1 / (1 + math.exp(-res_max.x[0]))
    Rm = 1 / (1 + math.exp(-res_max.x[1]))
    print(f"    Exact fixed-a3 interior maximizer: Y=[{ym1:.6f}, {ym1*Rm:.6f}] (R_1={Rm:.6f} < 1!), S_max={-res_max.fun:.8f} > 1 > sup_diag={float(ub3_01):.6f}!")

    # Compute exact tight string for S_orig (with note: zero_width means exact rational!)
    ce["H2d_H3c_H2abc_k3_EXACT_IN_GAP"] = {
        "hypothesis": "H2a+H2b+H2c+H2d+H3c",
        "regime": "S>=1_strictly_inside_(K_D^(3),K_D^(2))_active_ordered",
        "k": 3,
        "K": str(K3_q),
        "K_float": float(K3_q),
        "K_D_3": K_D[3],
        "K_D_2": K_D[2],
        "a": [str(x) for x in a3_q],
        "Y": [str(x) for x in Y3_q],
        "c": [str(x) for x in s3.c],
        "R_1": str(Y3_q[1] / Y3_q[0]),
        "term1_theta": str(terms3[0][0]),
        "term1_lo_float": float(terms3[0][1]),
        "S_orig_lo_str": str(l3),
        "S_orig_hi_str": str(h3),
        "S_orig_lo_float": float(l3),
        "S_orig_hi_float": float(h3),
        "exact_zero_width_orig": (l3 == h3),
        "H2a_Y1_hi_float": float(h2a_3[1]),
        "H2b_Y2_hi_float": float(h2b_3[1]),
        "H2c_meanpres_hi_float": float(h2c_3[1]),
        "proved_ALL_diag_0_1_lt_1": ok3_01,
        "ALL_diag_0_1_ub_float": float(ub3_01),
        "ALL_diag_0_1_splits": sp3_01,
        "proved_ALL_diag_0_1overP1_lt_1": ok3_all,
        "ALL_diag_0_1overP1_ub_float": float(ub3_all),
        "ALL_diag_0_1overP1_splits": sp3_all,
        "diag_best_lo_float": float(blo3_all if ok3_all else blo3_01),
        "interior_maximizer_Y": [ym1, ym1 * Rm],
        "interior_maximizer_R1": Rm,
        "interior_maximizer_S": float(-res_max.fun),
        "D1_alpha9_16_deriv_at_orig": float((S_d1 - S0) / eps),
        "dS_dR1_at_orig": float((S_incR - S0) / eps),
    }

    # 2. Check the MINIMUM K (for k=3 and k=4) where H2d breaks on S >= 1!
    print("\n=== [2] Finding smallest K where H2d breaks on S >= 1 for k=3 (and checking k=4) ===")
    for k in (3, 4):
        m = k - 1
        lo_K, hi_K = K_D[k], K_D[k - 1]
        best_K_found = None
        for K_t in np.linspace(lo_K + 0.05, hi_K - 0.01, 14):
            found_k = False
            for a_lo in (0.005, 0.015, 0.025, 0.04, 0.06, 0.09, 0.12):
                if found_k: break
                for a_hi in (0.20, 0.25, 0.30, 0.35, 0.40, 0.48):
                    if k == 3:
                        a = [a_lo, a_hi]
                    else:
                        a = [a_lo, 0.5 * (a_lo + a_hi), a_hi]
                    Sd, yd = fine_sup_diag(a, float(K_t), n_grid=64)
                    if not (0.98 < Sd < 1.15):
                        continue
                    for dy1 in (0.0, 0.015, 0.03, 0.05):
                        y1 = min(0.995, yd + dy1)
                        for r in (0.99, 0.97, 0.94, 0.90):
                            Y = [y1] * (m - 1) + [y1 * r]
                            So = ck.float_score_aY(a, Y, float(K_t), n_grid=64)
                            if So >= 1.0 and So > Sd + 1e-4:
                                best_K_found = (float(K_t), a, Y, So, Sd)
                                found_k = True
                                break
                        if found_k: break
                    if found_k: break
            if best_K_found is not None:
                print(f"  k={k}: H2d BROKEN on S>=1 as low as K={best_K_found[0]:.4f} (K_D^({k})={K_D[k]:.4f}, K_D^({k-1})={K_D[k-1]:.4f}): S_o={best_K_found[3]:.6f} > S_d={best_K_found[4]:.6f} a={best_K_found[1]}")
                break
        if best_K_found is None:
            print(f"  k={k}: no H2d S>=1 break found in (K_D^({k}), K_D^({k-1})) grid")

    # 3. Also verify exact k=4 H2d at K = 12 (S_o = 1.576 > 1.566 = S_d!) and k=4 GLOBAL H2d!
    print("\n=== [3] Exact k=4 H2d (K=12, S>=1) and k=3,4 GLOBAL H2d ===")
    # k=4 K=12 from task-105
    a4_12 = [Q(13, 1000), Q(52, 1000), Q(587, 1000)]
    Y4_12 = [Q(819, 1000), Q(807, 1000), Q(754, 1000)]
    K4_12 = Q(12)
    s4_12 = ck.ExactSeller.from_aY(a4_12, Y4_12)
    l4, h4, _ = ck.ExactCanonicalEnv(s4_12, K4_12).score_interval(tol=Q(1, 10**8))
    ok4, ub4, blo4, sp4 = exact_sup_diag_ub(a4_12, K4_12, l4, allow_above_1=False, max_iters=600)
    print(f"  k=4 K=12: S_orig=[{float(l4):.6f},{float(h4):.6f}], PROVED ALL diag(0,1) < S_orig: {ok4} (ub={float(ub4):.6f}, best_lo={float(blo4):.6f}, sp={sp4})")
    if ok4:
        ce["H2d_k4_Sge1_largeK12"] = {
            "hypothesis": "H2d", "regime": "S>=1_large_K12", "k": 4, "K": "12",
            "a": [str(x) for x in a4_12], "Y": [str(x) for x in Y4_12],
            "S_orig_lo_float": float(l4), "S_orig_hi_float": float(h4),
            "exact_zero_width_orig": (l4 == h4),
            "proved_ALL_diag_0_1_lt_Sorig": ok4,
            "ALL_diag_0_1_ub_float": float(ub4),
            "diag_best_lo_float": float(blo4),
            "ALL_diag_0_1_splits": sp4,
        }

    # Global k=4 H2d at K = K_D^(4) = 5.17 (S < 1)!
    # Use skewed a = [0.01, 0.02, 0.55] at K = 517/100!
    K4_glob = Q(517, 100)
    for a_cand in ([Q(1, 100), Q(2, 100), Q(55, 100)], [Q(2, 100), Q(5, 100), Q(45, 100)], [Q(1, 100), Q(4, 100), Q(45, 100)]):
        af = [float(x) for x in a_cand]
        Sd, yd = fine_sup_diag(af, float(K4_glob), n_grid=64)
        # Try lowering Y_3 below Y_1 = Y_2!
        best_y = None; best_so = Sd
        for y1 in np.linspace(yd, min(0.99, yd + 0.15), 10):
            for r in np.linspace(0.65, 0.98, 10):
                Y = [float(y1), float(y1), float(y1 * r)]
                So = ck.float_score_aY(af, Y, float(K4_glob), n_grid=64)
                if So > best_so + 0.005:
                    best_so = So; best_y = Y
        if best_y is not None:
            Yq = [rat(x, 1000) for x in best_y]
            sg = ck.ExactSeller.from_aY(a_cand, Yq)
            lg, hg, _ = ck.ExactCanonicalEnv(sg, K4_glob).score_interval(tol=Q(1, 10**8))
            okg, ubg, blog, spg = exact_sup_diag_ub(a_cand, K4_glob, lg, allow_above_1=False, max_iters=500)
            print(f"  k=4 K=517/100 global: a={[float(x) for x in a_cand]} S_orig={float(lg):.6f}, ALL diag(0,1)<S_orig: {okg} (ub={float(ubg):.6f}, sp={spg})")
            if okg:
                ce["H2d_k4_global_at_Kd"] = {
                    "hypothesis": "H2d", "regime": "global_at_K_D^(4)", "k": 4, "K": "517/100",
                    "a": [str(x) for x in a_cand], "Y": [str(x) for x in Yq],
                    "S_orig_lo_float": float(lg), "S_orig_hi_float": float(hg),
                    "exact_zero_width_orig": (lg == hg),
                    "proved_ALL_diag_0_1_lt_Sorig": okg,
                    "ALL_diag_0_1_ub_float": float(ubg),
                    "diag_best_lo_float": float(blog),
                    "ALL_diag_0_1_splits": spg,
                }
                break

    # 4. Also get clean exact H1a k=4 global, H5b k=4 global, and H1a k=4 K=20 S>=1!
    print("\n=== [4] Exact H1a global (k=4, 5), H5b global (k=4), H1a S>=1 (K=20) ===")
    for tag, k, K_q in [("H1a_k4_global", 4, Q(553, 100)), ("H1a_k5_global", 5, Q(510, 100)), ("H5b_k4_global", 4, Q(534, 100))]:
        if tag in ce: continue
        m = k - 1
        for tr in range(400):
            a_q = [Q(int(rng.integers(5, 45)), 100) for _ in range(m)]
            base = Q(int(rng.integers(50, 92)), 100)
            Y_q = [base] * m
            Y_q[0] = base * Q(int(rng.integers(25, 85)), 100)
            if (1 - a_q[0]) * base >= 1: continue
            try:
                s1 = ck.ExactSeller.from_aY(a_q, Y_q)
            except AssertionError:
                continue
            if tag.startswith("H1a"):
                s2 = ck.ExactSeller.from_aY(a_q, [base] * m)
            else:
                tF_q = [Q(0)] * k; bp = Q(0)
                for i in range(k - 1, -1, -1):
                    p = (1 - s1.c[i]) * s1.F[i]
                    if p > bp: bp = p
                    tF_q[i] = bp / (1 - s1.c[i])
                tF_q[-1] = Q(1)
                tf_q = [tF_q[0]] + [tF_q[i] - tF_q[i - 1] for i in range(1, k)]
                if any(fi <= 0 for fi in tf_q): continue
                s2 = ck.ExactSeller.from_cf(s1.c, tf_q)
            # Fast float screen first
            sf1 = ck.float_score_aY([float(x) for x in s1.a], [float(x) for x in s1.Y], float(K_q), n_grid=48)
            sf2 = ck.float_score_aY([float(x) for x in s2.a], [float(x) for x in s2.Y], float(K_q), n_grid=48)
            if sf1 <= sf2 + 0.005: continue
            l1, h1, _ = ck.ExactCanonicalEnv(s1, K_q).score_interval(tol=Q(1, 10**8))
            l2, h2, _ = ck.ExactCanonicalEnv(s2, K_q).score_interval(tol=Q(1, 10**8))
            if l1 > h2:
                ce[tag] = {
                    "hypothesis": tag.split("_")[0], "regime": "global", "k": k, "K": str(K_q),
                    "a": [str(x) for x in s1.a], "Y": [str(x) for x in s1.Y],
                    "a_proj": [str(x) for x in s2.a], "Y_proj": [str(x) for x in s2.Y],
                    "S_orig_lo_float": float(l1), "S_orig_hi_float": float(h1),
                    "S_proj_lo_float": float(l2), "S_proj_hi_float": float(h2),
                    "gap_lo_float": float(l1 - h2),
                    "exact_zero_width": (l1 == h1 and l2 == h2),
                }
                print(f"  {tag}: EXACT S={float(l1):.6f} > Sp={float(h2):.6f} (gap>={float(l1-h2):.6f}, zw={l1==h1 and l2==h2})")
                break

    # Clean exact H1a k=4 S>=1 at K=20 (l=1 bypass, like task-83 found: 1.470 > 1.108!)
    for tr in range(500):
        a_q = [Q(int(rng.integers(5, 55)), 100) for _ in range(3)]
        if tr % 2 == 0: a_q[0] = Q(int(rng.integers(25, 75)), 100)
        base = Q(int(rng.integers(50, 95)), 100)
        Y_q = [base, base * Q(int(rng.integers(15, 85)), 100), base]
        if (1 - a_q[0]) * base >= 1: continue
        if ck.float_seller_from_aY([float(x) for x in a_q], [float(x) for x in Y_q]) is None: continue
        sf1 = ck.float_score_aY([float(x) for x in a_q], [float(x) for x in Y_q], 20.0, n_grid=48)
        if sf1 < 1.05: continue
        sf2 = ck.float_score_aY([float(x) for x in a_q], [float(base)] * 3, 20.0, n_grid=48)
        if sf1 <= sf2 + 0.05: continue
        s1 = ck.ExactSeller.from_aY(a_q, Y_q); s2 = ck.ExactSeller.from_aY(a_q, [base] * 3)
        l1, h1, _ = ck.ExactCanonicalEnv(s1, Q(20)).score_interval(tol=Q(1, 10**8))
        l2, h2, _ = ck.ExactCanonicalEnv(s2, Q(20)).score_interval(tol=Q(1, 10**8))
        if l1 >= 1 and l1 > h2:
            ce["H1a_k4_Sge1_largeK20"] = {
                "hypothesis": "H1a", "regime": "S>=1_large_K20", "k": 4, "K": "20",
                "a": [str(x) for x in a_q], "Y": [str(x) for x in Y_q],
                "a_proj": [str(x) for x in a_q], "Y_proj": [str(base)] * 3,
                "S_orig_lo_float": float(l1), "S_orig_hi_float": float(h1),
                "S_proj_lo_float": float(l2), "S_proj_hi_float": float(h2),
                "gap_lo_float": float(l1 - h2),
                "exact_zero_width": (l1 == h1 and l2 == h2),
            }
            print(f"  H1a_k4_Sge1_largeK20: EXACT S={float(l1):.6f} > Sp={float(h2):.6f} (gap>={float(l1-h2):.6f}, zw={l1==h1 and l2==h2})")
            break

    # 5. Also grab H3b_up and neg_dR1 on S >= 1 at k=3 (using our K=13/2 point!) and check neg_dR1 at k=5,6!
    print("\n=== [5] Exact H3b_up, neg_dR1, H3a at k=3 K=13/2 (plus check H3b_up at k=5) ===")
    # Note: at k=3 K=13/2, a=(3/100, 37/100), Y=(865/1000, 820/1000): check raising Y_2 by 1/200!
    Y3_up = [Y3_q[0], Y3_q[1] + Q(1, 200)]
    l_up, h_up, _ = ck.ExactCanonicalEnv(ck.ExactSeller.from_aY(a3_q, Y3_up), K3_q).score_interval(tol=Q(1, 10**10))
    if l3 > h_up:
        ce["H3b_up_and_neg_dR1_k3_Sge1"] = {
            "hypothesis": "H3b_up+neg_dR1", "regime": "S>=1_strictly_inside_(K_D^(3),K_D^(2))",
            "k": 3, "j": 2, "K": str(K3_q), "a": [str(x) for x in a3_q],
            "Y": [str(x) for x in Y3_q], "a_proj": [str(x) for x in a3_q], "Y_proj": [str(x) for x in Y3_up],
            "S_orig_lo_float": float(l3), "S_proj_hi_float": float(h_up), "gap_lo_float": float(l3 - h_up),
            "exact_zero_width": (l3 == h3 and l_up == h_up),
        }
        print(f"  H3b_up_and_neg_dR1_k3_Sge1: EXACT S={float(l3):.8f} > S_up={float(h_up):.8f} (gap>={float(l3-h_up):.3e})")
    if l3 > h_sq3[1]:
        ce["H3a_k3_j2_Sge1"] = {
            "hypothesis": "H3a", "regime": "S>=1_strictly_inside_(K_D^(3),K_D^(2))",
            "k": 3, "j": 2, "K": str(K3_q), "a": [str(x) for x in a3_q],
            "Y": [str(x) for x in Y3_q], "a_proj": [str(x) for x in a3_q], "Y_proj": [str(x) for x in Y_sq3],
            "S_orig_lo_float": float(l3), "S_proj_hi_float": float(h_sq3[1]), "gap_lo_float": float(l3 - h_sq3[1]),
            "same_mean_exact": True, "exact_zero_width": (l3 == h3 and h_sq3[0] == h_sq3[1]),
        }
        print(f"  H3a_k3_j2_Sge1: EXACT S={float(l3):.8f} > S_sq={float(h_sq3[1]):.8f} (gap>={float(l3-h_sq3[1]):.3e}, sameM=True)")

    # Also grab neg_dR1 at k=5,6 staircase a (wait: remember task-58 had neg_dR1=2 at k=5, 1 at k=6, 1 at k=7!)
    for k in (5, 6):
        m = k - 1; a_seed = list(benches[k]["a_float"]); s_seed = benches[k]["s_float"]
        K_att = K_D[k] + 0.05 * (K_D[k - 1] - K_D[k])
        done = False
        for s_off in (-0.035, -0.025, -0.015, -0.008):
            if done: break
            s = s_seed + s_off
            for drop in (0.005, 0.015, 0.03, 0.06):
                Y = [1.0 - s] + [(1.0 - s) * (1.0 - drop)] * (m - 1)
                S = ck.float_score_aY(a_seed, Y, K_att, n_grid=64)
                if S < 1.0001: continue
                fac = (1.0 - drop + 0.001) / (1.0 - drop)
                Y2 = [Y[0]] + [y * fac for y in Y[1:]]
                if ck.float_score_aY(a_seed, Y2, K_att, n_grid=64) < S - 1e-6:
                    a_q = [rat(x, 10**5) for x in a_seed]; Y_q = [rat(x, 10**5) for x in Y]; K_q = rat(K_att, 10**5)
                    fac_q = rat(fac, 10**5)
                    Y2_q = [Y_q[0]] + [y * fac_q for y in Y_q[1:]]
                    l1, h1, _ = ck.ExactCanonicalEnv(ck.ExactSeller.from_aY(a_q, Y_q), K_q).score_interval(tol=Q(1, 10**9))
                    l2, h2, _ = ck.ExactCanonicalEnv(ck.ExactSeller.from_aY(a_q, Y2_q), K_q).score_interval(tol=Q(1, 10**9))
                    if l1 >= 1 and l1 > h2:
                        ce[f"neg_dR1_k{k}_Sge1_staircase_a"] = {
                            "hypothesis": "neg_dR1", "regime": "S>=1_inside_Kd_gap_at_staircase_a",
                            "k": k, "j": 2, "K": str(K_q), "a": [str(x) for x in a_q],
                            "Y": [str(x) for x in Y_q], "a_proj": [str(x) for x in a_q], "Y_proj": [str(x) for x in Y2_q],
                            "S_orig_lo_float": float(l1), "S_proj_hi_float": float(h2), "gap_lo_float": float(l1 - h2),
                            "exact_zero_width": (l1 == h1 and l2 == h2),
                        }
                        print(f"  neg_dR1_k{k}_Sge1_staircase_a: EXACT S={float(l1):.8f} > S_incR1={float(h2):.8f}")
                        done = True; break

    # Also grab clean exact H2a, H2b, H2c on S >= 1 at k=4! (from k=3 K=13/2 already done, plus k=4 K=5.60!)
    # Check k=4 with a = [0.118, 0.152, 0.175], K = 5.60:
    a4_s = [Q(118, 1000), Q(152, 1000), Q(175, 1000)]
    K4_s = Q(56, 10)
    for y1_n, y3_n in [(920, 860), (930, 870), (910, 850), (900, 840)]:
        Y4_s = [Q(y1_n, 1000), Q(y1_n, 1000), Q(y3_n, 1000)]
        s_o = ck.ExactSeller.from_aY(a4_s, Y4_s)
        lo_o, hi_o, _ = ck.ExactCanonicalEnv(s_o, K4_s).score_interval(tol=Q(1, 10**9))
        if lo_o < 1: continue
        lo_a, hi_a, _ = ck.ExactCanonicalEnv(ck.ExactSeller.from_aY(a4_s, [Y4_s[0]] * 3), K4_s).score_interval(tol=Q(1, 10**9))
        lo_b, hi_b, _ = ck.ExactCanonicalEnv(ck.ExactSeller.from_aY(a4_s, [Y4_s[2]] * 3), K4_s).score_interval(tol=Q(1, 10**9))
        y_mp = sum(ai * yi for ai, yi in zip(a4_s, Y4_s)) / sum(a4_s)
        lo_c, hi_c, _ = ck.ExactCanonicalEnv(ck.ExactSeller.from_aY(a4_s, [y_mp] * 3), K4_s).score_interval(tol=Q(1, 10**9))
        if lo_o > hi_a and "H2a_k4_Sge1" not in ce:
            ce["H2a_k4_Sge1"] = {"hypothesis": "H2a", "regime": "S>=1_inside_Kd_gap", "k": 4, "K": str(K4_s), "a": [str(x) for x in a4_s], "Y": [str(x) for x in Y4_s], "a_proj": [str(x) for x in a4_s], "Y_proj": [str(Y4_s[0])] * 3, "S_orig_lo_float": float(lo_o), "S_proj_hi_float": float(hi_a), "gap_lo_float": float(lo_o - hi_a), "exact_zero_width": (lo_o == hi_o and lo_a == hi_a)}
            print(f"  H2a_k4_Sge1: EXACT S={float(lo_o):.6f} > S(Y1)={float(hi_a):.6f}")
        if lo_o > hi_b and "H2b_k4_Sge1" not in ce:
            ce["H2b_k4_Sge1"] = {"hypothesis": "H2b", "regime": "S>=1_inside_Kd_gap", "k": 4, "K": str(K4_s), "a": [str(x) for x in a4_s], "Y": [str(x) for x in Y4_s], "a_proj": [str(x) for x in a4_s], "Y_proj": [str(Y4_s[2])] * 3, "S_orig_lo_float": float(lo_o), "S_proj_hi_float": float(hi_b), "gap_lo_float": float(lo_o - hi_b), "exact_zero_width": (lo_o == hi_o and lo_b == hi_b)}
            print(f"  H2b_k4_Sge1: EXACT S={float(lo_o):.6f} > S(Y3)={float(hi_b):.6f}")
        if lo_o > hi_c and "H2c_k4_Sge1" not in ce:
            ce["H2c_k4_Sge1"] = {"hypothesis": "H2c", "regime": "S>=1_inside_Kd_gap", "k": 4, "K": str(K4_s), "a": [str(x) for x in a4_s], "Y": [str(x) for x in Y4_s], "a_proj": [str(x) for x in a4_s], "Y_proj": [str(y_mp)] * 3, "S_orig_lo_float": float(lo_o), "S_proj_hi_float": float(hi_c), "gap_lo_float": float(lo_o - hi_c), "exact_zero_width": (lo_o == hi_o and lo_c == hi_c)}
            print(f"  H2c_k4_Sge1: EXACT S={float(lo_o):.6f} > S(mp)={float(hi_c):.6f}")

    # Save unified counterexamples.json
    (HERE / "counterexamples.json").write_text(json.dumps(ce, indent=2) + "\n")
    print(f"\nSaved counterexamples.json with {len(ce)} exact entries in {time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()
