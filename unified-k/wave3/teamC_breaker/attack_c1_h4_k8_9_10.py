#!/usr/bin/env python3
"""(C1) Refine staircase optima (a_D^(k), s_D^(k)) for k=3..10 and aggressively attack H4 at k=4..10.

Runs with uv + numpy + scipy. Writes results to c1_results.json in this directory.
Any candidate with S(a, Y; K_D^(k)) > 1 + 1e-11 is saved for exact Fraction verification.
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
from scipy.optimize import differential_evolution, minimize

HERE = Path(__file__).resolve().parent
BREAKER_DIR = HERE.parent.parent / "breaker"
sys.path.insert(0, str(BREAKER_DIR))
import canonical_k as ck  # noqa: E402


def refine_staircase(k: int, a_init: List[float], s_init: float) -> Dict:
    """Refine (a_D^(k), s_D^(k)) minimizing tau (equivalently K = B/L)."""
    m = k - 1

    def obj_logit(z: np.ndarray) -> float:
        a = 1.0 / (1.0 + np.exp(-np.clip(z[:-1], -30.0, 30.0)))
        s = 1.0 / (1.0 + np.exp(-np.clip(z[-1], -30.0, 30.0)))
        B, L, tau, K = ck.float_staircase_BK_ratio(a, float(s))
        if not math.isfinite(tau):
            return 1.0
        return tau

    def to_logit(a: List[float], s: float) -> np.ndarray:
        arr = list(a) + [s]
        return np.array([math.log(x / (1.0 - x)) for x in arr], dtype=float)

    def from_logit(z: np.ndarray) -> Tuple[List[float], float]:
        a = [float(1.0 / (1.0 + math.exp(-float(zi)))) for zi in z[:-1]]
        s = float(1.0 / (1.0 + math.exp(-float(z[-1]))))
        return a, s

    z = to_logit(a_init, s_init)
    # Alternate BFGS (tight gradient) and Nelder-Mead/Powell for ~14 digits
    for method, opts in [
        ("Nelder-Mead", {"xatol": 1e-13, "fatol": 1e-15, "maxiter": 8000, "maxfev": 20000}),
        ("BFGS", {"gtol": 1e-13, "eps": 1e-7, "maxiter": 500}),
        ("Powell", {"xtol": 1e-12, "ftol": 1e-15, "maxiter": 5000, "maxfev": 20000}),
        ("BFGS", {"gtol": 1e-14, "eps": 1e-8, "maxiter": 500}),
    ]:
        res = minimize(obj_logit, z, method=method, options=opts)
        if res.fun <= obj_logit(z):
            z = res.x

    # Coordinate line-polish with 1e-8..1e-12 steps using central-difference Newton check
    a_opt, s_opt = from_logit(z)
    B, L, tau, K = ck.float_staircase_BK_ratio(a_opt, s_opt)

    # Check gradient magnitude in (a, s) coordinates via central FD (h = 1e-6)
    h = 1e-6
    grad_inf = 0.0
    for i in range(m):
        ap = list(a_opt)
        am = list(a_opt)
        ap[i] += h
        am[i] -= h
        tp = ck.float_staircase_BK_ratio(ap, s_opt)[2]
        tm = ck.float_staircase_BK_ratio(am, s_opt)[2]
        grad_inf = max(grad_inf, abs((tp - tm) / (2 * h)))
    tp = ck.float_staircase_BK_ratio(a_opt, s_opt + h)[2]
    tm = ck.float_staircase_BK_ratio(a_opt, s_opt - h)[2]
    grad_inf = max(grad_inf, abs((tp - tm) / (2 * h)))

    # Also verify exact canonical score at K_opt with FloatCanonicalEnv
    seller = ck.float_seller_from_aY(a_opt, [1.0 - s_opt] * m)
    env = ck.FloatCanonicalEnv(seller, K, n_grid=128)
    S_chk = env.score()[0]

    return {
        "k": k,
        "a": a_opt,
        "s": s_opt,
        "x": 1.0 - s_opt,
        "tau": tau,
        "K": K,
        "grad_inf_tau": grad_inf,
        "all_mono": env._all_mono,
        "S_at_K": S_chk,
    }


def eval_score_safe(a: List[float], Y: List[float], K: float, n_grid: int = 64) -> float:
    s = ck.float_seller_from_aY(a, Y)
    if s is None:
        return -1.0
    env = ck.FloatCanonicalEnv(s, K, n_grid=n_grid)
    return env.score()[0]


def eval_score_and_NK(a: List[float], Y: List[float], K: float, n_grid: int = 128) -> Tuple[float, float, bool]:
    s = ck.float_seller_from_aY(a, Y)
    if s is None:
        return -1.0, 0.0, False
    env = ck.FloatCanonicalEnv(s, K, n_grid=n_grid)
    S = env.score()[0]
    NK_top = env.n(s[5][-1]) / (1.0 + K)
    return S, NK_top, env._all_mono


def attack_k(k: int, opt_info: Dict, rng: np.random.Generator, n_random: int, n_de_iters: int) -> Dict:
    """Run multi-strategy adversarial search for S(a, Y; K_D^(k)) > 1."""
    m = k - 1
    a_D = np.array(opt_info["a"], dtype=float)
    s_D = float(opt_info["s"])
    x_D = 1.0 - s_D
    K_D = float(opt_info["K"])

    # Baseline check
    S_base, NK_base, mono_base = eval_score_and_NK(list(a_D), [x_D] * m, K_D, n_grid=256)
    best = {
        "score": S_base,
        "source": "staircase_baseline",
        "a": list(a_D),
        "Y": [x_D] * m,
        "NK_top": NK_base,
        "all_mono": mono_base,
    }
    suspicious: List[Dict] = []

    def record(score: float, a: List[float], Y: List[float], src: str, refine_grid: int = 256):
        nonlocal best
        if score <= 0.95 and score <= best["score"]:
            return
        if score > 0.9999 or score > best["score"] - 1e-6:
            # Double check with finer grid
            s_ref, nk_ref, mono_ref = eval_score_and_NK(a, Y, K_D, n_grid=refine_grid)
            if s_ref > best["score"]:
                best = {
                    "score": s_ref,
                    "source": src,
                    "a": [float(v) for v in a],
                    "Y": [float(v) for v in Y],
                    "NK_top": float(nk_ref),
                    "all_mono": bool(mono_ref),
                }
            if s_ref > 1.0 + 1e-11:
                suspicious.append({
                    "k": k,
                    "K_D": K_D,
                    "score": s_ref,
                    "NK_top": float(nk_ref),
                    "source": src,
                    "a": [float(v) for v in a],
                    "Y": [float(v) for v in Y],
                    "all_mono": bool(mono_ref),
                })
        elif score > best["score"]:
            s_ref, nk_ref, mono_ref = eval_score_and_NK(a, Y, K_D, n_grid=refine_grid)
            if s_ref > best["score"]:
                best = {
                    "score": s_ref,
                    "source": src,
                    "a": [float(v) for v in a],
                    "Y": [float(v) for v in Y],
                    "NK_top": float(nk_ref),
                    "all_mono": bool(mono_ref),
                }

    # Parametrization 1: ordered Y via (s, R_1..R_{m-1}) in (0, 1)
    def unpack_ordered(u: np.ndarray) -> Tuple[List[float], List[float]]:
        a = [float(v) for v in u[:m]]
        s = float(u[m])
        Y = [1.0 - s]
        for r in u[m + 1 :]:
            Y.append(Y[-1] * float(r))
        return a, Y

    # Parametrization 2: arbitrary c (allows wild bypasses, Y_i > 1, inactive prefixes)
    def unpack_ac(u: np.ndarray) -> Tuple[List[float], List[float]] | None:
        a = [float(v) for v in u[:m]]
        gaps = np.exp(np.clip(u[m:], -12.0, 12.0))
        tot = float(np.sum(gaps))
        if tot <= 0 or not np.isfinite(tot):
            return None
        P = 1.0
        Y = []
        c_acc = 0.0
        for i in range(m):
            c_acc += float(gaps[i]) / tot
            P *= (1.0 - a[i])
            if P <= 0 or c_acc >= 1.0 - 1e-12:
                return None
            Y.append((1.0 - c_acc) / P)
        return a, Y

    # Parametrization 3: (a, Y) directly with ordering constraint c_i < c_{i+1}
    def make_direct_obj(n_grid: int = 48):
        def obj(u: np.ndarray) -> float:
            a = u[:m]
            Y = u[m:]
            if np.any(a <= 1e-7) or np.any(a >= 0.9999) or np.any(Y <= 1e-6):
                return 10.0
            sc = eval_score_safe(list(a), list(Y), K_D, n_grid=n_grid)
            if sc < 0.0:
                return 10.0
            return -sc
        return obj

    def make_ordered_obj(n_grid: int = 48):
        def obj(u: np.ndarray) -> float:
            if np.any(u[:m] <= 1e-7) or np.any(u[:m] >= 0.9999):
                return 10.0
            if not (1e-6 < u[m] < 0.9999):
                return 10.0
            if np.any(u[m + 1 :] <= 1e-5) or np.any(u[m + 1 :] > 1.0):
                return 10.0
            a, Y = unpack_ordered(u)
            sc = eval_score_safe(a, Y, K_D, n_grid=n_grid)
            if sc < 0.0:
                return 10.0
            return -sc
        return obj

    def make_ac_obj(n_grid: int = 48):
        def obj(u: np.ndarray) -> float:
            if np.any(u[:m] <= 1e-7) or np.any(u[:m] >= 0.9999):
                return 10.0
            pair = unpack_ac(u)
            if pair is None:
                return 10.0
            a, Y = pair
            sc = eval_score_safe(a, Y, K_D, n_grid=n_grid)
            if sc < 0.0:
                return 10.0
            return -sc
        return obj

    counts = {}

    # Strategy 1: Targeted structured starts (skewed a_1, pinched pairs, drops, bypasses, inactive prefix, boundary s)
    starts: List[Tuple[str, List[float], List[float]]] = []
    # 1a. Skewed tiny a_1 with various compensations
    for a1 in [1e-5, 1e-4, 1e-3, 5e-3, 0.01, 0.02]:
        a = list(a_D)
        a[0] = a1
        starts.append((f"skew_a1_{a1}", a, [x_D] * m))
        # Also bump a_2
        a2 = list(a)
        a2[1] = min(0.5, a_D[1] + a_D[0] - a1)
        starts.append((f"skew_a1_bump_a2_{a1}", a2, [x_D] * m))
        # And skew Y_1 > Y_2..
        Y_sk = [min(0.999, x_D * 1.03)] + [x_D * 0.985] * (m - 1)
        starts.append((f"skew_a1_Ydrop_{a1}", a2, Y_sk))

    # 1b. Pinched pairs a_r << a_{r+1}
    for r in range(m - 1):
        for eps in [1e-5, 1e-3, 0.01]:
            a = list(a_D)
            tot_pair = a[r] + a[r + 1]
            a[r] = eps
            a[r + 1] = min(0.7, tot_pair - eps)
            starts.append((f"pinch_r{r+1}_{eps}", a, [x_D] * m))
            # With drop across r, r+1
            Yd = [x_D * (1.015 if i < r + 1 else 0.99) for i in range(m)]
            starts.append((f"pinch_drop_r{r+1}_{eps}", a, Yd))
            # With bypass across r, r+1
            Yb = [x_D * (0.97 if i == r else 1.005) for i in range(m)]
            starts.append((f"pinch_bypass_r{r+1}_{eps}", a, Yb))

    # 1c. Multiple drops / alternating bypasses / forced l=0 bypass (Y_i > 1)
    for tag, Ymod in [
        ("multidrop_lin", [x_D * (1.0 + 0.02 * (1 - 2 * i / max(1, m - 1))) for i in range(m)]),
        ("bypass_alt", [x_D * (0.96 if i % 2 == 0 else 1.02) for i in range(m)]),
        ("bypass_l0_mid", [x_D * 0.97] * (m // 2) + [1.01] + [x_D * 0.99] * (m - m // 2 - 1)),
        ("bypass_l0_top", [x_D * 0.98] * (m - 1) + [1.015]),
        ("bypass_only1", [x_D * 0.85] + [x_D * 1.01] * (m - 1)),
        ("bypass_big_jump", [x_D * 0.7] + [x_D * 1.03] * (m - 1)),
        ("s_low_near_act", [min(0.99, x_D * 1.06)] * m),
        ("s_high", [x_D * 0.88] * m),
    ]:
        # Make sure costs are strictly increasing
        s_t = ck.float_seller_from_aY(list(a_D), Ymod)
        if s_t is not None:
            starts.append((tag, list(a_D), Ymod))
    # Inactive prefix: choose c_1 tiny, push a_1 small
    for a1 in [1e-4, 1e-3, 0.01]:
        a = list(a_D)
        a[0] = a1
        Y_in = [min(0.9999, 1.0 / (1.0 - a1) * 0.999)] + [x_D] * (m - 1)
        if ck.float_seller_from_aY(a, Y_in) is not None:
            starts.append((f"inactive_a1_{a1}", a, Y_in))

    # Also add pure random feasible starts (global, skewed, bypass, clustered)
    for idx in range(n_random):
        mode = idx % 4
        if mode == 0:
            # Near staircase with moderate perturbation
            a = np.clip(a_D * np.exp(rng.normal(0.0, 0.45, m)), 1e-4, 0.6)
            Y = np.clip(x_D * np.exp(rng.normal(0.0, 0.04, m)), 0.4, 1.08)
            tag = "near_pert"
        elif mode == 1:
            # Wild log-uniform hazards + arbitrary ordered costs
            a = 10.0 ** rng.uniform(-5.0, -0.3, m)
            gaps = np.exp(rng.normal(0.0, 1.2, k))
            c = np.cumsum(gaps[:-1]) / np.sum(gaps)
            P = np.cumprod(1.0 - a)
            Y = (1.0 - c) / P
            tag = "wild_log_ac"
        elif mode == 2:
            # Skewed tiny a_1 or pinched pair + arbitrary Y
            a = np.clip(a_D * np.exp(rng.normal(0.0, 0.25, m)), 1e-5, 0.6)
            r = int(rng.integers(0, m))
            a[r] = 10.0 ** rng.uniform(-6.0, -1.5)
            Y = np.clip(x_D * np.exp(rng.normal(0.0, 0.06, m)), 0.3, 1.15)
            tag = "skew_wild"
        else:
            # Dirichlet-ish hazards + ordered Y with random drops
            a = rng.uniform(0.005, 0.35, m)
            s0 = float(rng.uniform(0.02, 0.30))
            Rs = rng.uniform(0.75, 1.0, m - 1)
            Y = [1.0 - s0]
            for rv in Rs:
                Y.append(Y[-1] * float(rv))
            tag = "global_ord"
        if ck.float_seller_from_aY(list(a), list(Y)) is not None:
            sc = eval_score_safe(list(a), list(Y), K_D, n_grid=48)
            record(sc, list(a), list(Y), tag, refine_grid=128)
            if sc > 0.85:
                starts.append((tag, [float(v) for v in a], [float(v) for v in Y]))

    # Evaluate all structured starts and pick top candidates to polish locally
    scored_starts: List[Tuple[float, str, List[float], List[float]]] = []
    for tag, a, Y in starts:
        sc = eval_score_safe(a, Y, K_D, n_grid=48)
        if sc > 0:
            record(sc, a, Y, tag, refine_grid=128)
            scored_starts.append((sc, tag, a, Y))
    scored_starts.sort(key=lambda t: -t[0])
    counts["n_starts_evaluated"] = len(scored_starts)

    # Polish diverse top starts + forced structured starts using Nelder-Mead & Powell
    polish_list = scored_starts[:6]
    # Also ensure top skew_a1, pinch, bypass, inactive starts get polished
    seen_prefixes = set()
    for item in scored_starts:
        pref = item[1].split("_")[0] + "_" + (item[1].split("_")[1] if len(item[1].split("_")) > 1 else "")
        if pref not in seen_prefixes and len(polish_list) < 16:
            seen_prefixes.add(pref)
            polish_list.append(item)

    dir_obj = make_direct_obj(n_grid=48)
    for sc0, tag, a0, Y0 in polish_list:
        u0 = np.array(a0 + Y0, dtype=float)
        res = minimize(dir_obj, u0, method="Nelder-Mead", options={"maxiter": 600, "xatol": 1e-7, "fatol": 1e-9})
        a1, Y1 = [float(v) for v in res.x[:m]], [float(v) for v in res.x[m:]]
        if ck.float_seller_from_aY(a1, Y1) is not None:
            record(-float(res.fun), a1, Y1, f"NM_{tag}", refine_grid=256)
        res2 = minimize(dir_obj, res.x, method="Powell", options={"maxiter": 40, "xtol": 1e-6, "ftol": 1e-9})
        a2, Y2 = [float(v) for v in res2.x[:m]], [float(v) for v in res2.x[m:]]
        if ck.float_seller_from_aY(a2, Y2) is not None:
            record(-float(res2.fun), a2, Y2, f"Powell_{tag}", refine_grid=256)

    # Differential Evolution 1: local box around staircase (ordered Y)
    ord_obj = make_ordered_obj(n_grid=36)
    bounds_ord = [(max(1e-5, float(a_D[i]) * 0.05), min(0.6, float(a_D[i]) * 3.0)) for i in range(m)]
    bounds_ord += [(max(0.01, s_D * 0.4), min(0.45, s_D * 2.5))]
    bounds_ord += [(0.80, 1.0)] * (m - 1)
    de1 = differential_evolution(
        ord_obj, bounds_ord, maxiter=n_de_iters, popsize=6, tol=1e-6,
        seed=int(rng.integers(0, 10**8)), polish=False,
    )
    a_de1, Y_de1 = unpack_ordered(de1.x)
    res_p = minimize(dir_obj, np.array(a_de1 + Y_de1), method="Nelder-Mead", options={"maxiter": 800})
    a_p, Y_p = [float(v) for v in res_p.x[:m]], [float(v) for v in res_p.x[m:]]
    record(-float(de1.fun), a_de1, Y_de1, "DE_ord", refine_grid=256)
    if ck.float_seller_from_aY(a_p, Y_p) is not None:
        record(-float(res_p.fun), a_p, Y_p, "DE_ord_NM", refine_grid=256)

    # Differential Evolution 2: wild bypass box around staircase (direct Y allowing Y_i > Y_{i-1} and Y_i > 1)
    bounds_dir = [(max(1e-5, float(a_D[i]) * 0.01), min(0.7, float(a_D[i]) * 4.0)) for i in range(m)]
    bounds_dir += [(x_D * 0.70, min(1.15, x_D * 1.15)) for _ in range(m)]
    de2 = differential_evolution(
        dir_obj, bounds_dir, maxiter=n_de_iters, popsize=6, tol=1e-6,
        seed=int(rng.integers(0, 10**8)), polish=False,
    )
    a_de2, Y_de2 = [float(v) for v in de2.x[:m]], [float(v) for v in de2.x[m:]]
    if ck.float_seller_from_aY(a_de2, Y_de2) is not None:
        record(-float(de2.fun), a_de2, Y_de2, "DE_bypass", refine_grid=256)
        res_p2 = minimize(dir_obj, de2.x, method="Nelder-Mead", options={"maxiter": 800})
        a_p2, Y_p2 = [float(v) for v in res_p2.x[:m]], [float(v) for v in res_p2.x[m:]]
        if ck.float_seller_from_aY(a_p2, Y_p2) is not None:
            record(-float(res_p2.fun), a_p2, Y_p2, "DE_bypass_NM", refine_grid=256)

    # Differential Evolution 3: unconstrained (a, log-gaps c) allowing extreme skewness & bypasses
    ac_obj = make_ac_obj(n_grid=36)
    bounds_ac = [(1e-5, 0.7)] * m + [(-4.0, 4.0)] * k
    de3 = differential_evolution(
        ac_obj, bounds_ac, maxiter=max(15, n_de_iters // 2), popsize=5, tol=1e-5,
        seed=int(rng.integers(0, 10**8)), polish=False,
    )
    pair3 = unpack_ac(de3.x)
    if pair3 is not None:
        record(-float(de3.fun), pair3[0], pair3[1], "DE_global_ac", refine_grid=256)

    # Strategy 4: Force-fixed tiny a_1 = 1e-4, 1e-3, 1e-2 and optimize remaining (a_2..a_{k-1}, Y)
    for a1_fix in [1e-4, 1e-3, 0.01]:
        def sub_obj(v: np.ndarray) -> float:
            aa = [a1_fix] + [float(x) for x in v[: m - 1]]
            YY = [float(x) for x in v[m - 1 :]]
            sc = eval_score_safe(aa, YY, K_D, n_grid=48)
            return -sc if sc >= 0.0 else 10.0

        v0 = np.array(list(a_D[1:]) + [x_D] * m, dtype=float)
        res_s = minimize(sub_obj, v0, method="Nelder-Mead", options={"maxiter": 600})
        aa_s = [a1_fix] + [float(x) for x in res_s.x[: m - 1]]
        YY_s = [float(x) for x in res_s.x[m - 1 :]]
        if ck.float_seller_from_aY(aa_s, YY_s) is not None:
            record(-float(res_s.fun), aa_s, YY_s, f"fixed_a1_{a1_fix}", refine_grid=256)

    # Strategy 5: Explicit bypass sweep (fix a near a_D, pinch Y_r < Y_{r+1} at various depths)
    for r in range(m - 1):
        for drop in [0.002, 0.02, 0.1, 0.3]:
            def byp_obj(v: np.ndarray) -> float:
                aa = [float(x) for x in v[:m]]
                yy = [float(v[m])] * m
                yy[r] = max(0.05, yy[r] - drop)
                sc = eval_score_safe(aa, yy, K_D, n_grid=48)
                return -sc if sc >= 0.0 else 10.0

            v0 = np.array(list(a_D) + [x_D], dtype=float)
            res_b = minimize(byp_obj, v0, method="Nelder-Mead", options={"maxiter": 400})
            aa_b = [float(x) for x in res_b.x[:m]]
            yy_b = [float(res_b.x[m])] * m
            yy_b[r] = max(0.05, yy_b[r] - drop)
            if ck.float_seller_from_aY(aa_b, yy_b) is not None:
                record(-float(res_b.fun), aa_b, yy_b, f"byp_r{r+1}_d{drop}", refine_grid=256)

    # Also refine best with n_grid=512
    s_512, nk_512, mono_512 = eval_score_and_NK(best["a"], best["Y"], K_D, n_grid=512)
    best["score_512"] = float(s_512)
    best["NK_top_512"] = float(nk_512)
    best["all_mono_512"] = bool(mono_512)

    return {
        "k": k,
        "K_D": K_D,
        "tau_D": opt_info["tau"],
        "S_baseline_256": float(S_base),
        "NK_baseline_256": float(NK_base),
        "best": best,
        "suspicious_gt_1p1e11": suspicious,
        "counts": counts,
    }


def main() -> None:
    t0 = time.time()
    w_path = BREAKER_DIR / "witnesses_k8_9_10.json"
    w_data = json.loads(w_path.read_text())
    rng = np.random.default_rng(20261220)

    print("=== (C1a) Refining staircase optima (a_D^(k), s_D^(k)) for k = 3..10 ===")
    refined: Dict[str, Dict] = {}
    for k in range(3, 11):
        b = w_data["benchmarks_k3_to_k10_float"][str(k)]
        info = refine_staircase(k, b["a_float"], b["s_float"])
        if str(k) in w_data["exact_verified_witnesses"]:
            ew = w_data["exact_verified_witnesses"][str(k)]
            K_up = 0.5 * (float(ew["K_upper_lo_str"].split("/")[0]) + float(ew["K_upper_hi_str"].split("/")[0])) / float(ew["K_upper_lo_str"].split("/")[1])
            tau_up = 0.5 * (float(ew["tau_upper_lo_str"].split("/")[0]) + float(ew["tau_upper_hi_str"].split("/")[0])) / float(ew["tau_upper_lo_str"].split("/")[1])
            info["wave1_tau_upper"] = tau_up
            info["wave1_K_upper"] = K_up
            info["wave1_tau_gap"] = tau_up - info["tau"]
            info["wave1_K_gap"] = K_up - info["K"]
            info["wave1_denom"] = ew["denom"]
            info["wave1_max_a_diff"] = max(
                abs(float(Q(ew["a_str"][i])) - info["a"][i]) for i in range(k - 1)
            )
            info["wave1_s_diff"] = abs(float(Q(ew["s_str"])) - info["s"])
        else:
            info["wave1_tau_gap"] = b["tau_float"] - info["tau"]
            info["wave1_K_gap"] = b["K_float"] - info["K"]
        refined[str(k)] = info
        extra = ""
        if "wave1_tau_upper" in info:
            extra = (
                f" | wave1_dTau={info['wave1_tau_gap']:.3e}, dK={info['wave1_K_gap']:.3e}"
                f", max|da|={info['wave1_max_a_diff']:.2e}, |ds|={info['wave1_s_diff']:.2e}"
            )
        print(
            f"  k={k:2d}: tau={info['tau']:.15f}, K={info['K']:.14f}, "
            f"grad_inf={info['grad_inf_tau']:.2e}, S_chk={info['S_at_K']:.15f}, mono={info['all_mono']}{extra}",
            flush=True,
        )

    print("\n=== (C1b) Aggressive adversarial H4 attack at k = 4..10 ===")
    attacks: Dict[str, Dict] = {}
    configs = {
        4: (350, 45),
        5: (300, 40),
        6: (250, 35),
        7: (220, 30),
        8: (200, 28),
        9: (140, 22),
        10: (100, 18),
    }
    any_suspicious = False
    for k in [4, 5, 6, 7, 8, 9, 10]:
        tk = time.time()
        n_rand, n_de = configs[k]
        res = attack_k(k, refined[str(k)], rng, n_random=n_rand, n_de_iters=n_de)
        attacks[str(k)] = res
        b = res["best"]
        n_susp = len(res["suspicious_gt_1p1e11"])
        if n_susp > 0:
            any_suspicious = True
        print(
            f"  k={k:2d} ({time.time()-tk:.1f}s): base={res['S_baseline_256']:.15f}, "
            f"best={b['score']:.15f} (512: {b['score_512']:.15f}) via {b['source']}, "
            f"NK_top={b['NK_top_512']:.6f}, mono={b['all_mono_512']}, susp={n_susp}",
            flush=True,
        )
        if n_susp > 0:
            print(f"    !!! ALERT: SUSPICIOUS H4 CANDIDATES FOUND AT k={k}: {n_susp} !!!")
            for sc_item in res["suspicious_gt_1p1e11"][:3]:
                print(f"      score={sc_item['score']:.15f}, src={sc_item['source']}, a={sc_item['a']}, Y={sc_item['Y']}")

    out = {
        "refined_staircases": refined,
        "h4_attacks": attacks,
        "any_suspicious": any_suspicious,
        "elapsed_sec": time.time() - t0,
    }
    out_path = HERE / "c1_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} in {time.time() - t0:.1f}s. any_suspicious={any_suspicious}")


if __name__ == "__main__":
    main()
