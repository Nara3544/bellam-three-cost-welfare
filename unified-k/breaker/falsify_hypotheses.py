#!/usr/bin/env python3
"""Adversarial falsification suite for unified finite-k structural reduction hypotheses.

Tests across k = 3, 4, 5, 6, 7, 8 BOTH globally (on feasible active sellers) AND
on the near-violating / strictly-violating set:
  - S(a, Y; K_D^(k)) >= 0.99 (and checking for any S > 1 -> H4 failure!)
  - S(a, Y; K) >= 1.0 at K = K_D^(k) + eps, where 0 < eps < K_D^(k-1) - K_D^(k)
    so that target gamma = K/(1+K) lies strictly in (tau_D^(k), tau_D^(k-1)):
    high-test violations exist while the (k-1)-cost low-test bound N_K(c_{k-1}) <= 1
    still holds!
    (NOTE on sign: K = gamma/(1-gamma), lambda = 1/(1+K), n_K nondecreasing in K,
     so K > K_D^(k) creates strict violations S > 1; K < K_D^(k) makes S < 1 everywhere
     if H4 holds.)

Hypotheses tested:
  H1a: Upper-envelope contact projection tilde_Y_i = max_{m>=i} Y_m at fixed hazards a.
  H1b: Clamped contact projection tilde_Y_i = min(1 - 1e-6, max_{m>=i} Y_m) at fixed a.
  H2a: Ordered diagonal projection Y_bar = Y_1.
  H2b: Ordered diagonal projection Y_bar = Y_{k-1}.
  H2c: Ordered mean-preserving diagonal projection Y_bar = sum(a_j Y_j) / sum(a_j).
  H2d: Optimal-switch 1D fixed-hazard diagonal domination:
       sup_{Y_bar in (0, 1)} S(a, (Y_bar,...,Y_bar); K) >= S(a, Y; K)
       (and also Y_bar in (0, 1/P_1) for unrestricted Y).
  H3a: Local mean-preserving squeeze a_{j-1} dY_{j-1} + a_j dY_j = 0 (dY_{j-1}<0<dY_j)
       on strict drops Y_{j-1} > Y_j.
  H3b: Single-coordinate moves Y_{j-1} down alone, or Y_j up alone.
  H3c: Mixed-direction ascent at fixed a: does every ordered violating point with
       some R_m < 1 admit a feasible ascent direction, or is there a strict
       interior/off-diagonal local maximizer of S(a, Y; K) at fixed a?
       Also checks individual dS/dR_m signs (especially dS/dR_1 < 0).
  H4:  Global unrestricted staircase conjecture gamma_k = tau_D^(k) (searches for
       ANY feasible k-cost seller with S(a, Y; K_D^(k)) > 1).
  H5a: Inactive first positive cost (n_K(theta_1(1)) = 0) with S(a, Y; K) >= 1.
  H5b: Cost-fixed upper-envelope CDF projection tilde_F_i = max_{m>=i} (1-c_m)F_m/(1-c_i).

All best candidate counterexamples are converted to clean exact fractions.Fraction
parameters and verified in pure rational arithmetic (ZERO floats, assertions enabled).
"""

from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction as Q
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.optimize import minimize, minimize_scalar

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import canonical_k as ck  # noqa: E402


# Load optimized staircase benchmarks from witnesses_k8_9_10.json
def load_benchmarks() -> Dict[int, Dict]:
    data = json.loads((HERE / "witnesses_k8_9_10.json").read_text())
    out = {}
    for ks, rec in data["benchmarks_k3_to_k10_float"].items():
        k = int(ks)
        out[k] = rec
    # Use exact rational upper witness K for k=8 as our threshold for H4
    for ks, rec in data["exact_verified_witnesses"].items():
        k = int(ks)
        out[k]["K_exact_upper"] = rec["K_upper_float"]
        out[k]["tau_exact_upper"] = rec["tau_upper_float"]
    return out


# ---------------------------------------------------------------------------
# Projections
# ---------------------------------------------------------------------------

def proj_h1a(a: List[float], Y: List[float]) -> Optional[List[float]]:
    m = len(Y)
    tY = list(Y)
    for i in range(m - 2, -1, -1):
        if tY[i + 1] > tY[i]:
            tY[i] = tY[i + 1]
    if (1.0 - a[0]) * tY[0] >= 1.0 - 1e-12:
        return None
    return tY


def proj_h1b(a: List[float], Y: List[float], cap: float = 1.0 - 1e-9) -> Optional[List[float]]:
    m = len(Y)
    tY = list(Y)
    for i in range(m - 2, -1, -1):
        if tY[i + 1] > tY[i]:
            tY[i] = tY[i + 1]
    tY = [min(y, cap) for y in tY]
    if (1.0 - a[0]) * tY[0] >= 1.0 - 1e-12:
        return None
    return tY


def proj_h5b_cost_fixed_cdf(c: List[float], F: List[float]) -> Optional[Tuple[List[float], List[float]]]:
    """Fixed costs c, replace F_i by tilde_F_i = max_{m>=i} (1-c_m)F_m / (1-c_i)."""
    k = len(c)
    tF = [0.0] * k
    best_prof = 0.0
    for i in range(k - 1, -1, -1):
        prof = (1.0 - c[i]) * F[i]
        if prof > best_prof:
            best_prof = prof
        tF[i] = best_prof / (1.0 - c[i])
    # Verify valid strictly increasing CDF with positive masses
    if tF[0] <= 1e-14 or tF[-1] > 1.0 + 1e-12:
        return None
    tF[-1] = 1.0
    tf = [tF[0]] + [tF[i] - tF[i - 1] for i in range(1, k)]
    if any(fi <= 1e-14 for fi in tf):
        return None
    # Convert back to (a, Y)
    ta = [tf[i] / tF[i] for i in range(1, k)]
    P = [1.0]
    for ai in ta:
        P.append(P[-1] * (1.0 - ai))
    tY = [(1.0 - c[i]) / P[i] for i in range(1, k)]
    return ta, tY


def sup_diag_score(a: List[float], K: float, allow_above_1: bool = False, n_grid: int = 48) -> Tuple[float, float]:
    """Compute sup_{Y_bar in (0, hi)} S(a, (Y_bar,...,Y_bar); K). Returns (best_S, best_Ybar)."""
    hi = (1.0 / (1.0 - a[0]) - 1e-6) if allow_above_1 else (1.0 - 1e-6)
    lo = 1e-5
    # Coarse grid search over Y_bar (focusing heavily near 0.7..0.99 where active peaks live)
    grid = np.unique(np.concatenate([
        np.linspace(lo, 0.5, 10),
        np.linspace(0.5, 0.995, 28),
        np.linspace(0.995, hi, 8 if allow_above_1 else 4),
    ]))
    vals = []
    for yb in grid:
        s_val = ck.float_score_aY(a, [float(yb)] * len(a), K, n_grid=n_grid)
        vals.append(s_val)
    best_idx = int(np.argmax(vals))
    best_S = float(vals[best_idx])
    best_y = float(grid[best_idx])
    # Refine around top 2 local peaks
    cand_indices = [best_idx]
    for i in range(1, len(vals) - 1):
        if vals[i] >= vals[i - 1] and vals[i] >= vals[i + 1] and i != best_idx:
            cand_indices.append(i)
    cand_indices = sorted(cand_indices, key=lambda idx: vals[idx], reverse=True)[:3]
    for idx in cand_indices:
        gl = float(grid[max(0, idx - 1)])
        gr = float(grid[min(len(grid) - 1, idx + 1)])
        if gr - gl < 1e-10:
            continue
        res = minimize_scalar(
            lambda y: -ck.float_score_aY(a, [float(y)] * len(a), K, n_grid=n_grid),
            bounds=(gl, gr),
            method="bounded",
            options={"xatol": 1e-9, "maxiter": 60},
        )
        if -res.fun > best_S:
            best_S = float(-res.fun)
            best_y = float(res.x)
    return best_S, best_y


# ---------------------------------------------------------------------------
# Exact rational verification helpers (ZERO floats)
# ---------------------------------------------------------------------------

def rat(x: float, denom: int = 10**6) -> Q:
    return Q(int(round(x * denom)), denom)


def verify_exact_pair(
    a_f: List[float],
    Y1_f: List[float],
    Y2_f: List[float],
    K_f: float,
    a2_f: Optional[List[float]] = None,
    denom: int = 10**6,
    K_denom: int = 10**6,
    tol_exp: int = 10,
    max_splits: int = 400,
    mode: str = "score_drop",
    require_s1_ge_1: bool = False,
) -> Optional[Dict]:
    """Convert floats to clean rationals and verify S1 > S2 (and optionally S1 >= 1) in pure Fraction."""
    a1_q = [rat(x, denom) for x in a_f]
    Y1_q = [rat(x, denom) for x in Y1_f]
    a2_q = a1_q if a2_f is None else [rat(x, denom) for x in a2_f]
    Y2_q = [rat(x, denom) for x in Y2_f]
    K_q = rat(K_f, K_denom)
    try:
        s1 = ck.ExactSeller.from_aY(a1_q, Y1_q)
        s2 = ck.ExactSeller.from_aY(a2_q, Y2_q)
    except AssertionError:
        return None
    if mode == "h1a":
        # Recompute exact tilde_Y from exact Y1_q
        m = len(Y1_q)
        Y2_q = list(Y1_q)
        for i in range(m - 2, -1, -1):
            if Y2_q[i + 1] > Y2_q[i]:
                Y2_q[i] = Y2_q[i + 1]
        try:
            s2 = ck.ExactSeller.from_aY(a1_q, Y2_q)
        except AssertionError:
            return None
    elif mode == "h2a":
        Y2_q = [Y1_q[0]] * len(Y1_q)
        s2 = ck.ExactSeller.from_aY(a1_q, Y2_q)
    elif mode == "h2b":
        Y2_q = [Y1_q[-1]] * len(Y1_q)
        s2 = ck.ExactSeller.from_aY(a1_q, Y2_q)
    elif mode == "h2c":
        ybar = sum(ai * yi for ai, yi in zip(a1_q, Y1_q)) / sum(a1_q)
        Y2_q = [ybar] * len(Y1_q)
        s2 = ck.ExactSeller.from_aY(a1_q, Y2_q)
    elif mode == "h5b":
        # Recompute exact cost-fixed CDF projection from exact s1
        k = s1.k
        tF = [Q(0)] * k
        best_p = Q(0)
        for i in range(k - 1, -1, -1):
            p = (1 - s1.c[i]) * s1.F[i]
            if p > best_p:
                best_p = p
            tF[i] = best_p / (1 - s1.c[i])
        tF[-1] = Q(1)
        tf = [tF[0]] + [tF[i] - tF[i - 1] for i in range(1, k)]
        if any(fi <= 0 for fi in tf):
            return None
        s2 = ck.ExactSeller.from_cf(s1.c, tf)
        a2_q, Y2_q = list(s2.a), list(s2.Y)

    tol = Q(1, 10**tol_exp)
    e1 = ck.ExactCanonicalEnv(s1, K_q)
    e2 = ck.ExactCanonicalEnv(s2, K_q)
    s1_lo, s1_hi, _ = e1.score_interval(tol=tol, max_splits=max_splits)
    s2_lo, s2_hi, _ = e2.score_interval(tol=tol, max_splits=max_splits)
    if require_s1_ge_1 and s1_lo < 1:
        return None
    if s1_lo <= s2_hi:
        return None
    return {
        "k": s1.k,
        "K": str(K_q),
        "K_float": float(K_q),
        "a": [str(x) for x in a1_q],
        "Y": [str(x) for x in Y1_q],
        "a_proj": [str(x) for x in a2_q],
        "Y_proj": [str(x) for x in Y2_q],
        "c": [str(x) for x in s1.c],
        "c_proj": [str(x) for x in s2.c],
        "S_orig_lo": str(s1_lo),
        "S_orig_hi": str(s1_hi),
        "S_orig_float": float((s1_lo + s1_hi) / 2),
        "S_proj_lo": str(s2_lo),
        "S_proj_hi": str(s2_hi),
        "S_proj_float": float((s2_lo + s2_hi) / 2),
        "gap_lo_exact": str(s1_lo - s2_hi),
        "gap_lo_float": float(s1_lo - s2_hi),
        "exact_zero_width": (s1_lo == s1_hi and s2_lo == s2_hi),
    }


def verify_exact_single(
    a_f: List[float],
    Y_f: List[float],
    K_f: float,
    denom: int = 10**6,
    K_denom: int = 10**6,
    tol_exp: int = 10,
    max_splits: int = 400,
) -> Optional[Dict]:
    a_q = [rat(x, denom) for x in a_f]
    Y_q = [rat(x, denom) for x in Y_f]
    K_q = rat(K_f, K_denom)
    try:
        s = ck.ExactSeller.from_aY(a_q, Y_q)
    except AssertionError:
        return None
    env = ck.ExactCanonicalEnv(s, K_q)
    slo, shi, terms = env.score_interval(tol=Q(1, 10**tol_exp), max_splits=max_splits)
    return {
        "k": s.k,
        "K": str(K_q),
        "K_float": float(K_q),
        "a": [str(x) for x in a_q],
        "Y": [str(x) for x in Y_q],
        "S_lo": str(slo),
        "S_hi": str(shi),
        "S_float": float((slo + shi) / 2),
        "term1_theta": str(terms[0][0]),
        "term1_lo": str(terms[0][1]),
        "term1_hi": str(terms[0][2]),
        "exact_zero_width": (slo == shi),
        "is_ordered_Y": s.is_ordered_Y(),
        "has_bypass_at_1": s.has_bypass_at_1(),
    }


# ---------------------------------------------------------------------------
# Candidate sampler (covers full feasible space + bypasses + near-staircase)
# ---------------------------------------------------------------------------

def sample_random_feasible(k: int, rng: np.random.Generator, regime: str):
    m = k - 1
    if regime == "uniform_ordered":
        a = rng.uniform(0.01, 0.35, size=m).tolist()
        s = float(rng.uniform(0.01, 0.45))
        Rs = rng.uniform(0.4, 1.0, size=m - 1)
        Y = [1.0 - s]
        for r in Rs:
            Y.append(Y[-1] * float(r))
        return a, Y
    elif regime == "wild_bypass":
        a = rng.uniform(0.005, 0.55, size=m).tolist()
        # Generate random increasing costs in (0, 1) -> arbitrary Y including bypasses & Y > 1!
        gaps = rng.exponential(1.0, size=k)
        cs = np.cumsum(gaps[:-1]) / np.sum(gaps)
        P = [1.0]
        for ai in a:
            P.append(P[-1] * (1.0 - ai))
        Y = [(1.0 - float(cs[i])) / P[i + 1] for i in range(m)]
        return a, Y
    elif regime == "near_staircase":
        # Perturb around smooth staircase hazards
        a = [min(0.4, max(0.005, (0.38 + 0.36 * (i / max(1, m - 1)) ** 0.7) / k * float(np.exp(rng.normal(0, 0.35))))) for i in range(m)]
        s = float(np.clip(0.09 * np.exp(rng.normal(0, 0.45)), 0.01, 0.4))
        Y = [1.0 - s]
        for i in range(m - 1):
            r = float(np.clip(1.0 - rng.exponential(0.08), 0.3, 1.0))
            Y.append(Y[-1] * r)
        return a, Y
    elif regime == "near_staircase_bypass":
        a = [min(0.4, max(0.005, (0.38 + 0.36 * (i / max(1, m - 1)) ** 0.7) / k * float(np.exp(rng.normal(0, 0.35))))) for i in range(m)]
        s = float(np.clip(0.09 * np.exp(rng.normal(0, 0.45)), 0.01, 0.35))
        base = 1.0 - s
        Y = [base * float(np.exp(rng.normal(0, 0.08))) for _ in range(m)]
        # Make sure costs remain ordered
        if ck.float_seller_from_aY(a, Y) is None:
            return None
        return a, Y
    elif regime == "tiny_a1_inactive":
        a = [float(rng.uniform(0.001, 0.05))] + rng.uniform(0.03, 0.25, size=m - 1).tolist()
        s = float(rng.uniform(0.01, 0.12))
        Y = [1.0 - s]
        for _ in range(m - 1):
            Y.append(Y[-1] * float(rng.uniform(0.6, 1.0)))
        return a, Y
    elif regime == "large_drop_single":
        a = [min(0.4, max(0.01, (0.38 + 0.36 * (i / max(1, m - 1)) ** 0.7) / k * float(np.exp(rng.normal(0, 0.25))))) for i in range(m)]
        s = float(np.clip(0.09 * np.exp(rng.normal(0, 0.35)), 0.01, 0.3))
        Y = [1.0 - s] * m
        j = int(rng.integers(1, m))
        drop = float(rng.uniform(0.02, 0.45))
        for i in range(j, m):
            Y[i] = Y[j - 1] * (1.0 - drop)
        return a, Y
    return None


def main():
    t_start = time.time()
    rng = np.random.default_rng(20261219)
    benches = load_benchmarks()

    # Exact K_D benchmarks (from repo for k=3..7; from exact witness for k=8)
    K_D = {k: benches[k]["K_float"] for k in range(3, 9)}
    print("Benchmarks K_D^(k) / tau_D^(k):")
    for k in range(3, 9):
        gap = (K_D[k - 1] - K_D[k]) if k >= 4 else float("nan")
        print(f"  k={k}: tau_D={benches[k]['tau_float']:.12f}  K_D={K_D[k]:.10f}  gap_to_k-1={gap:.6f}")

    # Store best float & exact counterexamples
    results: Dict[str, Dict] = {}
    ce_exact: Dict[str, Dict] = {}

    def record(key: str, val: float, payload: Dict):
        if key not in results or val > results[key]["score"]:
            results[key] = {"score": float(val), **payload}

    # ------------------------------------------------------------------
    # PART 1: Broad scan across k = 3..8 for H1, H2, H3, H5
    # ------------------------------------------------------------------
    print("\n=== PART 1: Broad scan (global & near-boundary & S>=1 at K = K_D + eps) ===")
    for k in range(3, 9):
        m = k - 1
        Kd = K_D[k]
        # eps strictly inside (0, K_D^(k-1) - K_D^(k)) for k >= 4
        if k >= 4:
            gap = K_D[k - 1] - Kd
            eps_list = [0.0, 0.01 * gap, 0.08 * gap, 0.35 * gap, 0.75 * gap]
        else:
            eps_list = [0.0, 0.01, 0.05, 0.25]
        K_test = [Kd + e for e in eps_list]

        n_samples = 900 if k <= 6 else (500 if k == 7 else 350)
        regimes = [
            "uniform_ordered",
            "wild_bypass",
            "near_staircase",
            "near_staircase_bypass",
            "tiny_a1_inactive",
            "large_drop_single",
        ]
        hits_ge_1 = 0
        hits_ge_099_Kd = 0
        for s_idx in range(n_samples):
            reg = regimes[s_idx % len(regimes)]
            pt = sample_random_feasible(k, rng, reg)
            if pt is None:
                continue
            a, Y = pt
            seller = ck.float_seller_from_aY(a, Y)
            if seller is None:
                continue
            is_ordered = all(Y[i] >= Y[i + 1] - 1e-15 for i in range(m - 1))
            has_bypass = any(Y[i] < Y[i + 1] - 1e-12 for i in range(m - 1)) or any(y > 1.0 + 1e-12 for y in Y)

            for e_idx, K in enumerate(K_test):
                env = ck.FloatCanonicalEnv(seller, K, n_grid=48)
                S, nvals, thetas = env.score()
                if e_idx == 0:
                    if S >= 0.99:
                        hits_ge_099_Kd += 1
                    record(f"H4_max_S_Kd_k{k}", S, {"k": k, "K": K, "a": a, "Y": Y, "S": S, "regime": reg})
                if S >= 1.0:
                    hits_ge_1 += 1

                # H5a: inactive first positive cost with S >= 1 (inside K_D^(k) < K < K_D^(k-1))
                if nvals[0] <= 1e-12 and S >= 0.99:
                    record(f"H5a_inactive_k{k}_global", S, {"k": k, "K": K, "a": a, "Y": Y, "S": S, "theta1": thetas[0], "regime": reg})
                    if S >= 1.0:
                        record(f"H5a_inactive_k{k}_Sge1", S, {"k": k, "K": K, "a": a, "Y": Y, "S": S, "theta1": thetas[0], "regime": reg})

                # H1a / H1b: bypass projection
                if has_bypass:
                    tYa = proj_h1a(a, Y)
                    if tYa is not None:
                        Sp = ck.float_score_aY(a, tYa, K, n_grid=48)
                        if Sp >= 0.0:
                            diff = S - Sp
                            record(f"H1a_k{k}_global", diff, {"k": k, "K": K, "a": a, "Y": Y, "Yp": tYa, "S": S, "Sp": Sp, "regime": reg})
                            if S >= 1.0:
                                record(f"H1a_k{k}_Sge1", diff, {"k": k, "K": K, "a": a, "Y": Y, "Yp": tYa, "S": S, "Sp": Sp, "regime": reg})
                            elif e_idx == 0 and S >= 0.99:
                                record(f"H1a_k{k}_Kd099", diff, {"k": k, "K": K, "a": a, "Y": Y, "Yp": tYa, "S": S, "Sp": Sp, "regime": reg})
                    tYb = proj_h1b(a, Y)
                    if tYb is not None:
                        Sp = ck.float_score_aY(a, tYb, K, n_grid=48)
                        if Sp >= 0.0:
                            diff = S - Sp
                            record(f"H1b_k{k}_global", diff, {"k": k, "K": K, "a": a, "Y": Y, "Yp": tYb, "S": S, "Sp": Sp, "regime": reg})
                            if S >= 1.0:
                                record(f"H1b_k{k}_Sge1", diff, {"k": k, "K": K, "a": a, "Y": Y, "Yp": tYb, "S": S, "Sp": Sp, "regime": reg})
                    # H5b: cost-fixed upper-envelope CDF projection
                    res_5b = proj_h5b_cost_fixed_cdf(seller[5], seller[6])
                    if res_5b is not None:
                        ta, tY5 = res_5b
                        Sp = ck.float_score_aY(ta, tY5, K, n_grid=48)
                        if Sp >= 0.0:
                            diff = S - Sp
                            record(f"H5b_k{k}_global", diff, {"k": k, "K": K, "a": a, "Y": Y, "ap": ta, "Yp": tY5, "S": S, "Sp": Sp, "regime": reg})
                            if S >= 1.0:
                                record(f"H5b_k{k}_Sge1", diff, {"k": k, "K": K, "a": a, "Y": Y, "ap": ta, "Yp": tY5, "S": S, "Sp": Sp, "regime": reg})

                # H2a / H2b / H2c: ordered diagonal projections
                if is_ordered and any(Y[i] > Y[i + 1] + 1e-10 for i in range(m - 1)):
                    # H2a: Y1
                    Sp_a = ck.float_score_aY(a, [Y[0]] * m, K, n_grid=48)
                    if Sp_a >= 0.0:
                        record(f"H2a_k{k}_global", S - Sp_a, {"k": k, "K": K, "a": a, "Y": Y, "Yp": [Y[0]] * m, "S": S, "Sp": Sp_a})
                        if S >= 1.0:
                            record(f"H2a_k{k}_Sge1", S - Sp_a, {"k": k, "K": K, "a": a, "Y": Y, "Yp": [Y[0]] * m, "S": S, "Sp": Sp_a})
                    # H2b: Y_{k-1}
                    Sp_b = ck.float_score_aY(a, [Y[-1]] * m, K, n_grid=48)
                    if Sp_b >= 0.0:
                        record(f"H2b_k{k}_global", S - Sp_b, {"k": k, "K": K, "a": a, "Y": Y, "Yp": [Y[-1]] * m, "S": S, "Sp": Sp_b})
                        if S >= 1.0:
                            record(f"H2b_k{k}_Sge1", S - Sp_b, {"k": k, "K": K, "a": a, "Y": Y, "Yp": [Y[-1]] * m, "S": S, "Sp": Sp_b})
                    # H2c: mean-preserving diagonal
                    ybar = sum(ai * yi for ai, yi in zip(a, Y)) / sum(a)
                    Sp_c = ck.float_score_aY(a, [ybar] * m, K, n_grid=48)
                    if Sp_c >= 0.0:
                        record(f"H2c_k{k}_global", S - Sp_c, {"k": k, "K": K, "a": a, "Y": Y, "Yp": [ybar] * m, "S": S, "Sp": Sp_c})
                        if S >= 1.0:
                            record(f"H2c_k{k}_Sge1", S - Sp_c, {"k": k, "K": K, "a": a, "Y": Y, "Yp": [ybar] * m, "S": S, "Sp": Sp_c})

                    # H2d: check only if S beats max(Sp_a, Sp_b, Sp_c) - 0.005 (to save time)
                    if S >= max(Sp_a, Sp_b, Sp_c) - 0.005 or (S >= 1.0 and e_idx >= 1):
                        S_sup, y_sup = sup_diag_score(a, K, allow_above_1=False, n_grid=40)
                        record(f"H2d_ord_k{k}_global", S - S_sup, {"k": k, "K": K, "a": a, "Y": Y, "y_sup": y_sup, "S": S, "Sp": S_sup})
                        if S >= 1.0:
                            record(f"H2d_ord_k{k}_Sge1", S - S_sup, {"k": k, "K": K, "a": a, "Y": Y, "y_sup": y_sup, "S": S, "Sp": S_sup})

                    # H3a / H3b / H3c local finite differences on strict drops
                    if S >= 0.99 or s_idx < 120:
                        h = 1e-5
                        for j in range(1, m):
                            if Y[j - 1] - Y[j] <= 1e-4:
                                continue
                            # H3a: mean-preserving squeeze dY_{j-1} = -h/a_{j-1}, dY_j = +h/a_j
                            step = min(h, 0.1 * (Y[j - 1] - Y[j]) / (1.0 / a[j - 1] + 1.0 / a[j]))
                            Y_sq = list(Y)
                            Y_sq[j - 1] -= step / a[j - 1]
                            Y_sq[j] += step / a[j]
                            S_sq = ck.float_score_aY(a, Y_sq, K, n_grid=48)
                            if S_sq >= 0.0:
                                deriv_sq = (S - S_sq) / step  # > 0 means squeeze DECREASES S!
                                record(f"H3a_k{k}_global", deriv_sq, {"k": k, "K": K, "j": j, "a": a, "Y": Y, "Y_new": Y_sq, "S": S, "S_new": S_sq})
                                if S >= 1.0:
                                    record(f"H3a_k{k}_Sge1", deriv_sq, {"k": k, "K": K, "j": j, "a": a, "Y": Y, "Y_new": Y_sq, "S": S, "S_new": S_sq})
                            # H3b-down: move Y_{j-1} down alone
                            step_d = min(1e-5, 0.1 * (Y[j - 1] - Y[j]))
                            Y_dn = list(Y)
                            Y_dn[j - 1] -= step_d
                            S_dn = ck.float_score_aY(a, Y_dn, K, n_grid=48)
                            if S_dn >= 0.0:
                                deriv_dn = (S - S_dn) / step_d
                                record(f"H3b_dn_k{k}_global", deriv_dn, {"k": k, "K": K, "j": j, "a": a, "Y": Y, "Y_new": Y_dn, "S": S, "S_new": S_dn})
                                if S >= 1.0:
                                    record(f"H3b_dn_k{k}_Sge1", deriv_dn, {"k": k, "K": K, "j": j, "a": a, "Y": Y, "Y_new": Y_dn, "S": S, "S_new": S_dn})
                            # H3b-up: move Y_j up alone
                            Y_up = list(Y)
                            Y_up[j] += step_d
                            S_up = ck.float_score_aY(a, Y_up, K, n_grid=48)
                            if S_up >= 0.0:
                                deriv_up = (S - S_up) / step_d
                                record(f"H3b_up_k{k}_global", deriv_up, {"k": k, "K": K, "j": j, "a": a, "Y": Y, "Y_new": Y_up, "S": S, "S_new": S_up})
                                if S >= 1.0:
                                    record(f"H3b_up_k{k}_Sge1", deriv_up, {"k": k, "K": K, "j": j, "a": a, "Y": Y, "Y_new": Y_up, "S": S, "S_new": S_up})

        print(f"  k={k}: hits(S>=0.99 @ K_D)={hits_ge_099_Kd}, hits(S>=1 @ K_D+eps)={hits_ge_1}")

    # ------------------------------------------------------------------
    # PART 2: Targeted adversarial optimization against H1, H2d, H3c, H4, H5a
    # ------------------------------------------------------------------
    print("\n=== PART 2: Targeted adversarial optimization ===")

    # 2A. Attack H1a specifically (try to make S(a, Y; K) - S(a, tilde_Y; K) > 0 with S >= 1!)
    print("  [2A] Attacking H1a (bypass projection) on S >= 1 (K_D < K < K_D^(k-1))...")
    for k in (4, 5, 6, 7, 8):
        m = k - 1
        Kd = K_D[k]
        K_hi = Kd + 0.85 * (K_D[k - 1] - Kd)
        a_seed = list(benches[k]["a_float"])
        s_seed = benches[k]["s_float"]

        def neg_gap_h1a(z):
            a = [1.0 / (1.0 + math.exp(-np.clip(z[i], -12, 12))) for i in range(m)]
            # Let Y vary freely via positive exp-ratio around (1-s)
            Y = [math.exp(np.clip(z[m + i], -4, 0.5)) for i in range(m)]
            seller = ck.float_seller_from_aY(a, Y)
            if seller is None:
                return 10.0
            tY = proj_h1a(a, Y)
            if tY is None:
                return 10.0
            S = ck.FloatCanonicalEnv(seller, K_hi, n_grid=40).score()[0]
            if S < 1.0:
                return 5.0 * (1.0 - S)
            Sp = ck.float_score_aY(a, tY, K_hi, n_grid=40)
            if Sp < 0.0:
                return 10.0
            return -(S - Sp)

        best_val = 10.0
        best_res = None
        for trial in range(10):
            # Create a bypassed initial point near staircase!
            a0 = np.array(a_seed) * np.exp(rng.normal(0, 0.2, size=m))
            a0 = np.clip(a0, 0.005, 0.5)
            Y0 = np.array([1.0 - s_seed] * m)
            idx_b = int(rng.integers(0, m - 1))
            Y0[idx_b] *= float(rng.uniform(0.75, 0.98))
            z0 = np.concatenate([np.log(a0 / (1 - a0)), np.log(Y0)])
            res = minimize(neg_gap_h1a, z0, method="Nelder-Mead", options={"maxiter": 600, "xatol": 1e-6})
            if res.fun < best_val:
                best_val = res.fun
                best_res = res
        if best_res is not None and best_val < 0.0:
            z = best_res.x
            a = [1.0 / (1.0 + math.exp(-np.clip(z[i], -12, 12))) for i in range(m)]
            Y = [math.exp(np.clip(z[m + i], -4, 0.5)) for i in range(m)]
            tY = proj_h1a(a, Y)
            S = ck.float_score_aY(a, Y, K_hi, n_grid=96)
            Sp = ck.float_score_aY(a, tY, K_hi, n_grid=96)
            print(f"    k={k} K={K_hi:.6f}: H1a BROKEN ON S>=1! S={S:.8f} Sp={Sp:.8f} diff={S-Sp:+.8e}")
            record(f"H1a_k{k}_Sge1_opt", S - Sp, {"k": k, "K": K_hi, "a": a, "Y": Y, "Yp": tY, "S": S, "Sp": Sp})
        else:
            print(f"    k={k} K={K_hi:.6f}: H1a survived S>=1 attack (best neg_gap={best_val:+.6e})")

    # 2B. Attack H2d (and thereby H3c!) on S >= 1 inside K_D^(k) < K < K_D^(k-1)
    print("  [2B] Attacking H2d (optimal-switch diagonal domination) on S >= 1 (both ordered and unrestricted)...")
    for k in (4, 5, 6, 7, 8):
        m = k - 1
        Kd = K_D[k]
        K_list_attack = [Kd + 0.05 * (K_D[k - 1] - Kd), Kd + 0.4 * (K_D[k - 1] - Kd), Kd + 0.85 * (K_D[k - 1] - Kd)]
        a_seed = list(benches[k]["a_float"])
        s_seed = benches[k]["s_float"]
        for K_att in K_list_attack:
            best_diff = -1.0
            best_info = None
            for trial in range(8):
                # Fix a near staircase (or slightly distorted), optimize ordered Y = (1-s, R_1, ..., R_{m-2})!
                a_t = np.clip(np.array(a_seed) * np.exp(rng.normal(0, 0.35 if trial > 0 else 0.0, size=m)), 0.005, 0.45).tolist()
                if trial == 3:
                    # Try skewed small a_1, big a_last
                    a_t[0] *= 0.25
                    a_t[-1] = min(0.45, a_t[-1] * 2.2)
                elif trial == 4:
                    # Try big a_1, small a_last
                    a_t[0] = min(0.45, a_t[0] * 2.5)
                    a_t[-1] *= 0.3
                elif trial == 5:
                    # Uniform larger hazards
                    a_t = [float(rng.uniform(0.08, 0.35)) for _ in range(m)]

                S_diag, y_diag = sup_diag_score(a_t, K_att, allow_above_1=False, n_grid=40)

                def neg_S_ord(z):
                    s = 1.0 / (1.0 + math.exp(-np.clip(z[0], -10, 10)))
                    Y = [1.0 - s]
                    for r_idx in range(m - 1):
                        r = 1.0 / (1.0 + math.exp(-np.clip(z[1 + r_idx], -10, 10)))
                        Y.append(Y[-1] * r)
                    val = ck.float_score_aY(a_t, Y, K_att, n_grid=40)
                    return -val if val >= 0 else 10.0

                # Start from off-diagonal perturbations of (1 - y_diag)
                s0 = np.clip(1.0 - y_diag, 0.01, 0.5)
                R0 = np.clip(1.0 - rng.exponential(0.08, size=m - 1), 0.35, 0.99)
                z0 = np.concatenate([[math.log(s0 / (1 - s0))], np.log(R0 / (1 - R0))])
                res = minimize(neg_S_ord, z0, method="Nelder-Mead", options={"maxiter": 400, "xatol": 1e-6})
                S_ord = -float(res.fun)
                if S_ord > S_diag + 1e-6 and S_ord >= 1.0:
                    s_opt = 1.0 / (1.0 + math.exp(-np.clip(res.x[0], -10, 10)))
                    Y_opt = [1.0 - s_opt]
                    for r_idx in range(m - 1):
                        r = 1.0 / (1.0 + math.exp(-np.clip(res.x[1 + r_idx], -10, 10)))
                        Y_opt.append(Y_opt[-1] * r)
                    diff = S_ord - S_diag
                    if diff > best_diff:
                        best_diff = diff
                        best_info = (a_t, Y_opt, S_ord, S_diag, y_diag)
            if best_info is not None:
                a_t, Y_opt, S_ord, S_diag, y_diag = best_info
                print(f"    k={k} K={K_att:.6f}: H2d BROKEN (ordered, S>=1)! S={S_ord:.8f} sup_diag={S_diag:.8f} diff={S_ord-S_diag:+.6e}")
                record(f"H2d_ord_k{k}_Sge1_opt", S_ord - S_diag, {"k": k, "K": K_att, "a": a_t, "Y": Y_opt, "y_sup": y_diag, "S": S_ord, "Sp": S_diag})
            else:
                # Also report best S_ord - S_diag without requiring S >= 1 for this K
                pass

    # Also test H2d globally (allow any K, any a, specifically trying to break H2d even at K = K_D^(k) with S < 1!)
    print("  [2C] Attacking H2d globally (any S, any a, at K = K_D^(k))...")
    for k in (3, 4, 5, 6, 7, 8):
        m = k - 1
        Kd = K_D[k]
        best_diff = -1.0
        best_info = None
        for trial in range(15):
            # Skewed hazards often break diagonal domination at small S!
            if trial < 5:
                a_t = [float(rng.uniform(0.02, 0.45)) for _ in range(m)]
            elif trial < 10:
                a_t = [0.02 + 0.4 * (i / max(1, m - 1)) for i in range(m)]
                a_t = [float(np.clip(x * np.exp(rng.normal(0, 0.4)), 0.005, 0.6)) for x in a_t]
            else:
                a_t = [0.45 - 0.4 * (i / max(1, m - 1)) for i in range(m)]
                a_t = [float(np.clip(x * np.exp(rng.normal(0, 0.4)), 0.005, 0.6)) for x in a_t]
            S_diag, y_diag = sup_diag_score(a_t, Kd, allow_above_1=False, n_grid=40)

            def neg_S_ord(z):
                s = 1.0 / (1.0 + math.exp(-np.clip(z[0], -10, 10)))
                Y = [1.0 - s]
                for r_idx in range(m - 1):
                    r = 1.0 / (1.0 + math.exp(-np.clip(z[1 + r_idx], -10, 10)))
                    Y.append(Y[-1] * r)
                val = ck.float_score_aY(a_t, Y, Kd, n_grid=40)
                return -val if val >= 0 else 10.0

            s0 = np.clip(1.0 - y_diag, 0.01, 0.5)
            R0 = np.clip(1.0 - rng.exponential(0.15, size=m - 1), 0.2, 0.99)
            z0 = np.concatenate([[math.log(s0 / (1 - s0))], np.log(R0 / (1 - R0))])
            res = minimize(neg_S_ord, z0, method="Nelder-Mead", options={"maxiter": 400, "xatol": 1e-6})
            S_ord = -float(res.fun)
            if S_ord > S_diag + 1e-6:
                s_opt = 1.0 / (1.0 + math.exp(-np.clip(res.x[0], -10, 10)))
                Y_opt = [1.0 - s_opt]
                for r_idx in range(m - 1):
                    r = 1.0 / (1.0 + math.exp(-np.clip(res.x[1 + r_idx], -10, 10)))
                    Y_opt.append(Y_opt[-1] * r)
                diff = S_ord - S_diag
                if diff > best_diff:
                    best_diff = diff
                    best_info = (a_t, Y_opt, S_ord, S_diag, y_diag)
        if best_info is not None:
            a_t, Y_opt, S_ord, S_diag, y_diag = best_info
            print(f"    k={k} K=K_D: H2d BROKEN GLOBALLY! S={S_ord:.8f} sup_diag={S_diag:.8f} diff={S_ord-S_diag:+.6e}")
            record(f"H2d_ord_k{k}_global_opt", S_ord - S_diag, {"k": k, "K": Kd, "a": a_t, "Y": Y_opt, "y_sup": y_diag, "S": S_ord, "Sp": S_diag})
        else:
            print(f"    k={k} K=K_D: H2d global survived 15 trials")

    # 2D. Attack H2d with HUGE K (just to see if fixed-a H2d fails even at extreme K, e.g. K=20)
    print("  [2D] Attacking H2d at K = K_D^(k) + 0.05..2.0 (testing whether S>=1 off-diag maximizers exist for ANY K)...")
    for k in (4, 5, 6, 7, 8):
        m = k - 1
        Kd = K_D[k]
        a_seed = list(benches[k]["a_float"])
        for K_att in (Kd + 0.5, Kd + 2.0, Kd + 8.0):
            found = False
            for trial in range(6):
                a_t = [float(np.clip(x * np.exp(rng.normal(0, 0.5)), 0.005, 0.55)) for x in a_seed]
                S_diag, y_diag = sup_diag_score(a_t, K_att, allow_above_1=False, n_grid=32)

                def neg_S_ord(z):
                    s = 1.0 / (1.0 + math.exp(-np.clip(z[0], -10, 10)))
                    Y = [1.0 - s]
                    for r_idx in range(m - 1):
                        r = 1.0 / (1.0 + math.exp(-np.clip(z[1 + r_idx], -10, 10)))
                        Y.append(Y[-1] * r)
                    val = ck.float_score_aY(a_t, Y, K_att, n_grid=32)
                    return -val if val >= 0 else 10.0

                s0 = np.clip(1.0 - y_diag, 0.01, 0.5)
                R0 = np.clip(1.0 - rng.exponential(0.15, size=m - 1), 0.25, 0.99)
                z0 = np.concatenate([[math.log(s0 / (1 - s0))], np.log(R0 / (1 - R0))])
                res = minimize(neg_S_ord, z0, method="Nelder-Mead", options={"maxiter": 300})
                S_ord = -float(res.fun)
                if S_ord > S_diag + 1e-4:
                    s_opt = 1.0 / (1.0 + math.exp(-np.clip(res.x[0], -10, 10)))
                    Y_opt = [1.0 - s_opt]
                    for r_idx in range(m - 1):
                        r = 1.0 / (1.0 + math.exp(-np.clip(res.x[1 + r_idx], -10, 10)))
                        Y_opt.append(Y_opt[-1] * r)
                    print(f"    k={k} K={K_att:.3f}: H2d BROKEN (large K)! S={S_ord:.6f} sup_diag={S_diag:.6f} diff={S_ord-S_diag:+.6e}")
                    record(f"H2d_ord_k{k}_largeK", S_ord - S_diag, {"k": k, "K": K_att, "a": a_t, "Y": Y_opt, "y_sup": y_diag, "S": S_ord, "Sp": S_diag})
                    found = True
                    break

    # 2E. Attack H3a / H3b / H3c specifically near staircase with S >= 1 at K = K_D^(k) + eps
    print("  [2E] Testing H3 (local drop moves & dS/dR_1 sign) near staircase at S >= 1...")
    for k in (4, 5, 6, 7, 8):
        m = k - 1
        Kd = K_D[k]
        K_att = Kd + 0.05 * (K_D[k - 1] - Kd)
        a_seed = list(benches[k]["a_float"])
        s_seed = benches[k]["s_float"]
        # Scan s slightly below s_seed (where dS/dR_1 is famously negative!) and small R_m drops
        neg_dR1_count = 0
        neg_dR_other = 0
        neg_sq_count = 0
        for s_off in (-0.03, -0.02, -0.01, -0.005, 0.0, 0.01, 0.02):
            s = s_seed + s_off
            if not (0.005 < s < 0.5):
                continue
            for drop_m in range(m - 1):
                for drop in (0.002, 0.01, 0.03, 0.06, 0.10):
                    Y = [1.0 - s] * m
                    for i in range(drop_m + 1, m):
                        Y[i] = (1.0 - s) * (1.0 - drop)
                    S = ck.float_score_aY(a_seed, Y, K_att, n_grid=64)
                    if S < 1.0:
                        continue
                    # Finite diff in R_{drop_m}
                    eps = 1e-5
                    Y2 = list(Y)
                    for i in range(drop_m + 1, m):
                        Y2[i] = Y[i] * (1.0 - drop + eps) / (1.0 - drop)
                    S2 = ck.float_score_aY(a_seed, Y2, K_att, n_grid=64)
                    dR = (S2 - S) / eps
                    if dR < 0:
                        if drop_m == 0:
                            neg_dR1_count += 1
                            record(f"H3_neg_dR1_k{k}", -dR, {"k": k, "K": K_att, "a": a_seed, "Y": Y, "S": S, "dR1": dR})
                        else:
                            neg_dR_other += 1
                            record(f"H3_neg_dR_other_k{k}", -dR, {"k": k, "K": K_att, "j": drop_m + 1, "a": a_seed, "Y": Y, "S": S, "dR": dR})
                    # Mean-preserving squeeze at j = drop_m + 1
                    j = drop_m + 1
                    step = min(1e-5, 0.1 * (Y[j - 1] - Y[j]) / (1.0 / a_seed[j - 1] + 1.0 / a_seed[j]))
                    Y_sq = list(Y)
                    Y_sq[j - 1] -= step / a_seed[j - 1]
                    Y_sq[j] += step / a_seed[j]
                    S_sq = ck.float_score_aY(a_seed, Y_sq, K_att, n_grid=64)
                    dsq = (S_sq - S) / step
                    if dsq < 0:
                        neg_sq_count += 1
                        record(f"H3a_k{k}_Sge1_opt", -dsq, {"k": k, "K": K_att, "j": j, "a": a_seed, "Y": Y, "Y_new": Y_sq, "S": S, "S_new": S_sq})
                    # Single moves Y_{j-1} down and Y_j up
                    sd = min(1e-5, 0.1 * (Y[j - 1] - Y[j]))
                    Y_dn = list(Y)
                    Y_dn[j - 1] -= sd
                    S_dn = ck.float_score_aY(a_seed, Y_dn, K_att, n_grid=64)
                    if S_dn < S:
                        record(f"H3b_dn_k{k}_Sge1_opt", (S - S_dn) / sd, {"k": k, "K": K_att, "j": j, "a": a_seed, "Y": Y, "Y_new": Y_dn, "S": S, "S_new": S_dn})
                    Y_up = list(Y)
                    Y_up[j] += sd
                    S_up = ck.float_score_aY(a_seed, Y_up, K_att, n_grid=64)
                    if S_up < S:
                        record(f"H3b_up_k{k}_Sge1_opt", (S - S_up) / sd, {"k": k, "K": K_att, "j": j, "a": a_seed, "Y": Y, "Y_new": Y_up, "S": S, "S_new": S_up})
        print(f"    k={k}: neg_dR1={neg_dR1_count}, neg_dR_other={neg_dR_other}, neg_mean_pres_squeeze={neg_sq_count}")

    # 2F. Attack H4 (Global Unrestricted Staircase Conjecture gamma_k = tau_D^(k))
    print("  [2F] Attacking H4 (Global search for S(a, Y; K_D^(k)) > 1 across k=3..8)...")
    for k in (3, 4, 5, 6, 7, 8):
        m = k - 1
        Kd = K_D[k]
        a_seed = list(benches[k]["a_float"])
        s_seed = benches[k]["s_float"]
        best_S = -1.0
        best_pt = None

        def neg_S_free(z):
            a = [1.0 / (1.0 + math.exp(-np.clip(z[i], -12, 12))) for i in range(m)]
            Y = [math.exp(np.clip(z[m + i], -5, 1.0)) for i in range(m)]
            val = ck.float_score_aY(a, Y, Kd, n_grid=40)
            return -val if val >= 0 else 10.0

        def neg_S_ord_free(z):
            a = [1.0 / (1.0 + math.exp(-np.clip(z[i], -12, 12))) for i in range(m)]
            s = 1.0 / (1.0 + math.exp(-np.clip(z[m], -12, 12)))
            Y = [1.0 - s]
            for r_idx in range(m - 1):
                r = 1.0 / (1.0 + math.exp(-np.clip(z[m + 1 + r_idx], -12, 12)))
                Y.append(Y[-1] * r)
            val = ck.float_score_aY(a, Y, Kd, n_grid=40)
            return -val if val >= 0 else 10.0

        # Multiple diverse starts: staircase + perturbed + bypass + dense-cluster + skewed + random
        n_restarts = 16 if k <= 6 else 12
        for trial in range(n_restarts):
            if trial < 4:
                # Unrestricted bypass perturbations around staircase
                a0 = np.clip(np.array(a_seed) * np.exp(rng.normal(0, 0.3, size=m)), 0.002, 0.6)
                Y0 = np.array([1.0 - s_seed] * m) * np.exp(rng.normal(0, 0.12, size=m))
                z0 = np.concatenate([np.log(a0 / (1 - a0)), np.log(Y0)])
                res = minimize(neg_S_free, z0, method="Nelder-Mead", options={"maxiter": 600, "xatol": 1e-7})
                S_cand = -float(res.fun)
                if S_cand > best_S:
                    z = res.x
                    a = [1.0 / (1.0 + math.exp(-np.clip(z[i], -12, 12))) for i in range(m)]
                    Y = [math.exp(np.clip(z[m + i], -5, 1.0)) for i in range(m)]
                    best_S = S_cand
                    best_pt = (a, Y, f"free_near_stair_{trial}")
            elif trial < 8:
                # Ordered off-diagonal perturbations
                a0 = np.clip(np.array(a_seed) * np.exp(rng.normal(0, 0.4, size=m)), 0.002, 0.6)
                s0 = float(np.clip(s_seed * np.exp(rng.normal(0, 0.5)), 0.005, 0.4))
                R0 = np.clip(1.0 - rng.exponential(0.1, size=m - 1), 0.3, 0.999)
                z0 = np.concatenate([np.log(a0 / (1 - a0)), [math.log(s0 / (1 - s0))], np.log(R0 / (1 - R0))])
                res = minimize(neg_S_ord_free, z0, method="Nelder-Mead", options={"maxiter": 700, "xatol": 1e-7})
                S_cand = -float(res.fun)
                if S_cand > best_S:
                    z = res.x
                    a = [1.0 / (1.0 + math.exp(-np.clip(z[i], -12, 12))) for i in range(m)]
                    s = 1.0 / (1.0 + math.exp(-np.clip(z[m], -12, 12)))
                    Y = [1.0 - s]
                    for r_idx in range(m - 1):
                        r = 1.0 / (1.0 + math.exp(-np.clip(z[m + 1 + r_idx], -12, 12)))
                        Y.append(Y[-1] * r)
                    best_S = S_cand
                    best_pt = (a, Y, f"ord_free_{trial}")
            else:
                # Wild random bypass / inactive / dense-cluster starts
                reg = ["wild_bypass", "tiny_a1_inactive", "large_drop_single", "uniform_ordered"][trial % 4]
                pt = sample_random_feasible(k, rng, reg)
                if pt is None:
                    continue
                a0, Y0 = pt
                z0 = np.concatenate([np.log(np.clip(a0, 1e-4, 1 - 1e-4) / (1 - np.clip(a0, 1e-4, 1 - 1e-4))), np.log(np.clip(Y0, 1e-4, 10))])
                res = minimize(neg_S_free, z0, method="Powell", options={"maxiter": 80, "ftol": 1e-7})
                S_cand = -float(res.fun)
                if S_cand > best_S:
                    z = res.x
                    a = [1.0 / (1.0 + math.exp(-np.clip(z[i], -12, 12))) for i in range(m)]
                    Y = [math.exp(np.clip(z[m + i], -5, 1.0)) for i in range(m)]
                    best_S = S_cand
                    best_pt = (a, Y, f"wild_{reg}_{trial}")

        # Re-evaluate best with dense grid!
        if best_pt is not None:
            a, Y, tag = best_pt
            S_dense = ck.float_score_aY(a, Y, Kd, n_grid=200)
            print(f"    k={k}: H4 best S(K_D) = {S_dense:.12f} (from {tag}, diff={S_dense - 1.0:+.3e})")
            record(f"H4_opt_k{k}", S_dense, {"k": k, "K": Kd, "a": a, "Y": Y, "S": S_dense, "tag": tag})

    # 2G. Attack H5a (inactive initial positive cost with S >= 1 at K in (K_D^(k), K_D^(k-1)))
    print("  [2G] Attacking H5a (inactive first cost n_K(theta_1(1))=0 with S>=1, K < K_D^(k-1))...")
    for k in (4, 5, 6, 7, 8):
        m = k - 1
        Kd = K_D[k]
        K_hi = Kd + 0.90 * (K_D[k - 1] - Kd)
        a_seed = list(benches[k]["a_float"])

        def neg_S_inact(z):
            a = [1.0 / (1.0 + math.exp(-np.clip(z[i], -12, 12))) for i in range(m)]
            s = 1.0 / (1.0 + math.exp(-np.clip(z[m], -12, 12)))
            Y = [1.0 - s]
            for r_idx in range(m - 1):
                r = 1.0 / (1.0 + math.exp(-np.clip(z[m + 1 + r_idx], -12, 12)))
                Y.append(Y[-1] * r)
            seller = ck.float_seller_from_aY(a, Y)
            if seller is None:
                return 10.0
            # Require n_K(theta_1(1)) == 0, i.e., K * s <= d!
            d = seller[10]
            if K_hi * s > d:
                return 10.0 + 50.0 * (K_hi * s - d)
            env = ck.FloatCanonicalEnv(seller, K_hi, n_grid=40)
            S, nvals, _ = env.score()
            return -S

        best_S_inact = -1.0
        best_inact_pt = None
        for trial in range(10):
            # Make a_1 tiny and s small so K*s <= d!
            a0 = np.clip(np.array(a_seed) * np.exp(rng.normal(0, 0.25, size=m)), 0.001, 0.5)
            if trial % 2 == 0:
                a0[0] = float(rng.uniform(0.001, 0.03))
            s0 = float(rng.uniform(0.01, 0.07))
            R0 = np.clip(1.0 - rng.exponential(0.02, size=m - 1), 0.7, 0.999)
            z0 = np.concatenate([np.log(a0 / (1 - a0)), [math.log(s0 / (1 - s0))], np.log(R0 / (1 - R0))])
            res = minimize(neg_S_inact, z0, method="Nelder-Mead", options={"maxiter": 500})
            if res.fun < 0.0 and -res.fun > best_S_inact:
                z = res.x
                a = [1.0 / (1.0 + math.exp(-np.clip(z[i], -12, 12))) for i in range(m)]
                s = 1.0 / (1.0 + math.exp(-np.clip(z[m], -12, 12)))
                Y = [1.0 - s]
                for r_idx in range(m - 1):
                    r = 1.0 / (1.0 + math.exp(-np.clip(z[m + 1 + r_idx], -12, 12)))
                    Y.append(Y[-1] * r)
                best_S_inact = -float(res.fun)
                best_inact_pt = (a, Y, K_hi)
        if best_inact_pt is not None:
            a, Y, Kh = best_inact_pt
            S_d = ck.float_score_aY(a, Y, Kh, n_grid=128)
            print(f"    k={k} K={Kh:.6f}: H5a best inactive S = {S_d:.8f}")
            record(f"H5a_inactive_k{k}_opt", S_d, {"k": k, "K": Kh, "a": a, "Y": Y, "S": S_d})

    # ------------------------------------------------------------------
    # PART 3: Exact fractions.Fraction verification of ALL counterexamples!
    # ------------------------------------------------------------------
    print("\n=== PART 3: Pure fractions.Fraction verification (ZERO floats) ===")

    # Helper to verify best entry matching a prefix & condition
    def try_verify_pair(label: str, key: str, mode: str, require_s1_ge_1: bool = False, denom: int = 10**6):
        rec = results.get(key)
        if rec is None or rec["score"] <= 1e-8:
            print(f"  {label}: NO violation found in float (best={rec['score'] if rec else None})")
            return
        a_f = rec["a"]
        Y1_f = rec["Y"]
        Y2_f = rec.get("Yp", rec.get("Y_new"))
        if mode == "h2d" and Y2_f is None:
            Y2_f = [rec["y_sup"]] * len(a_f)
        a2_f = rec.get("ap", None)
        v = verify_exact_pair(
            a_f, Y1_f, Y2_f, rec["K"], a2_f=a2_f,
            denom=denom, K_denom=10**6, tol_exp=9, max_splits=500,
            mode=mode, require_s1_ge_1=require_s1_ge_1,
        )
        if v is not None:
            # For H2d, we ALSO verify sup over diagonal in exact Fraction? No, check the diagonal grid + warn!
            if mode == "h2d":
                v["note"] = "Y_proj is float argmax of sup_diag; exact verifies S(a,Y) > S(a,Y_proj). Re-check exact sup separately."
            ce_exact[label] = v
            print(
                f"  {label}: EXACT VERIFIED! k={v['k']} K={v['K_float']:.6f} "
                f"S_orig=[{v['S_orig_float']:.8f}] > S_proj=[{v['S_proj_float']:.8f}] "
                f"gap>={v['gap_lo_float']:.6e} zero_width={v['exact_zero_width']}"
            )
        else:
            print(f"  {label}: float candidate ({rec['score']:.6e}) did not survive exact rounding check (key={key})")

    # Verify representative counterexamples for every hypothesis (both global and S>=1!)
    for label, key, mode, req1 in [
        ("H1a_k4_global", "H1a_k4_global", "h1a", False),
        ("H1a_k5_global", "H1a_k5_global", "h1a", False),
        ("H1a_k8_global", "H1a_k8_global", "h1a", False),
        ("H1a_k4_Sge1", "H1a_k4_Sge1_opt", "h1a", True),
        ("H1a_k5_Sge1", "H1a_k5_Sge1_opt", "h1a", True),
        ("H1a_k6_Sge1", "H1a_k6_Sge1_opt", "h1a", True),
        ("H1a_k7_Sge1", "H1a_k7_Sge1_opt", "h1a", True),
        ("H1a_k8_Sge1", "H1a_k8_Sge1_opt", "h1a", True),
        ("H1a_k4_Sge1_scan", "H1a_k4_Sge1", "h1a", True),
        ("H1a_k5_Sge1_scan", "H1a_k5_Sge1", "h1a", True),
        ("H1a_k6_Sge1_scan", "H1a_k6_Sge1", "h1a", True),
        ("H1b_k4_global", "H1b_k4_global", "h1b", False),
        ("H1b_k4_Sge1", "H1b_k4_Sge1", "h1b", True),
        ("H1b_k5_Sge1", "H1b_k5_Sge1", "h1b", True),
        ("H5b_k4_global", "H5b_k4_global", "h5b", False),
        ("H5b_k4_Sge1", "H5b_k4_Sge1", "h5b", True),
        ("H5b_k5_Sge1", "H5b_k5_Sge1", "h5b", True),
        ("H5b_k6_Sge1", "H5b_k6_Sge1", "h5b", True),
        ("H2a_k3_global", "H2a_k3_global", "h2a", False),
        ("H2a_k4_global", "H2a_k4_global", "h2a", False),
        ("H2a_k4_Sge1", "H2a_k4_Sge1", "h2a", True),
        ("H2a_k5_Sge1", "H2a_k5_Sge1", "h2a", True),
        ("H2a_k8_Sge1", "H2a_k8_Sge1", "h2a", True),
        ("H2b_k3_global", "H2b_k3_global", "h2b", False),
        ("H2b_k4_Sge1", "H2b_k4_Sge1", "h2b", True),
        ("H2b_k5_Sge1", "H2b_k5_Sge1", "h2b", True),
        ("H2b_k8_Sge1", "H2b_k8_Sge1", "h2b", True),
        ("H2c_k3_global", "H2c_k3_global", "h2c", False),
        ("H2c_k4_Sge1", "H2c_k4_Sge1", "h2c", True),
        ("H2c_k5_Sge1", "H2c_k5_Sge1", "h2c", True),
        ("H2c_k8_Sge1", "H2c_k8_Sge1", "h2c", True),
        ("H2d_ord_k4_Sge1", "H2d_ord_k4_Sge1_opt", "h2d", True),
        ("H2d_ord_k5_Sge1", "H2d_ord_k5_Sge1_opt", "h2d", True),
        ("H2d_ord_k6_Sge1", "H2d_ord_k6_Sge1_opt", "h2d", True),
        ("H2d_ord_k7_Sge1", "H2d_ord_k7_Sge1_opt", "h2d", True),
        ("H2d_ord_k8_Sge1", "H2d_ord_k8_Sge1_opt", "h2d", True),
        ("H2d_ord_k3_global", "H2d_ord_k3_global_opt", "h2d", False),
        ("H2d_ord_k4_global", "H2d_ord_k4_global_opt", "h2d", False),
        ("H2d_ord_k5_global", "H2d_ord_k5_global_opt", "h2d", False),
        ("H2d_ord_k6_global", "H2d_ord_k6_global_opt", "h2d", False),
        ("H2d_ord_k7_global", "H2d_ord_k7_global_opt", "h2d", False),
        ("H2d_ord_k8_global", "H2d_ord_k8_global_opt", "h2d", False),
        ("H3a_k4_Sge1", "H3a_k4_Sge1_opt", "score_drop", True),
        ("H3a_k5_Sge1", "H3a_k5_Sge1_opt", "score_drop", True),
        ("H3a_k6_Sge1", "H3a_k6_Sge1_opt", "score_drop", True),
        ("H3a_k7_Sge1", "H3a_k7_Sge1_opt", "score_drop", True),
        ("H3a_k8_Sge1", "H3a_k8_Sge1_opt", "score_drop", True),
        ("H3b_dn_k4_Sge1", "H3b_dn_k4_Sge1_opt", "score_drop", True),
        ("H3b_dn_k6_Sge1", "H3b_dn_k6_Sge1_opt", "score_drop", True),
        ("H3b_up_k4_Sge1", "H3b_up_k4_Sge1_opt", "score_drop", True),
        ("H3b_up_k6_Sge1", "H3b_up_k6_Sge1_opt", "score_drop", True),
        ("H3b_dn_k4_global", "H3b_dn_k4_global", "score_drop", False),
        ("H3b_up_k4_global", "H3b_up_k4_global", "score_drop", False),
    ]:
        if key in results:
            try_verify_pair(label, key, mode, require_s1_ge_1=req1)

    # Check H4 candidates with exact Fraction!
    print("  Checking H4 best candidates in exact Fraction:")
    for k in range(3, 9):
        key = f"H4_opt_k{k}"
        if key in results:
            rec = results[key]
            v = verify_exact_single(rec["a"], rec["Y"], rec["K"], denom=10**8, K_denom=10**8)
            if v is not None:
                print(f"    H4 k={k}: exact S = [{v['S_float']:.12f}] (lo={float(Q(v['S_lo'])):.12f}, hi={float(Q(v['S_hi'])):.12f})")
                if Q(v["S_lo"]) > 1:
                    print(f"    *** CRITICAL: H4 REFUTED AT k={k}!! ***")
                    ce_exact[f"H4_REFUTED_k{k}"] = v

    # Check H5a best inactive candidates
    print("  Checking H5a best inactive candidates in exact Fraction:")
    for k in range(4, 9):
        key = f"H5a_inactive_k{k}_opt"
        if key in results:
            rec = results[key]
            v = verify_exact_single(rec["a"], rec["Y"], rec["K"], denom=10**6, K_denom=10**6)
            if v is not None:
                print(f"    H5a k={k} K={v['K_float']:.6f}: exact S = {v['S_float']:.8f}, term1={v['term1_hi']}")
                if Q(v["S_lo"]) >= 1 and Q(v["term1_hi"]) == 0:
                    ce_exact[f"H5a_inactive_k{k}_Sge1"] = v

    # Save raw summary + verified exact counterexamples
    out_raw = HERE / "scan_summary_raw.json"
    out_raw.write_text(json.dumps(results, indent=2) + "\n")
    out_ce = HERE / "counterexamples.json"
    out_ce.write_text(json.dumps(ce_exact, indent=2) + "\n")
    print(f"\nDone in {time.time() - t_start:.2f}s. Saved {out_ce} ({len(ce_exact)} exact verified entries) and {out_raw}.")


if __name__ == "__main__":
    main()
