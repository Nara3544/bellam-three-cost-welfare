#!/usr/bin/env python3
"""Optimize staircase upper-bound witnesses for k=3..10, round to exact rationals,
verify in pure fractions.Fraction (including full independent primal reserve audit
over all exact breakpoints and canonical score == 1), and compare to Gamma + C/k + C2/k^2.
"""

from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import canonical_k as ck  # noqa: E402

GAMMA_INF = 0.801503735134186326244385
C1 = 0.140646795491086665
C2 = 0.0466036039512925
K_INF = GAMMA_INF / (1.0 - GAMMA_INF)


def sigmoid(z: np.ndarray) -> np.ndarray:
    return 1.0 / (1.0 + np.exp(-np.clip(z, -30.0, 30.0)))


def logit(p: np.ndarray) -> np.ndarray:
    p = np.clip(p, 1e-12, 1.0 - 1e-12)
    return np.log(p / (1.0 - p))


def optimize_staircase_float(k: int, seed_init: tuple[list[float], float] | None = None, n_restarts: int = 8):
    rng = np.random.default_rng(1000 + k)
    m = k - 1

    def obj(z):
        p = sigmoid(z)
        a = p[:m].tolist()
        s = float(p[m])
        _, _, tau, _ = ck.float_staircase_BK_ratio(a, s)
        return tau

    best_tau = 1.0
    best_p = None
    inits = []
    if seed_init is not None:
        a0, s0 = seed_init
        inits.append(np.array(list(a0) + [s0], dtype=float))
    # Heuristic smooth init inspired by k=7: increasing a_i from ~0.35/k to ~0.72/k, s ~ 0.08
    a_h = [min(0.4, (0.38 + 0.36 * (i / max(1, m - 1)) ** 0.7) / k) for i in range(m)]
    s_h = 0.082 + 0.005 * (k - 7) * (-1 if k > 7 else 1)
    s_h = min(0.15, max(0.05, s_h))
    inits.append(np.array(a_h + [s_h], dtype=float))
    for _ in range(n_restarts):
        a_r = np.clip(np.array(a_h) * np.exp(rng.normal(0, 0.2, size=m)), 1e-4, 0.6)
        s_r = float(np.clip(s_h * np.exp(rng.normal(0, 0.2)), 0.02, 0.3))
        inits.append(np.concatenate([a_r, [s_r]]))

    for idx, p0 in enumerate(inits):
        z0 = logit(p0)
        res = minimize(obj, z0, method="BFGS", options={"gtol": 1e-13, "maxiter": 400})
        if res.fun < best_tau:
            best_tau = float(res.fun)
            best_p = sigmoid(res.x)
        # Polish top start with Nelder-Mead / Powell?
        if idx <= 1:
            res2 = minimize(obj, res.x, method="Nelder-Mead", options={"xatol": 1e-12, "fatol": 1e-15, "maxiter": 4000})
            if res2.fun < best_tau:
                best_tau = float(res2.fun)
                best_p = sigmoid(res2.x)
    # Final BFGS polish on best
    res_f = minimize(obj, logit(best_p), method="BFGS", options={"gtol": 1e-14, "maxiter": 500})
    if res_f.fun < best_tau:
        best_tau = float(res_f.fun)
        best_p = sigmoid(res_f.x)
    return best_p[:m].tolist(), float(best_p[m]), best_tau


def round_clean(val: float, denom: int) -> Q:
    return Q(int(round(val * denom)), denom)


def main():
    print("Optimizing staircase witnesses for k = 3..10...")
    summary = {}
    prev_opt = None
    for k in range(3, 11):
        t0 = time.time()
        seed = None
        if prev_opt is not None:
            pa, ps = prev_opt
            # Simple linear interpolation / extension of hazards to m = k-1
            old_m = len(pa)
            new_m = k - 1
            new_a = []
            for i in range(new_m):
                pos = i * (old_m - 1) / max(1, new_m - 1)
                lo = int(math.floor(pos))
                hi = min(old_m - 1, lo + 1)
                frac = pos - lo
                val = ((1 - frac) * pa[lo] + frac * pa[hi]) * (old_m / new_m)
                new_a.append(val)
            seed = (new_a, ps * 0.96)
        a_opt, s_opt, tau_opt = optimize_staircase_float(k, seed_init=seed, n_restarts=6 if k <= 8 else 3)
        prev_opt = (a_opt, s_opt)
        K_opt = tau_opt / (1.0 - tau_opt)
        asymp2 = GAMMA_INF + C1 / k + C2 / (k * k)
        asymp1 = GAMMA_INF + C1 / k
        dt = time.time() - t0
        print(
            f"k={k:2d}: tau={tau_opt:.16f}  K={K_opt:.12f}  s={s_opt:.10f}  "
            f"tau-(G+C1/k+C2/k^2)={tau_opt - asymp2:+.3e}  (x k^3 = {(tau_opt - asymp2)*k**3:+.5f})  [{dt:.2f}s]"
        )
        print(f"      a = {[round(x, 10) for x in a_opt]}")
        summary[k] = {
            "a_float": a_opt,
            "s_float": s_opt,
            "x_float": 1.0 - s_opt,
            "tau_float": tau_opt,
            "K_float": K_opt,
            "asymp_1": asymp1,
            "asymp_2": asymp2,
            "diff_asymp_2": tau_opt - asymp2,
        }

    # Exact Fraction verification for k = 8, 9, 10 (and also store k=3..7 exact benchmarks!)
    print("\nVerifying exact rational witnesses for k = 8, 9, 10 (pure Fraction + full primal audit)...")
    denom_map = {8: 10**8, 9: 10**7, 10: 10**6}
    exact_records = {}
    for k in (8, 9, 10):
        t0 = time.time()
        denom = denom_map[k]
        a_q = [round_clean(x, denom) for x in summary[k]["a_float"]]
        x_q = round_clean(summary[k]["x_float"], denom)
        s_q = 1 - x_q
        seller = ck.ExactSeller.from_aY(a_q, [x_q] * (k - 1))
        B, L, tau_q, K_q, n_buyers = seller.staircase_stats()
        expected_buyers = 1 + 2 ** (k - 2)
        assert n_buyers == expected_buyers, f"Expected {expected_buyers} buyers, got {n_buyers}"
        t1 = time.time()
        print(f"k={k}: staircase_stats done in {t1-t0:.2f}s (buyers={n_buyers}, tau={float(tau_q):.16f}, K={float(K_q):.12f})")

        # Canonical check
        env = ck.ExactCanonicalEnv(seller, K_q)
        slo, shi, _ = env.score_interval(tol=Q(1, 10**20), max_splits=50)
        assert slo == shi == 1, f"k={k} canonical mismatch: [{slo}, {shi}]"
        t2 = time.time()
        print(f"      canonical exact score == 1 verified in {t2-t1:.2f}s")

        # Full independent primal audit across all exact breakpoints, midpoints, and tail
        if k <= 9:
            tree = seller.staircase_tree()
            pr = ck.audit_primal_exact(seller.c, seller.f, tree)
            assert pr["ratio"] == tau_q and pr["odds"] == K_q
            assert pr["best_R"] == 0
            n_cuts, n_probes = pr["n_cuts"], pr["n_probes"]
            t3 = time.time()
            print(f"      full primal audit PASS in {t3-t2:.2f}s: cuts={n_cuts}, probes={n_probes}, best_R={pr['best_R']}")
        else:
            # Benchmark k=10 primal audit with denom=10**6!
            tree = seller.staircase_tree()
            pr = ck.audit_primal_exact(seller.c, seller.f, tree)
            assert pr["ratio"] == tau_q and pr["odds"] == K_q
            assert pr["best_R"] == 0
            n_cuts, n_probes = pr["n_cuts"], pr["n_probes"]
            t3 = time.time()
            print(f"      full primal audit PASS in {t3-t2:.2f}s: cuts={n_cuts}, probes={n_probes}, best_R={pr['best_R']}")

        # Tight decimal bracket of width 1e-18 (strictly enclosing tau_q and K_q)
        tau_lo_int = int(tau_q * 10**18)
        tau_hi_int = tau_lo_int + 1
        assert Q(tau_lo_int, 10**18) <= tau_q < Q(tau_hi_int, 10**18)
        K_lo_int = int(K_q * 10**16)
        K_hi_int = K_lo_int + 1
        assert Q(K_lo_int, 10**16) <= K_q < Q(K_hi_int, 10**16)

        exact_records[str(k)] = {
            "k": k,
            "denom": denom,
            "a_num": [int(aq * denom) for aq in a_q],
            "x_num": int(x_q * denom),
            "s_num": int(s_q * denom),
            "a_str": [str(aq) for aq in a_q],
            "x_str": str(x_q),
            "s_str": str(s_q),
            "buyer_support_size": n_buyers,
            "expected_1_plus_2pow_k_minus_2": expected_buyers,
            "primal_cuts": n_cuts,
            "primal_probes": n_probes,
            "primal_best_R": str(pr["best_R"]),
            "canonical_score_exact": "1",
            "tau_upper_lo_1e18": f"0.{str(tau_lo_int).zfill(18)}",
            "tau_upper_hi_1e18": f"0.{str(tau_hi_int).zfill(18)}",
            "tau_upper_lo_str": f"{tau_lo_int}/1000000000000000000",
            "tau_upper_hi_str": f"{tau_hi_int}/1000000000000000000",
            "K_upper_lo_str": f"{K_lo_int}/10000000000000000",
            "K_upper_hi_str": f"{K_hi_int}/10000000000000000",
            "tau_upper_float": float(tau_q),
            "K_upper_float": float(K_q),
            "gamma_inf_approx": GAMMA_INF,
            "K_inf_approx": K_INF,
            "asymp_Gamma_plus_C_over_k_plus_C2_over_k2": summary[k]["asymp_2"],
            "tau_minus_asymp2": float(tau_q) - summary[k]["asymp_2"],
            "k3_times_tau_minus_asymp2": (float(tau_q) - summary[k]["asymp_2"]) * (k ** 3),
        }

    # Also save float benchmarks for k=3..7 alongside k=8..10
    out = {
        "constants": {
            "Gamma": GAMMA_INF,
            "C": C1,
            "C2": C2,
            "K_Gamma": K_INF,
        },
        "benchmarks_k3_to_k10_float": {str(k): summary[k] for k in range(3, 11)},
        "exact_verified_witnesses": exact_records,
    }
    out_path = HERE / "witnesses_k8_9_10.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
