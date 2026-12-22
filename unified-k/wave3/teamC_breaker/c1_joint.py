#!/usr/bin/env python3
"""(C1 reassessment) Independent coordinated (a, Y) attack on H4 at k=8,9,10 near strict drops.

Difference from attack_c1_h4_k8_9_10.py (generic NM/Powell/DE on independent (a,Y)):
  * The exact diagonal is a KINK of S: all B_i = q*Y_i are tied, and the adverse-tie
    rule (smallest optimal price) makes theta_i(1) jump discontinuously under any
    unilateral Y perturbation.  One-sided FD derivatives scale like 1/h (jump, not
    gradient), so gradient-following optimizers cannot see the strict-drop cone.
  * This script uses STRUCTURED COORDINATED moves that respect the tie combinatorics:
      (i)   cost-preserving: perturb a, recompute Y = (1-c)/P so all c_i stay fixed;
      (ii)  mean-preserving: perturb (a,Y) subject to dM = 0 (SLSQP equality);
      (iii) step-drop + hazard compensation grids around each drop index j;
      (iv)  SLSQP maximization of S with an explicit strict-drop constraint
            B_{j-1} - B_j >= gap and a coordination equality.
  * Every candidate is checked against the TRUE DIAGONAL BENCHMARK UNCERTAINTY:
    the diagonal Hessian at the C1-refined optimum is positive definite and
    grad_inf ~ 1e-8 gives a local lower bound K_D^true >= K_refined - delta_K
    (delta_K ~ 1e-12).  Attacks are run at K = K_refined and at
    K = K_refined - delta_K (the lowest K consistent with the local bound).
    A candidate with S > 1 at K <= K_refined - delta_K would refute H4
    (numerically); one with S > 1 only inside (K_refined - delta_K, K_refined]
    is inconclusive because the true diagonal infimum may lie below K_refined.

Runs with system python3 + numpy + scipy.  Writes c1_joint_results.json.
Any candidate with S > 1 + 1e-11 is saved for exact Fraction verification.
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
sys.path.insert(0, str(BREAKER_DIR))
import canonical_k as ck  # noqa: E402


# ---------------------------------------------------------------------------
# Float helpers
# ---------------------------------------------------------------------------

def S_of(a: List[float], Y: List[float], K: float, n_grid: int = 256) -> float:
    seller = ck.float_seller_from_aY(list(a), list(Y))
    if seller is None:
        return -1.0
    env = ck.FloatCanonicalEnv(seller, K, n_grid=n_grid)
    return env.score()[0]


def S_detail(a: List[float], Y: List[float], K: float, n_grid: int = 256):
    seller = ck.float_seller_from_aY(list(a), list(Y))
    if seller is None:
        return -1.0, None
    env = ck.FloatCanonicalEnv(seller, K, n_grid=n_grid)
    S, nvals, thetas = env.score()
    return S, {"nvals": nvals, "thetas": thetas, "d": env.d, "q": env.q,
               "c": env.c, "all_mono": env._all_mono}


def costs_from_aY(a: List[float], Y: List[float]) -> Tuple[List[float], List[float]]:
    m = len(a)
    P = [1.0]
    for ai in a:
        P.append(P[-1] * (1.0 - ai))
    c = [0.0] + [1.0 - P[i + 1] * Y[i] for i in range(m)]
    return c, P


def Y_from_ac(a: List[float], c: List[float]) -> Tuple[List[float], List[float]]:
    m = len(a)
    P = [1.0]
    for ai in a:
        P.append(P[-1] * (1.0 - ai))
    Y = [(1.0 - c[i + 1]) / P[i + 1] for i in range(m)]
    return Y, P


def mean_M(a: List[float], Y: List[float]) -> float:
    m = len(a)
    P = [1.0]
    for ai in a:
        P.append(P[-1] * (1.0 - ai))
    q = P[-1]
    return 1.0 - q * (1.0 + sum(ai * yi for ai, yi in zip(a, Y)))


# ---------------------------------------------------------------------------
# Part A: true diagonal benchmark uncertainty
# ---------------------------------------------------------------------------

def benchmark_uncertainty(k: int, info: Dict) -> Dict:
    """Local lower bound on K_D^true via diagonal Hessian + grad_inf, plus fresh re-opt."""
    a_D = np.array(info["a"], dtype=float)
    s_D = float(info["s"])
    K_D = float(info["K"])
    tau_D = float(info["tau"])
    grad_inf = float(info["grad_inf_tau"])
    m = k - 1

    def tau_logit(z: np.ndarray) -> float:
        a = 1.0 / (1.0 + np.exp(-np.clip(z[:-1], -30.0, 30.0)))
        s = 1.0 / (1.0 + np.exp(-np.clip(z[-1], -30.0, 30.0)))
        B, L, tau, K = ck.float_staircase_BK_ratio(list(a), float(s))
        return tau if math.isfinite(tau) else 1.0

    def to_logit(a, s):
        arr = list(a) + [s]
        return np.array([math.log(x / (1.0 - x)) for x in arr], dtype=float)

    z0 = to_logit(a_D, s_D)
    n = len(z0)

    # Central-FD Hessian of tau on the diagonal logit coordinates
    h = 1e-5
    H = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            zpp = z0.copy(); zpp[i] += h; zpp[j] += h
            zmm = z0.copy(); zmm[i] -= h; zmm[j] -= h
            zpm = z0.copy(); zpm[i] += h; zpm[j] -= h
            zmp = z0.copy(); zmp[i] -= h; zmp[j] += h
            H[i, j] = (tau_logit(zpp) - tau_logit(zpm) - tau_logit(zmp) + tau_logit(zmm)) / (4 * h * h)
    eigvals = np.linalg.eigvalsh(H)
    mu = float(eigvals[0])

    # Fresh tight re-optimization (independent convergence check)
    res = minimize(tau_logit, z0, method="Nelder-Mead",
                   options={"xatol": 1e-14, "fatol": 1e-17, "maxiter": 20000, "maxfev": 40000})
    a_new = 1.0 / (1.0 + np.exp(-np.clip(res.x[:-1], -30.0, 30.0)))
    s_new = float(1.0 / (1.0 + np.exp(-np.clip(res.x[-1], -30.0, 30.0))))
    _, _, tau_new, K_new = ck.float_staircase_BK_ratio(list(a_new), s_new)

    out: Dict = {
        "k": k,
        "K_refined": K_D,
        "tau_refined": tau_D,
        "grad_inf": grad_inf,
        "hessian_min_eig": mu,
        "hessian_max_eig": float(eigvals[-1]),
        "hessian_pos_def": bool(mu > 0),
        "fresh_reopt_tau": float(tau_new),
        "fresh_reopt_K": float(K_new),
        "fresh_reopt_dK": float(K_new - K_D),
    }
    if mu > 0:
        gap_tau = grad_inf ** 2 / (2.0 * mu)
        dK_dtau = (1.0 + K_D) ** 2
        gap_K = gap_tau * dK_dtau
        out["local_gap_tau"] = gap_tau
        out["local_gap_K"] = gap_K
        out["K_true_lo_local"] = K_D - gap_K
    return out


# ---------------------------------------------------------------------------
# Part B: coordinated strict-drop attacks
# ---------------------------------------------------------------------------

def attack_coordinated(k: int, info: Dict, unc: Dict, rng: np.random.Generator) -> Dict:
    """Coordinated (a,Y) attack near strict drops, checked against benchmark uncertainty."""
    a_D = list(info["a"])
    s_D = float(info["s"])
    x_D = 1.0 - s_D
    K_D = float(info["K"])
    m = k - 1
    Y_D = [x_D] * m
    c_D, P_D = costs_from_aY(a_D, Y_D)
    M_D = mean_M(a_D, Y_D)

    # Attack K levels: refined benchmark and the local lower bound
    K_lo = unc.get("K_true_lo_local", K_D - 1e-12)
    K_levels = [K_D, K_lo]

    S0 = S_of(a_D, Y_D, K_D)
    best = {"score": S0, "source": "staircase_baseline", "a": a_D, "Y": Y_D, "K": K_D}
    suspicious: List[Dict] = []

    def record(S: float, a: List[float], Y: List[float], K: float, src: str) -> None:
        nonlocal best
        if S <= 0.0:
            return
        # Refine at higher grid for near-best candidates
        if S > best["score"] - 1e-9 or S > 0.9999:
            S_ref = S_of(a, Y, K, n_grid=512)
        else:
            S_ref = S
        if S_ref > best["score"]:
            best = {"score": S_ref, "source": src, "a": [float(v) for v in a],
                    "Y": [float(v) for v in Y], "K": float(K)}
        if S_ref > 1.0 + 1e-11:
            suspicious.append({"k": k, "K": float(K), "score": S_ref, "source": src,
                               "a": [float(v) for v in a], "Y": [float(v) for v in Y]})

    # ---- (i) Cost-preserving coordinated moves: perturb a, keep c fixed ----
    # Single-index and pair-index perturbations of a; Y recomputed as (1-c)/P.
    for i1 in range(m):
        for d1 in [-0.10, -0.05, -0.02, -0.01, -0.005, 0.005, 0.01, 0.02, 0.05, 0.10, 0.20]:
            a_new = list(a_D)
            a_new[i1] = max(1e-6, min(0.95, a_D[i1] + d1))
            Y_new, _ = Y_from_ac(a_new, c_D)
            if any(y <= 0 for y in Y_new):
                continue
            for K in K_levels:
                record(S_of(a_new, Y_new, K), a_new, Y_new, K, f"cp_a{i1}_{d1:+.3f}")

    # Pair perturbations (i1, i2) with opposite signs: shifts mass between adjacent costs
    for i1 in range(m):
        for i2 in range(i1 + 1, m):
            for d in [0.01, 0.02, 0.05, 0.10]:
                for sgn in [+1, -1]:
                    a_new = list(a_D)
                    a_new[i1] = max(1e-6, min(0.95, a_D[i1] + sgn * d))
                    a_new[i2] = max(1e-6, min(0.95, a_D[i2] - sgn * d))
                    Y_new, _ = Y_from_ac(a_new, c_D)
                    if any(y <= 0 for y in Y_new):
                        continue
                    for K in K_levels:
                        record(S_of(a_new, Y_new, K), a_new, Y_new, K,
                               f"cp_pair_{i1}_{i2}_{sgn * d:+.3f}")

    # ---- (ii) Step-drop + hazard compensation grids ----
    # Lower tail Y (i >= j) by eps, compensate by scaling tail hazards by (1+delta).
    for j in range(1, m):
        for eps in [1e-4, 1e-3, 5e-3, 1e-2, 3e-2]:
            for delta in [-0.10, -0.05, -0.02, 0.0, 0.02, 0.05, 0.10, 0.20]:
                a_new = list(a_D)
                for i in range(j, m):
                    a_new[i] = max(1e-6, min(0.95, a_D[i] * (1.0 + delta)))
                Y_new = [x_D if i < j else max(1e-6, x_D - eps) for i in range(m)]
                if ck.float_seller_from_aY(a_new, Y_new) is None:
                    continue
                for K in K_levels:
                    record(S_of(a_new, Y_new, K), a_new, Y_new, K,
                           f"stepdrop_j{j}_e{eps:.0e}_d{delta:+.2f}")

    # ---- (iii) SLSQP: maximize S subject to strict drop at j + coordination ----
    # Coordination choices: (a) cost-preserving (c fixed), (b) mean-preserving (M fixed).
    def make_slsqp_obj(K: float, n_grid: int = 64):
        def obj(u: np.ndarray) -> float:
            a = [float(v) for v in u[:m]]
            Y = [float(v) for v in u[m:]]
            if any(av <= 1e-7 or av >= 0.999 for av in a) or any(yv <= 1e-7 for yv in Y):
                return 10.0
            sc = S_of(a, Y, K, n_grid=n_grid)
            return -sc if sc >= 0.0 else 10.0
        return obj

    for j in range(1, m):  # strict drop B_{j-1} > B_j  <=>  Y_{j-1} > Y_j (0-indexed j-1, j)
        for coord in ["cost", "mean"]:
            for K in K_levels:
                obj = make_slsqp_obj(K)

                # Strict drop constraint: Y_{j-1} - Y_j >= gap (B = q*Y, q > 0 common)
                def drop_con(u: np.ndarray, j=j) -> float:
                    return float(u[m + j - 1] - u[m + j] - 1e-4)

                # Coordination equality
                if coord == "cost":
                    def coord_con(u: np.ndarray) -> np.ndarray:
                        a = [float(v) for v in u[:m]]
                        Y = [float(v) for v in u[m:]]
                        c_now, _ = costs_from_aY(a, Y)
                        return np.array([c_now[i] - c_D[i] for i in range(1, m + 1)])
                    cons = [{"type": "ineq", "fun": drop_con},
                            {"type": "eq", "fun": coord_con}]
                else:
                    def coord_con(u: np.ndarray) -> float:
                        a = [float(v) for v in u[:m]]
                        Y = [float(v) for v in u[m:]]
                        return mean_M(a, Y) - M_D
                    cons = [{"type": "ineq", "fun": drop_con},
                            {"type": "eq", "fun": coord_con}]

                u0 = np.array(a_D + Y_D, dtype=float)
                # Nudge into the strict-drop cone
                u0[m + j] -= 1e-3
                bounds = [(1e-5, 0.9)] * m + [(1e-4, 1.2)] * m
                try:
                    res = minimize(obj, u0, method="SLSQP", bounds=bounds, constraints=cons,
                                   options={"maxiter": 300, "ftol": 1e-12})
                    a_r = [float(v) for v in res.x[:m]]
                    Y_r = [float(v) for v in res.x[m:]]
                    if ck.float_seller_from_aY(a_r, Y_r) is not None:
                        record(-float(res.fun), a_r, Y_r, K, f"slsqp_{coord}_j{j}")
                except Exception:
                    pass

    # ---- (iv) Random coordinated restarts: sample a', set Y' = (1-c_D)/P' (cost-preserving),
    #         plus random feasible (a,Y) near the staircase with enforced strict drop ----
    n_random = 300 if k <= 9 else 200
    for t in range(n_random):
        mode = t % 3
        if mode == 0:
            # Random cost-preserving: perturb all a by lognormal noise
            a_new = [max(1e-5, min(0.9, av * math.exp(rng.normal(0.0, 0.3)))) for av in a_D]
            Y_new, _ = Y_from_ac(a_new, c_D)
            if any(y <= 0 for y in Y_new):
                continue
            src = "rand_cp"
        elif mode == 1:
            # Random (a,Y) near staircase with enforced strict drop at random j
            a_new = [max(1e-5, min(0.9, av * math.exp(rng.normal(0.0, 0.15)))) for av in a_D]
            j = int(rng.integers(1, m))
            Y_new = [x_D * math.exp(rng.normal(0.0, 0.02)) for _ in range(m)]
            Y_new[j] = min(Y_new[j], Y_new[j - 1] - abs(rng.normal(0.0, 0.01)) - 1e-4)
            if ck.float_seller_from_aY(a_new, Y_new) is None:
                continue
            src = f"rand_drop_j{j}"
        else:
            # Mean-preserving random: perturb then rescale Y to restore M
            a_new = [max(1e-5, min(0.9, av * math.exp(rng.normal(0.0, 0.2)))) for av in a_D]
            Y_new = [x_D * math.exp(rng.normal(0.0, 0.03)) for _ in range(m)]
            # Bisection on a global Y scale to restore M
            def M_of_scale(sc: float) -> float:
                return mean_M(a_new, [y * sc for y in Y_new])
            lo, hi = 0.5, 1.5
            if M_of_scale(lo) * M_of_scale(hi) > 0:
                continue
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                if M_of_scale(lo) * M_of_scale(mid) <= 0:
                    hi = mid
                else:
                    lo = mid
            Y_new = [y * 0.5 * (lo + hi) for y in Y_new]
            if ck.float_seller_from_aY(a_new, Y_new) is None:
                continue
            src = "rand_mp"
        for K in K_levels:
            record(S_of(a_new, Y_new, K), a_new, Y_new, K, src)

    # Polish the best non-baseline candidate with NM at each K level
    if best["source"] != "staircase_baseline":
        for K in K_levels:
            obj = make_slsqp_obj(K, n_grid=128)
            u0 = np.array(best["a"] + best["Y"], dtype=float)
            res = minimize(obj, u0, method="Nelder-Mead",
                           options={"maxiter": 2000, "xatol": 1e-10, "fatol": 1e-14})
            a_r = [float(v) for v in res.x[:m]]
            Y_r = [float(v) for v in res.x[m:]]
            if ck.float_seller_from_aY(a_r, Y_r) is not None:
                record(-float(res.fun), a_r, Y_r, K, f"NM_polish_{best['source']}")

    return {
        "k": k,
        "K_D": K_D,
        "K_levels": [float(K) for K in K_levels],
        "S_baseline": float(S0),
        "best": best,
        "suspicious_gt_1p1e11": suspicious,
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.time()
    c1_path = HERE / "c1_results.json"
    c1 = json.loads(c1_path.read_text())
    rng = np.random.default_rng(20261221)

    print("=== (A) True diagonal benchmark uncertainty, k=8,9,10 ===")
    uncertainties: Dict[str, Dict] = {}
    for k in [8, 9, 10]:
        info = c1["refined_staircases"][str(k)]
        unc = benchmark_uncertainty(k, info)
        uncertainties[str(k)] = unc
        gap_str = f", K_true >= K_D - {unc['local_gap_K']:.3e}" if "local_gap_K" in unc else ""
        print(f"  k={k}: K_D={unc['K_refined']:.15f}, min_eig={unc['hessian_min_eig']:.3e}, "
              f"pos_def={unc['hessian_pos_def']}, fresh_dK={unc['fresh_reopt_dK']:+.2e}{gap_str}",
              flush=True)

    print("\n=== (B) Coordinated strict-drop attack, k=8,9,10 ===")
    attacks: Dict[str, Dict] = {}
    any_suspicious = False
    for k in [8, 9, 10]:
        tk = time.time()
        info = c1["refined_staircases"][str(k)]
        res = attack_coordinated(k, info, uncertainties[str(k)], rng)
        attacks[str(k)] = res
        b = res["best"]
        n_susp = len(res["suspicious_gt_1p1e11"])
        any_suspicious = any_suspicious or n_susp > 0
        print(f"  k={k} ({time.time() - tk:.1f}s): base={res['S_baseline']:.15f}, "
              f"best={b['score']:.15f} via {b['source']} at K={b['K']:.15f}, susp={n_susp}",
              flush=True)
        for s in res["suspicious_gt_1p1e11"][:3]:
            print(f"    !!! S={s['score']:.15f} at K={s['K']:.15f} via {s['source']}", flush=True)

    out = {
        "benchmark_uncertainty": uncertainties,
        "coordinated_attacks": attacks,
        "any_suspicious": any_suspicious,
        "elapsed_sec": time.time() - t0,
    }
    out_path = HERE / "c1_joint_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} in {time.time() - t0:.1f}s. any_suspicious={any_suspicious}")


if __name__ == "__main__":
    main()
