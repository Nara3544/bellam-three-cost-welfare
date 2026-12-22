#!/usr/bin/env python3
"""(C3b) Superlevel-set-aware breakdown threshold mapper near K_D^(k) (k=3..8).

Unlike naive random sampling (which misses the shrinking ellipsoid {S >= 1} at small delta),
this script:
  1. First finds the true feasible range [a_r^min(delta), a_r^max(delta)] inside
     {ordered, active, n_raw == n_K, S(a, Y; K_D^(k)+delta) >= 1} (and checks max S when a_r = 1e-5!).
  2. Samples strictly inside the S >= 1 superlevel set (using O(sqrt(delta)) hazard/s
     scaling and O(delta) drop scaling, plus explicit extremal points minimizing/maximizing a_r).
  3. Runs constrained optimization (minimize failure margin subject to S >= 1) and bisects
     delta (from 0.5 down to 1e-5, restricted to K < K_D^(k-1)) for all 5 properties:
       1. Thm4_3 (single-crossing of J^(k))
       2. EU2J_mono (strict increase of E(U_j)^2 J_j^(k))
       3. Ec2J_mono (strict increase of E(c_j)^2 J_j^(k))
       4. nraw_mono (n_raw' >= 0 on [s, U_{k-1}])
       5. H2d (sup_{bar Y in (0,1)} S(a, bar Y; K) >= S(a, Y; K))

Saves results to c3_superlevel_results.json.
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Callable, Dict, List, Optional, Tuple

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
BREAKER_DIR = HERE.parent.parent / "breaker"
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(BREAKER_DIR))
import canonical_k as ck  # noqa: E402
import attack_c3_thresholds as c3  # noqa: E402


def max_S_with_fixed_ar(
    k: int, K: float, r_idx: int, ar_val: float, a_D: np.ndarray, s_D: float, rng: np.random.Generator
) -> Tuple[float, Optional[List[float]], Optional[List[float]], bool]:
    """Maximize S_raw (and check canon) subject to fixed a[r_idx] = ar_val."""
    m = k - 1
    def obj(u: np.ndarray) -> float:
        aa = []
        ptr = 0
        for i in range(m):
            if i == r_idx:
                aa.append(ar_val)
            else:
                aa.append(float(u[ptr]))
                ptr += 1
        s0 = float(u[m - 1])
        Rs = [float(x) for x in u[m:]]
        if any(x <= 1e-5 or x >= 0.75 for x in aa) or not (0.005 < s0 < 0.5):
            return 10.0
        if any(x <= 0.1 or x > 1.0 for x in Rs):
            return 10.0
        YY = [1.0 - s0]
        for rv in Rs:
            YY.append(YY[-1] * rv)
        st = ck.float_seller_from_aY(aa, YY)
        if st is None:
            return 10.0
        inf = c3.compute_raw_info(st, K, n_pts_per_seg=16)
        if not inf["active"]:
            return 10.0
        if inf["fail_nraw"]:
            env = ck.FloatCanonicalEnv(st, K, n_grid=64)
            return -env.score()[0]
        return -inf["S_raw"]

    a_init = [float(a_D[i]) for i in range(m) if i != r_idx]
    if r_idx + 1 < m:
        # Bump neighbor slightly
        pos = r_idx if r_idx < r_idx else r_idx - 1
        pos_n = r_idx  # since r_idx was removed, index r_idx is original r_idx+1
        a_init[pos_n] = min(0.55, float(a_D[r_idx + 1] + max(0.0, a_D[r_idx] - ar_val)))
    u0 = np.array(a_init + [s_D] + [0.999] * (m - 1), dtype=float)
    res = minimize(obj, u0, method="Nelder-Mead", options={"maxiter": 450, "xatol": 1e-6, "fatol": 1e-8})
    best_u = res.x
    best_S = -float(res.fun)
    # Also try diagonal start (R=1)
    def obj_diag(v: np.ndarray) -> float:
        aa = []
        ptr = 0
        for i in range(m):
            if i == r_idx:
                aa.append(ar_val)
            else:
                aa.append(float(v[ptr]))
                ptr += 1
        s0 = float(v[m - 1])
        if any(x <= 1e-5 or x >= 0.75 for x in aa) or not (0.005 < s0 < 0.5):
            return 10.0
        YY = [1.0 - s0] * m
        st = ck.float_seller_from_aY(aa, YY)
        if st is None:
            return 10.0
        env = ck.FloatCanonicalEnv(st, K, n_grid=64)
        return -env.score()[0]

    v0 = np.array(a_init + [s_D], dtype=float)
    res2 = minimize(obj_diag, v0, method="Nelder-Mead", options={"maxiter": 450})
    if -float(res2.fun) > best_S:
        best_S = -float(res2.fun)
        aa = []
        ptr = 0
        for i in range(m):
            if i == r_idx:
                aa.append(ar_val)
            else:
                aa.append(float(res2.x[ptr]))
                ptr += 1
        YY = [1.0 - float(res2.x[m - 1])] * m
    else:
        aa = []
        ptr = 0
        for i in range(m):
            if i == r_idx:
                aa.append(ar_val)
            else:
                aa.append(float(best_u[ptr]))
                ptr += 1
        s0 = float(best_u[m - 1])
        YY = [1.0 - s0]
        for rv in best_u[m:]:
            YY.append(YY[-1] * float(rv))
    st = ck.float_seller_from_aY(aa, YY)
    if st is None:
        return best_S, None, None, False
    inf = c3.compute_raw_info(st, K, n_pts_per_seg=24)
    return best_S, aa, YY, (inf["active"] and not inf["fail_nraw"])


def find_min_ar_feasible(k: int, K: float, r_idx: int, a_D: np.ndarray, s_D: float, rng: np.random.Generator) -> Dict:
    """Bisect the smallest a_{r_idx} for which S(a, Y; K) >= 1 exists."""
    hi = float(a_D[r_idx])
    lo = 1e-5
    s_lo, _, _, _ = max_S_with_fixed_ar(k, K, r_idx, lo, a_D, s_D, rng)
    if s_lo >= 1.0:
        return {"min_ar": lo, "S_at_1e5": s_lo, "reaches_1e5": True}
    # Bisect in log space
    log_lo, log_hi = math.log(lo), math.log(hi)
    for _ in range(14):
        mid = math.exp(0.5 * (log_lo + log_hi))
        sm, _, _, _ = max_S_with_fixed_ar(k, K, r_idx, mid, a_D, s_D, rng)
        if sm >= 1.0:
            log_hi = math.log(mid)
        else:
            log_lo = math.log(mid)
    return {"min_ar": math.exp(log_hi), "S_at_1e5": s_lo, "reaches_1e5": False}


def optimize_property_at_K(
    k: int,
    K: float,
    a_D: np.ndarray,
    s_D: float,
    prop: str,
    rng: np.random.Generator,
    delta: float,
) -> Optional[Dict]:
    """Try aggressively to find an ordered, active, S >= 1 seller breaking `prop` at (k, K)."""
    m = k - 1
    S_thresh = 1.0 + 1e-10

    def unpack(u: np.ndarray) -> Optional[Tuple[List[float], List[float]]]:
        aa = [float(x) for x in u[:m]]
        s0 = float(u[m])
        Rs = [float(x) for x in u[m + 1 :]]
        if any(x <= 1e-5 or x >= 0.75 for x in aa) or not (0.005 < s0 < 0.5):
            return None
        if any(x <= 0.1 or x > 1.0 for x in Rs):
            return None
        YY = [1.0 - s0]
        for rv in Rs:
            YY.append(YY[-1] * rv)
        return aa, YY

    def check_witness(aa: List[float], YY: List[float], tag: str) -> Optional[Dict]:
        st = ck.float_seller_from_aY(aa, YY)
        if st is None:
            return None
        inf = c3.compute_raw_info(st, K, n_pts_per_seg=48)
        if not inf["active"]:
            return None
        if prop == "nraw_mono":
            if inf["fail_nraw"]:
                env = ck.FloatCanonicalEnv(st, K, n_grid=256)
                Sc = env.score()[0]
                if Sc >= S_thresh:
                    return {
                        "k": k, "K": K, "delta": delta, "prop": prop, "tag": tag,
                        "a": aa, "Y": YY, "min_a_r": min(aa), "S_canon": Sc,
                        "min_np": inf["min_np"], "min_np_u": inf["min_np_u"], "max_dip": inf["max_dip"],
                    }
            return None
        if inf["fail_nraw"] or inf["S_raw"] < S_thresh:
            return None
        if prop == "Thm4_3" and inf["fail_thm43"]:
            return {
                "k": k, "K": K, "delta": delta, "prop": prop, "tag": tag,
                "a": aa, "Y": YY, "min_a_r": min(aa), "S": inf["S_raw"],
                "J": inf["J"], "EU2J": inf["EU2J"], "Ec2J": inf["Ec2J"], "sum_WJ": inf["sum_WJ"],
                "fail_last": inf["fail_last"], "fail_nodrop": inf["fail_nodrop"], "fail_sum": inf["fail_sum"],
            }
        if prop == "EU2J_mono" and inf["fail_EU2J"]:
            return {
                "k": k, "K": K, "delta": delta, "prop": prop, "tag": tag,
                "a": aa, "Y": YY, "min_a_r": min(aa), "S": inf["S_raw"],
                "J": inf["J"], "EU2J": inf["EU2J"], "Ec2J": inf["Ec2J"],
            }
        if prop == "Ec2J_mono" and inf["fail_Ec2J"]:
            return {
                "k": k, "K": K, "delta": delta, "prop": prop, "tag": tag,
                "a": aa, "Y": YY, "min_a_r": min(aa), "S": inf["S_raw"],
                "J": inf["J"], "EU2J": inf["EU2J"], "Ec2J": inf["Ec2J"],
            }
        if prop == "H2d":
            sd, yd = c3.sup_diag_score(aa, K, n_pts=80)
            if inf["S_raw"] > sd + 1e-8:
                return {
                    "k": k, "K": K, "delta": delta, "prop": prop, "tag": tag,
                    "a": aa, "Y": YY, "min_a_r": min(aa), "S": inf["S_raw"],
                    "S_diag_sup": sd, "bar_Y_opt": yd, "margin": inf["S_raw"] - sd,
                }
        return None

    # Build targeted starting points based on property!
    starts: List[Tuple[str, np.ndarray, Optional[int]]] = []
    scale_a = min(0.8, 1.5 * math.sqrt(max(1e-6, delta)))
    if prop in ("Thm4_3", "EU2J_mono", "Ec2J_mono"):
        # For each pair r, pinch a_r downward (scaled by delta) and try both small drop and diagonal!
        for r in range(m - 1):
            a0 = list(a_D)
            a0[r] = max(1e-4, float(a_D[r]) * max(0.05, 1.0 - 5.0 * scale_a))
            if r + 1 < m:
                a0[r + 1] = min(0.65, float(a_D[r + 1] + (a_D[r] - a0[r])))
            Rs = [1.0] * (m - 1)
            Rs[r] = max(0.85, 1.0 - 0.5 * min(0.2, delta))
            starts.append((f"pinch_r{r+1}", np.array(a0 + [s_D] + Rs), r))
            # Also try pushing a_r straight down to 0.005 / 0.02
            a1 = list(a_D)
            a1[r] = max(1e-4, float(a_D[r]) * 0.25)
            a1[r + 1] = min(0.65, float(a_D[r + 1] + (a_D[r] - a1[r])))
            starts.append((f"deep_pinch_r{r+1}", np.array(a1 + [s_D] + [0.999] * (m - 1)), r))
        # Also test diagonal-like with random ellipsoid shifts for EU2J / Ec2J
        for t in range(3):
            a_p = np.clip(a_D * (1.0 + scale_a * rng.normal(0.0, 1.0, m)), 1e-4, 0.65)
            s_p = float(np.clip(s_D + 0.3 * scale_a * rng.normal(), 0.01, 0.45))
            starts.append((f"ellip_{t}", np.array(list(a_p) + [s_p] + [1.0] * (m - 1)), None))
    elif prop == "nraw_mono":
        # Push a_1 UP (and/or a_2 UP, s LOW) to trigger dip in psi_2 or psi_3!
        for mult in (1.5, 2.5, 4.0):
            a0 = list(a_D)
            a0[0] = min(0.65, float(a_D[0]) * mult)
            starts.append((f"big_a1_{mult}", np.array(a0 + [max(0.01, s_D * 0.9)] + [1.0] * (m - 1)), None))
        for r in range(1, m):
            a0 = list(a_D)
            a0[r] = min(0.65, float(a_D[r]) * 2.5)
            starts.append((f"big_a{r+1}", np.array(a0 + [s_D] + [1.0] * (m - 1)), None))
    elif prop == "H2d":
        # Skew a_1 small, a_2 large, Y_1 > Y_2..
        for a1 in (0.005, 0.02, 0.05):
            a0 = list(a_D)
            a0[0] = min(a0[0], a1)
            if m >= 2:
                a0[1] = min(0.55, a_D[1] + 0.15)
            Rs = [max(0.85, 1.0 - min(0.08, 0.5 * delta))] + [0.999] * (m - 2)
            starts.append((f"skew_a1_{a1}", np.array(a0 + [s_D] + Rs), 0))

    # For each start, run constrained Nelder-Mead minimizing violation objective
    for tag, u0, r_hint in starts:
        def obj(u: np.ndarray) -> float:
            pair = unpack(u)
            if pair is None:
                return 100.0
            aa, YY = pair
            st = ck.float_seller_from_aY(aa, YY)
            if st is None:
                return 100.0
            inf = c3.compute_raw_info(st, K, n_pts_per_seg=20)
            if not inf["active"]:
                return 100.0
            if prop == "nraw_mono":
                if inf["fail_nraw"]:
                    env = ck.FloatCanonicalEnv(st, K, n_grid=64)
                    Sc = env.score()[0]
                    pen = 50.0 * max(0.0, S_thresh - Sc)
                    return inf["min_np"] + pen
                pen = 50.0 * max(0.0, S_thresh - inf["S_raw"])
                return inf["min_np"] + pen
            pen = 0.0
            if inf["fail_nraw"]:
                pen += 20.0 * max(0.0, -inf["min_np"]) + 1.0
            if inf["S_raw"] < S_thresh:
                pen += 500.0 * (S_thresh - inf["S_raw"]) + 0.2
            if prop == "Thm4_3":
                if r_hint is not None:
                    val = max(-inf["J"][r_hint], inf["J"][r_hint + 1])
                else:
                    val = min(max(-inf["J"][i], inf["J"][j]) for i in range(m) for j in range(i + 1, m))
                # Also allow breaking J_{m-1} <= 0
                val = min(val, inf["J"][-1])
                return val + pen
            if prop == "EU2J_mono":
                if r_hint is not None:
                    return (inf["EU2J"][r_hint + 1] - inf["EU2J"][r_hint]) + pen
                return min(inf["EU2J"][i + 1] - inf["EU2J"][i] for i in range(m - 1)) + pen
            if prop == "Ec2J_mono":
                if r_hint is not None:
                    return (inf["Ec2J"][r_hint + 1] - inf["Ec2J"][r_hint]) + pen
                return min(inf["Ec2J"][i + 1] - inf["Ec2J"][i] for i in range(m - 1)) + pen
            if prop == "H2d":
                # Quick penalty on S - S_diag(Y_1) and S - S_diag(Y_mp)
                if pen > 0:
                    return pen
                sd, _ = c3.sup_diag_score(aa, K, n_pts=40)
                return (sd - inf["S_raw"]) + pen
            return 100.0

        maxit = 240 if prop != "H2d" else 180
        res = minimize(obj, u0, method="Nelder-Mead", options={"maxiter": maxit, "xatol": 1e-6, "fatol": 1e-8})
        pair = unpack(res.x)
        if pair is not None:
            w = check_witness(pair[0], pair[1], tag)
            if w is not None:
                return w
    return None


def main() -> None:
    t0 = time.time()
    rng = np.random.default_rng(20261223)
    c1_data = json.loads((HERE / "c1_results.json").read_text())
    K_D = {2: 6.729031554449}
    refs = {}
    for k in range(3, 9):
        rk = c1_data["refined_staircases"][str(k)]
        refs[k] = {"a": np.array(rk["a"], dtype=float), "s": float(rk["s"]), "K": float(rk["K"])}
        K_D[k] = float(rk["K"])

    print("=== (C3b-1) Feasible min a_r inside {S >= 1} at K_D^(k) + delta ===")
    ar_ranges: Dict[str, Dict] = {}
    for k in range(3, 9):
        Kd = K_D[k]
        Kprev = K_D[k - 1]
        a_D = refs[k]["a"]
        s_D = refs[k]["s"]
        ar_ranges[str(k)] = {}
        for delta in (1e-1, 1e-2, 1e-3, 1e-4):
            K = Kd + delta
            if K >= Kprev - 1e-6:
                continue
            r_dict = {}
            parts = []
            for r in range(k - 1):
                info_r = find_min_ar_feasible(k, K, r, a_D, s_D, rng)
                r_dict[str(r + 1)] = info_r
                parts.append(f"a{r+1}>={info_r['min_ar']:.2e}")
            ar_ranges[str(k)][str(delta)] = r_dict
            print(f"  k={k} delta={delta:7.1e} (K={K:.5f}): " + ", ".join(parts), flush=True)

    print("\n=== (C3b-2) Superlevel-constrained breakdown search + delta bisection ===")
    props = ["Thm4_3", "EU2J_mono", "Ec2J_mono", "nraw_mono", "H2d"]
    breakdown: Dict[str, Dict] = {}
    for k in range(3, 9):
        Kd = K_D[k]
        Kprev = K_D[k - 1]
        gap = Kprev - Kd
        a_D = refs[k]["a"]
        s_D = refs[k]["s"]
        k_out = {}
        # Delta grid from large (inside gap) down to 1e-4 and 0!
        base_deltas = [d for d in (0.5, 0.25, 0.1, 0.05, 0.02, 0.01, 0.003, 0.001, 3e-4, 1e-4, 0.0) if Kd + d < Kprev - 1e-4]
        if Kd + 0.98 * gap not in base_deltas:
            base_deltas.insert(0, round(0.95 * gap, 6))
        print(f"\n--- k={k} (K_D={Kd:.6f}, gap={gap:.5f}) ---", flush=True)
        for prop in props:
            # Find smallest delta in base_deltas where prop breaks (top-down, stopping after 2 consecutive passes once broken? No, scan key levels)
            min_fail_delta = None
            max_safe_delta = None
            min_fail_wit = None
            # Quick check at largest delta first
            found_at = None
            for d in base_deltas:
                w = optimize_property_at_K(k, Kd + d, a_D, s_D, prop, rng, d)
                if w is not None:
                    min_fail_delta = d
                    min_fail_wit = w
                    found_at = d
                else:
                    max_safe_delta = d
                    if found_at is not None:
                        break
            # Bisect between max_safe_delta and min_fail_delta if both exist and > 0!
            if min_fail_delta is not None and max_safe_delta is not None and min_fail_delta > max_safe_delta:
                lo_d, hi_d = max_safe_delta, min_fail_delta
                for _ in range(7):
                    mid_d = 0.5 * (lo_d + hi_d)
                    wm = optimize_property_at_K(k, Kd + mid_d, a_D, s_D, prop, rng, mid_d)
                    if wm is not None:
                        hi_d = mid_d
                        min_fail_delta = mid_d
                        min_fail_wit = wm
                    else:
                        lo_d = mid_d
                        max_safe_delta = mid_d
            k_out[prop] = {
                "min_fail_delta": min_fail_delta,
                "min_fail_K": (Kd + min_fail_delta) if min_fail_delta is not None else None,
                "min_fail_frac_gap": (min_fail_delta / gap) if min_fail_delta is not None else None,
                "max_safe_delta_tested": max_safe_delta,
                "min_a_r_at_min_fail": min_fail_wit["min_a_r"] if min_fail_wit is not None else None,
                "witness": min_fail_wit,
            }
            if min_fail_delta is not None:
                print(
                    f"  {prop:10s}: BREAKS down to delta={min_fail_delta:.5f} ({100*min_fail_delta/gap:.1f}% gap), "
                    f"K={Kd+min_fail_delta:.6f}, min_a_r={min_fail_wit['min_a_r']:.3e}, tag={min_fail_wit['tag']}",
                    flush=True,
                )
            else:
                print(f"  {prop:10s}: SURVIVED all tested deltas (up to {base_deltas[0]:.5f})", flush=True)
        breakdown[str(k)] = k_out

    out = {
        "K_D": {str(k): v for k, v in K_D.items()},
        "feasible_min_ar": ar_ranges,
        "breakdown_thresholds": breakdown,
        "elapsed_sec": time.time() - t0,
    }
    out_path = HERE / "c3_superlevel_results.json"
    out_path.write_text(json.dumps(out, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o)))
    print(f"\nSaved {out_path} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
