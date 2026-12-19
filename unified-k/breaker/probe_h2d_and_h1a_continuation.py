#!/usr/bin/env python3
"""Continuation attack on H2d (ordered & unrestricted), H1a, and H5b:
Find exact mechanisms of failure at large K / low S, then push K DOWN toward K_D^(k)
keeping S >= 1! Also tests boundary-skewed hazards (a_i near 0.001..0.85) directly
inside (K_D^(k), K_D^(k-1)) for k = 3, 4, 5, 6, 7, 8!
"""

from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction as Q
from pathlib import Path
from typing import List, Tuple

import numpy as np
from scipy.optimize import minimize, minimize_scalar

sys.set_int_max_str_digits(50000)
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import canonical_k as ck  # noqa: E402


def real_sup_diag(a: List[float], K: float, allow_above_1: bool = False) -> Tuple[float, float]:
    hi = (1.0 / (1.0 - a[0]) - 1e-6) if allow_above_1 else (1.0 - 1e-6)
    grid = np.unique(np.concatenate([
        np.linspace(0.02, 0.7, 24),
        np.linspace(0.7, 0.999, 64),
        np.linspace(0.999, hi, 12) if allow_above_1 else [],
    ]))
    vals = [ck.float_score_aY(a, [float(y)] * len(a), K, n_grid=64) for y in grid]
    bi = int(np.argmax(vals))
    bs, by = float(vals[bi]), float(grid[bi])
    for idx in (bi, max(0, bi - 1), min(len(grid) - 1, bi + 1)):
        gl, gr = float(grid[max(0, idx - 1)]), float(grid[min(len(grid) - 1, idx + 1)])
        if gr - gl < 1e-10:
            continue
        res = minimize_scalar(
            lambda y: -ck.float_score_aY(a, [float(y)] * len(a), K, n_grid=64),
            bounds=(gl, gr), method="bounded", options={"xatol": 1e-10},
        )
        if -res.fun > bs:
            bs, by = float(-res.fun), float(res.x)
    return bs, by


def main():
    rng = np.random.default_rng(135792468)
    data = json.loads((HERE / "witnesses_k8_9_10.json").read_text())
    K_D = {int(ks): rec["K_float"] for ks, rec in data["benchmarks_k3_to_k10_float"].items()}

    # 1. Inspect the EXACT mechanism of H2d failure for k=3,4,5 (both global and K=12)
    print("=== [1] Mechanism of H2d failure (ordered Y): k=3 (K=K_D+0.5=6.15), k=4 (K=12, 8, 6.5, 5.64, 5.5, 5.3, 5.18) ===")
    for k, K_list in [
        (3, [5.651, 5.8, 6.5, 8.0, 12.0, 20.0]),
        (4, [5.175, 5.30, 5.45, 5.60, 5.64, 6.0, 7.0, 9.0, 12.0]),
        (5, [4.915, 5.05, 5.16, 5.5, 6.5, 9.0, 12.0]),
    ]:
        m = k - 1
        print(f"\n  --- k = {k} (K_D^({k}) = {K_D[k]:.4f}, K_D^({k-1}) = {K_D.get(k-1, float('nan')):.4f}) ---")
        for K_t in K_list:
            # Jointly optimize (a, s, R) to maximize (S_ord - sup_diag(a, K_t)) subject to S_ord >= 1!
            # Use random restarts biased toward extreme skew (small a_1, large a_m, etc.)
            best_diff = -1e9
            best_info = None

            def obj(z):
                a = [1.0 / (1.0 + math.exp(-np.clip(z[i], -10, 10))) for i in range(m)]
                # keep a in (0.005, 0.8)
                if any(ai < 0.005 or ai > 0.8 for ai in a):
                    return 10.0
                s = 1.0 / (1.0 + math.exp(-np.clip(z[m], -10, 10)))
                Y = [1.0 - s]
                for ri in range(m - 1):
                    Y.append(Y[-1] / (1.0 + math.exp(-np.clip(z[m + 1 + ri], -10, 10))))
                seller = ck.float_seller_from_aY(a, Y)
                if seller is None:
                    return 10.0
                S_o = ck.FloatCanonicalEnv(seller, K_t, n_grid=48).score()[0]
                if S_o < 1.0:
                    return 2.0 * (1.0 - S_o) + 0.1
                S_d, _ = real_sup_diag(a, K_t, allow_above_1=False)
                return -(S_o - S_d)

            for tr in range(10 if k <= 4 else 6):
                if tr < 3:
                    # Large a_1, small a_last
                    a0 = np.array([0.45] + [0.05] * (m - 1)) * np.exp(rng.normal(0, 0.4, size=m))
                elif tr < 6:
                    # Small a_1, large a_last
                    a0 = np.array([0.03] * (m - 1) + [0.45]) * np.exp(rng.normal(0, 0.4, size=m))
                else:
                    a0 = rng.uniform(0.03, 0.5, size=m)
                a0 = np.clip(a0, 0.01, 0.7)
                s0 = float(rng.uniform(0.03, 0.35))
                R0 = rng.uniform(0.3, 0.98, size=m - 1)
                z0 = np.concatenate([np.log(a0 / (1 - a0)), [math.log(s0 / (1 - s0))], np.log(R0 / (1 - R0))])
                res = minimize(obj, z0, method="Nelder-Mead", options={"maxiter": 260})
                if res.fun < 0.0 and -res.fun > best_diff:
                    z = res.x
                    a = [1.0 / (1.0 + math.exp(-np.clip(z[i], -10, 10))) for i in range(m)]
                    s = 1.0 / (1.0 + math.exp(-np.clip(z[m], -10, 10)))
                    Y = [1.0 - s]
                    Rs = []
                    for ri in range(m - 1):
                        r = 1.0 / (1.0 + math.exp(-np.clip(z[m + 1 + ri], -10, 10)))
                        Rs.append(r); Y.append(Y[-1] * r)
                    S_o = ck.float_score_aY(a, Y, K_t, n_grid=80)
                    S_d, y_d = real_sup_diag(a, K_t, allow_above_1=True)
                    if S_o >= 1.0 and S_o - S_d > best_diff:
                        best_diff = S_o - S_d
                        best_info = (a, Y, Rs, S_o, S_d, y_d)
            if best_info:
                a, Y, Rs, S_o, S_d, y_d = best_info
                print(
                    f"    K={K_t:6.3f}: BROKEN! S_o={S_o:.6f} > S_d={S_d:.6f} (diff={S_o-S_d:+.6e}) "
                    f"a={[round(x,3) for x in a]} s={1-Y[0]:.3f} R={[round(x,3) for x in Rs]} y_d={y_d:.3f}"
                )
            else:
                print(f"    K={K_t:6.3f}: H2d survived (no S_o>=1 > sup_diag found)")

    # 2. Check UNRESTRICTED H2d (allow bypasses!) inside (K_D^(k), K_D^(k-1)) for k=3,4,5,6!
    print("\n=== [2] Checking H2d UNRESTRICTED (allowing bypasses!) on S >= 1 inside (K_D^(k), K_D^(k-1)) ===")
    for k in (4, 5, 6):
        m = k - 1
        K_t = K_D[k] + 0.90 * (K_D[k - 1] - K_D[k])
        best_diff = -1e9
        best_info = None
        for tr in range(18):
            def obj_u(z):
                a = [1.0 / (1.0 + math.exp(-np.clip(z[i], -10, 10))) for i in range(m)]
                if any(ai < 0.005 or ai > 0.75 for ai in a):
                    return 10.0
                Y = [math.exp(np.clip(z[m + i], -4.0, 0.5)) for i in range(m)]
                seller = ck.float_seller_from_aY(a, Y)
                if seller is None:
                    return 10.0
                S_o = ck.FloatCanonicalEnv(seller, K_t, n_grid=48).score()[0]
                if S_o < 1.0:
                    return 2.0 * (1.0 - S_o) + 0.1
                S_d, _ = real_sup_diag(a, K_t, allow_above_1=True)
                return -(S_o - S_d)

            a0 = np.clip(rng.uniform(0.02, 0.45, size=m), 0.01, 0.6)
            if tr < 6:
                a0 = np.array(data["benchmarks_k3_to_k10_float"][str(k)]["a_float"]) * np.exp(rng.normal(0, 0.4, size=m))
                a0 = np.clip(a0, 0.01, 0.6)
            Y0 = np.full(m, 0.9) * np.exp(rng.normal(0, 0.15, size=m))
            if ck.float_seller_from_aY(a0.tolist(), Y0.tolist()) is None:
                continue
            z0 = np.concatenate([np.log(a0 / (1 - a0)), np.log(Y0)])
            res = minimize(obj_u, z0, method="Nelder-Mead", options={"maxiter": 280})
            if res.fun < 0.0 and -res.fun > best_diff:
                z = res.x
                a = [1.0 / (1.0 + math.exp(-np.clip(z[i], -10, 10))) for i in range(m)]
                Y = [math.exp(np.clip(z[m + i], -4.0, 0.5)) for i in range(m)]
                S_o = ck.float_score_aY(a, Y, K_t, n_grid=80)
                S_d, y_d = real_sup_diag(a, K_t, allow_above_1=True)
                if S_o >= 1.0 and S_o - S_d > best_diff:
                    best_diff = S_o - S_d
                    best_info = (a, Y, S_o, S_d, y_d)
        if best_info:
            a, Y, S_o, S_d, y_d = best_info
            print(f"  k={k} K={K_t:.4f}: UNRESTRICTED H2d BROKEN! S_o={S_o:.6f} > S_d={S_d:.6f} (diff={S_o-S_d:+.6e}) a={[round(x,3) for x in a]} Y={[round(x,3) for x in Y]}")
        else:
            print(f"  k={k} K={K_t:.4f}: unrestricted H2d survived 18 targeted restarts")

    # 3. Continuation on H1a (bypass projection) at k=4 from K=20 down to K=5.64!
    print("\n=== [3] Continuation on H1a (k=4, forcing strict bypass) from K=20 down to K=5.6 ===")
    for K_t in [20.0, 14.0, 10.0, 8.0, 7.0, 6.2, 5.64]:
        best_diff = -1e9
        best_info = None
        for tr in range(14):
            def obj_h1(z):
                a = [1.0 / (1.0 + math.exp(-np.clip(z[i], -10, 10))) for i in range(3)]
                if any(ai < 0.01 or ai > 0.8 for ai in a):
                    return 10.0
                base = 0.2 + 0.78 / (1.0 + math.exp(-np.clip(z[3], -10, 10)))
                rho = 0.1 + 0.88 / (1.0 + math.exp(-np.clip(z[4], -10, 10)))
                l = tr % 2
                Y = [base, base, base]
                Y[l] = base * rho
                if (1.0 - a[0]) * base >= 1.0 - 1e-6:
                    return 10.0
                s_obj = ck.float_seller_from_aY(a, Y)
                if s_obj is None:
                    return 10.0
                S = ck.FloatCanonicalEnv(s_obj, K_t, n_grid=48).score()[0]
                if S < 1.0:
                    return 2.0 * (1.0 - S) + 0.1
                Sp = ck.float_score_aY(a, [base] * 3, K_t, n_grid=48)
                return -(S - Sp)

            a0 = rng.uniform(0.05, 0.65, size=3)
            z0 = np.concatenate([np.log(a0 / (1 - a0)), [rng.normal(0, 1.0), rng.normal(0, 1.0)]])
            res = minimize(obj_h1, z0, method="Nelder-Mead", options={"maxiter": 280})
            if res.fun < 0.0 and -res.fun > best_diff:
                z = res.x
                a = [1.0 / (1.0 + math.exp(-np.clip(z[i], -10, 10))) for i in range(3)]
                base = 0.2 + 0.78 / (1.0 + math.exp(-np.clip(z[3], -10, 10)))
                rho = 0.1 + 0.88 / (1.0 + math.exp(-np.clip(z[4], -10, 10)))
                l = tr % 2
                Y = [base, base, base]; Y[l] = base * rho
                S = ck.float_score_aY(a, Y, K_t, n_grid=80)
                Sp = ck.float_score_aY(a, [base] * 3, K_t, n_grid=80)
                if S >= 1.0 and S - Sp > best_diff:
                    best_diff = S - Sp
                    best_info = (l, a, Y, S, Sp)
        if best_info:
            l, a, Y, S, Sp = best_info
            print(f"  K={K_t:6.2f}: H1a BROKEN ON S>=1! l={l} S={S:.6f} > Sp={Sp:.6f} (diff={S-Sp:+.6e}) a={[round(x,3) for x in a]} Y={[round(x,3) for x in Y]}")
        else:
            print(f"  K={K_t:6.2f}: H1a survived on S>=1")


if __name__ == "__main__":
    main()
