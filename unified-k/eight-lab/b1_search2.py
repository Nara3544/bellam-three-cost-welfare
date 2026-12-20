#!/usr/bin/env python3
"""B1 search stage 2: scipy global optimization in the record-at-2 (l=2) family.

Parameterization (14 dims): hazards a_1..a_7 (logit), y2 (log), delta=y2-y1 (log),
suffix ratios r_3..r_7 in (0,1] (logit) with Y_i = y2 * r_i.
Objective: maximize S subject to the l=2 five-live pattern (penalty on violation),
at K = K_D^(8) lower bracket and at mid-band K. Also evaluates the rigorous
necessary condition NC1: q(1+d) + q*a1*Y1 + q*a2*Y2 < tau  (must hold for any S>1
config in this branch; derived in B1.md §2 from n_K <= K+1 on [0,c_7]).

Run: python3 b1_search2.py [--quick]
Writes: b1_results2.json
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import differential_evolution, minimize

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "breaker"))
import canonical_k as ck  # noqa: E402

K8_LO = 45436146362329341 / 10**16
K7_HI = 462573 / 100000
A_D = [4760681 / 10**8, 5984306 / 10**8, 6920037 / 10**8, 7606151 / 10**8,
       8134557 / 10**8, 8576518 / 10**8, 8980633 / 10**8]
X_D = 91667995 / 10**8
M = 7


def logit(x):
    return math.log(x / (1 - x))


def inv_logit(z):
    return 1.0 / (1.0 + math.exp(-max(-30.0, min(30.0, z))))


def unpack(z):
    a = [inv_logit(z[i]) for i in range(M)]
    y2 = math.exp(max(-5.0, min(1.0, z[M])))
    delta = math.exp(max(-8.0, min(0.5, z[M + 1])))
    y1 = y2 - delta
    if y1 <= 1e-4:
        return None, None
    r = [inv_logit(z[M + 2 + i]) for i in range(M - 2)]
    Y = [y1, y2] + [y2 * ri for ri in r]
    return a, Y


def pack(a, y2, delta, ratios):
    z = [logit(min(0.999, max(1e-4, x))) for x in a]
    z.append(math.log(y2))
    z.append(math.log(delta))
    z.extend(logit(min(0.999, max(1e-4, r))) for r in ratios)
    return np.array(z, dtype=float)


def evaluate(z, K, n_grid=96):
    a, Y = unpack(z)
    if a is None:
        return None
    st = ck.float_seller_from_aY(a, Y)
    if st is None:
        return None
    (k, a_, Y_, P, q, c, F, f, fc_pref, Mmean, d, w, Fbar) = st
    try:
        env = ck.FloatCanonicalEnv(st, K, n_grid=n_grid)
        S, nvals, thetas = env.score()
    except Exception:
        return None
    ell = d / K
    viol = 0
    if nvals[0] > 0:
        viol += 1
    if nvals[1] > 0:
        viol += 1
    for v in nvals[2:]:
        if v <= 0:
            viol += 1
    l2 = viol == 0
    nc1_lhs = q * (1 + d) + q * a[0] * Y[0] + q * a[1] * Y[1]
    tau = K / (1 + K)
    return dict(S=S, l2=l2, viol=viol, nvals=nvals, thetas=thetas, ell=ell, d=d,
                q=q, M=Mmean, c=c, f=f, a=a, Y=Y,
                nc1_lhs=nc1_lhs, nc1_ok=nc1_lhs < tau, tau=tau,
                c1_gt_ell=c[1] > ell)


def objective(z, K):
    r = evaluate(z, K, n_grid=64)
    if r is None:
        return 50.0
    pen = 0.0 if r["l2"] else 5.0 * r["viol"] + 1.0
    return -r["S"] + pen


def run_at(K, seed, maxiter=60, popsize=12, quick=False):
    rng = np.random.default_rng(seed)
    # initial population: witness-perturbed record-at-2 points
    init = []
    for _ in range(popsize * 14):
        a = [min(0.95, max(1e-4, x * math.exp(rng.uniform(-1.0, 1.0)))) for x in A_D]
        y2 = float(rng.uniform(0.90, 1.30))
        delta = float(rng.uniform(0.005, 0.25))
        ratios = [float(rng.uniform(0.5, 1.0)) for _ in range(M - 2)]
        init.append(pack(a, y2, delta, ratios))
    init = np.array(init)
    bounds = [(-8, 8)] * M + [(-0.2, 0.3), (-6, 0.0)] + [(-6, 6)] * (M - 2)
    res = differential_evolution(
        objective, bounds, args=(K,), maxiter=maxiter, popsize=popsize,
        init=init, seed=seed, tol=1e-10, mutation=(0.3, 1.2), recombination=0.8,
        polish=False, workers=1)
    # Nelder-Mead polish
    res2 = minimize(objective, res.x, args=(K,), method="Nelder-Mead",
                    options={"xatol": 1e-10, "fatol": 1e-12,
                             "maxiter": 4000 if not quick else 1500})
    z = res2.x if res2.fun <= res.fun else res.x
    r = evaluate(z, K, n_grid=128)
    return r, z


def main():
    quick = "--quick" in sys.argv
    t0 = time.time()
    out = {"runs": []}
    Ks = [("K8_LO", K8_LO), ("K_mid_4.58", 4.58), ("K_band_top", K7_HI - 1e-6)]
    n_seeds = 2 if quick else 5
    for kname, K in Ks:
        for seed in range(n_seeds):
            r, z = run_at(K, seed=1000 + seed, maxiter=25 if quick else 60,
                          quick=quick)
            if r is None:
                continue
            entry = dict(kname=kname, K=K, seed=seed, S=r["S"], l2=r["l2"],
                         viol=r["viol"], ell=r["ell"], d=r["d"], q=r["q"],
                         nc1_lhs=r["nc1_lhs"], nc1_ok=r["nc1_ok"], tau=r["tau"],
                         c1_gt_ell=r["c1_gt_ell"], a=r["a"], Y=r["Y"],
                         nvals=r["nvals"], thetas=r["thetas"],
                         c=[float(x) for x in r["c"]], f=[float(x) for x in r["f"]])
            out["runs"].append(entry)
            print(f"[{kname} seed={seed}] S={r['S']:.15f} l2={r['l2']} "
                  f"NC1_ok={r['nc1_ok']} ({time.time()-t0:.1f}s)", flush=True)
    out["elapsed_sec"] = time.time() - t0
    l2runs = [r for r in out["runs"] if r["l2"]]
    l2runs.sort(key=lambda r: -r["S"])
    out["best_l2"] = l2runs[0] if l2runs else None
    (HERE / "b1_results2.json").write_text(json.dumps(out, indent=1))
    print(f"done in {out['elapsed_sec']:.1f}s; best l2 S = "
          f"{l2runs[0]['S'] if l2runs else float('nan'):.15f}", flush=True)


if __name__ == "__main__":
    main()
