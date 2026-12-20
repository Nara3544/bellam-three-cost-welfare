#!/usr/bin/env python3
"""B1 search: k=8 off-family inactive-prefix adversaries, l=2 five-live branch.

Structural characterization (derived in B1.md §2, Thm-3 regime c_1 > d/K, which any
S>1 config must satisfy for K <= K_D^(7) since tau < gamma_7):
  - zero-reach of n_K is exactly u_0 = d/K, so c_i inactive <=> theta_i(1) <= d/K;
  - theta_1(1) = (1 - max_i Y_i)^+;
  - l = 2 exactly  <=>  strict record at j=2: Y_2 > Y_1, Y_2 >= max_{i>=3} Y_i,
    Y_2 >= 1 - d/K  (then theta_1(1) = theta_2(1) = (1-Y_2)^+ <= d/K),
    AND theta_i(1) > d/K for i = 3..7 (five live).

Search: structured seeds in this family + coordinate hill-climb, float engine
(canonical_k.FloatCanonicalEnv); candidates are re-verified exactly in b1_verify.py.

Run: python3 b1_search.py [--quick]
Writes: b1_results.json (this directory).
"""
from __future__ import annotations

import json
import math
import random
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "breaker"))
import canonical_k as ck  # noqa: E402

# --- Exact constants -------------------------------------------------------
K8_LO = 45436146362329341 / 10**16          # lower bracket of K_witness^(8) (exact witness)
K8_HI = 45436146362329342 / 10**16          # upper bracket
K7_HI = 462573 / 100000                     # rational upper bound for K_D^(7)
TAU8_LO = K8_LO / (1 + K8_LO)

A_D = [4760681 / 10**8, 5984306 / 10**8, 6920037 / 10**8, 7606151 / 10**8,
       8134557 / 10**8, 8576518 / 10**8, 8980633 / 10**8]   # k=8 staircase hazards
X_D = 91667995 / 10**8                                      # k=8 staircase x (= all Y_i)
M = 7                                                        # positive costs at k=8


def evaluate(a, Y, K, n_grid=96):
    """Float evaluation. Returns dict or None if infeasible."""
    st = ck.float_seller_from_aY(a, Y)
    if st is None:
        return None
    (k, a_, Y_, P, q, c, F, f, fc_pref, Mmean, d, w, Fbar) = st
    try:
        env = ck.FloatCanonicalEnv(st, K, n_grid=n_grid)
        S, nvals, thetas = env.score()
    except Exception:
        return None
    ell = d / K  # = ell_C, zero-reach of n_K (Thm-3 regime)
    rec2 = (Y[1] > Y[0]) and all(Y[1] >= Y[i] for i in range(2, M)) and (Y[1] >= 1 - ell)
    live = [thetas[i] > ell for i in range(M)]
    l2 = (nvals[0] == 0.0 and nvals[1] == 0.0 and all(v > 0.0 for v in nvals[2:]))
    tau = K / (1 + K)
    nk_top = env.n(c[-1])
    thm3 = (c[1] > ell) and (q + Mmean < tau) and (f[7] < c[7]) and (nk_top <= K + 1 + 1e-9)
    return dict(S=S, nvals=nvals, thetas=thetas, q=q, d=d, M=Mmean, c=c, f=f,
                ell=ell, rec2=rec2, live=live, l2=l2, thm3=thm3, nk_top=nk_top,
                c1_gt_ell=c[1] > ell, f0_plus_M=q + Mmean,
                tau=tau, f7_lt_c7=f[7] < c[7])


def structured_seeds(rng, n_per=40):
    """Seeds in the l=2 family: record at 2, suffix ratios, hazard perturbations."""
    seeds = []
    for _ in range(n_per):
        # hazards: around a_D with lognormal noise; sometimes shrink a_1, a_2
        a = list(A_D)
        mode = rng.random()
        if mode < 0.3:
            a[0] *= math.exp(rng.uniform(-3, 0.5))
            a[1] *= math.exp(rng.uniform(-2, 0.5))
        elif mode < 0.6:
            for i in range(M):
                a[i] *= math.exp(rng.uniform(-0.7, 0.7))
        else:
            for i in range(M):
                a[i] *= math.exp(rng.uniform(-0.25, 0.25))
        a = [min(0.95, max(1e-5, x)) for x in a]
        # Y: record at 2
        y2 = rng.uniform(0.90, 1.35)
        delta = rng.uniform(0.002, 0.25)
        y1 = y2 - delta
        if y1 <= 0.05:
            continue
        suffix_mode = rng.random()
        if suffix_mode < 0.4:
            # ordered decreasing suffix
            ratios = sorted([rng.uniform(0.55, 1.0) for _ in range(M - 2)], reverse=True)
        elif suffix_mode < 0.7:
            ratios = [rng.uniform(0.55, 1.0) for _ in range(M - 2)]
        else:
            # near-diagonal suffix (close to x_D scale relative to y2)
            base = X_D / max(y2, 1e-9)
            ratios = [min(1.0, base * math.exp(rng.uniform(-0.15, 0.15))) for _ in range(M - 2)]
        Y = [y1, y2] + [y2 * r for r in ratios]
        seeds.append((a, Y))
    # plus deterministic grid around the witness
    for y2 in [0.93, 0.97, 1.0, 1.03, 1.08, 1.15]:
        for delta in [0.01, 0.05, 0.15]:
            for sratio in [0.85, 0.95, 1.0]:
                Y = [y2 - delta, y2] + [y2 * sratio * (1 - 0.02 * i) for i in range(M - 2)]
                seeds.append((list(A_D), Y))
    return seeds


def hill_climb(a, Y, K, rng, iters=400, n_grid=96):
    """Coordinate multiplicative hill-climb preserving the l=2 pattern."""
    cur = evaluate(a, Y, K, n_grid)
    if cur is None or not (cur["l2"] and cur["thm3"]):
        return None
    best = dict(cur)
    best_a, best_Y = list(a), list(Y)
    T0 = 0.08
    for it in range(iters):
        T = T0 * (1 - it / iters) + 0.005
        i = rng.randrange(M)
        which = rng.random()
        na, nY = list(best_a), list(best_Y)
        if which < 0.5:
            na[i] = min(0.97, max(1e-6, na[i] * math.exp(rng.uniform(-T, T))))
        else:
            nY[i] = max(1e-4, nY[i] * math.exp(rng.uniform(-T, T)))
        r = evaluate(na, nY, K, n_grid)
        if r is not None and r["l2"] and r["thm3"] and r["S"] > best["S"]:
            best = dict(r)
            best_a, best_Y = na, nY
    return dict(S=best["S"], a=best_a, Y=best_Y, info=best)


def main():
    quick = "--quick" in sys.argv
    big = "--big" in sys.argv
    rng = random.Random(20261220)
    t0 = time.time()
    out = {"K8_LO": K8_LO, "K8_HI": K8_HI, "K7_HI": K7_HI, "A_D": A_D, "X_D": X_D,
           "stages": {}}

    # ---- Stage 0: baseline (on-family staircase, fully active) ----
    base = evaluate(A_D, [X_D] * M, K8_LO)
    out["stages"]["baseline_staircase"] = {
        "S": base["S"], "l2": base["l2"], "nvals": base["nvals"],
        "thetas": base["thetas"], "ell": base["ell"], "d": base["d"]}
    print(f"[stage0] staircase baseline S={base['S']:.15f} l2={base['l2']} "
          f"ell={base['ell']:.6f} d={base['d']:.6f}", flush=True)

    # ---- Stage 1: structured seeds ----
    n_seeds = 120 if quick else (2500 if big else 400)
    seeds = structured_seeds(rng, n_per=n_seeds)
    cands = []
    n_l2 = 0
    for (a, Y) in seeds:
        r = evaluate(a, Y, K8_LO)
        if r is None:
            continue
        if r["l2"] and r["thm3"]:
            n_l2 += 1
            cands.append((r["S"], a, Y, r))
    cands.sort(key=lambda t: -t[0])
    print(f"[stage1] seeds={len(seeds)} l2-feasible={n_l2} "
          f"best_S={cands[0][0] if cands else float('nan'):.15f} "
          f"({time.time()-t0:.1f}s)", flush=True)
    out["stages"]["seeds"] = {
        "n_seeds": len(seeds), "n_l2": n_l2,
        "top": [dict(S=s, a=a, Y=Y, ell=r["ell"], d=r["d"], q=r["q"],
                     thetas=r["thetas"], nvals=r["nvals"], rec2=r["rec2"],
                     c1_gt_ell=r["c1_gt_ell"], f0_plus_M=r["f0_plus_M"],
                     tau=r["tau"], f7_lt_c7=r["f7_lt_c7"], thm3=r["thm3"], nk_top=r["nk_top"])
                for (s, a, Y, r) in cands[:10]]}

    # ---- Stage 2: hill-climb from top seeds ----
    n_hc = 6 if quick else (60 if big else 16)
    hc_iters = 200 if quick else (2500 if big else 500)
    climbed = []
    for (s, a, Y, r) in cands[:n_hc]:
        res = hill_climb(a, Y, K8_LO, rng, iters=hc_iters)
        if res is not None:
            climbed.append(res)
            print(f"[stage2] climb from S={s:.12f} -> S={res['S']:.15f}", flush=True)
    # also climb from random l2 feasible points found during climbing
    climbed.sort(key=lambda t: -t["S"])
    out["stages"]["hillclimb"] = [
        dict(S=c["S"], a=c["a"], Y=c["Y"], ell=c["info"]["ell"], d=c["info"]["d"],
             q=c["info"]["q"], thetas=c["info"]["thetas"], nvals=c["info"]["nvals"],
             c1_gt_ell=c["info"]["c1_gt_ell"], f0_plus_M=c["info"]["f0_plus_M"],
             tau=c["info"]["tau"], f7_lt_c7=c["info"]["f7_lt_c7"], thm3=c["info"]["thm3"],
             nk_top=c["info"]["nk_top"])
        for c in climbed[:10]]

    all_cands = [(c["S"], c["a"], c["Y"]) for c in climbed] + \
                [(s, a, Y) for (s, a, Y, r) in cands[:20]]
    all_cands.sort(key=lambda t: -t[0])

    # ---- Stage 3: random multi-start l2 search (rejection sampling) ----
    n_rand = 300 if quick else (9000 if big else 1500)
    best_rand = []
    n_l2_rand = 0
    for _ in range(n_rand):
        a = [min(0.95, max(1e-5, x * math.exp(rng.uniform(-1.2, 1.2)))) for x in A_D]
        y2 = rng.uniform(0.88, 1.4)
        y1 = y2 - rng.uniform(0.002, 0.3)
        if y1 <= 0.02:
            continue
        Y = [y1, y2] + [y2 * rng.uniform(0.4, 1.0) for _ in range(M - 2)]
        r = evaluate(a, Y, K8_LO, n_grid=64)
        if r is not None and r["l2"] and r["thm3"]:
            n_l2_rand += 1
            best_rand.append((r["S"], a, Y))
    best_rand.sort(key=lambda t: -t[0])
    print(f"[stage3] random={n_rand} l2={n_l2_rand} "
          f"best={best_rand[0][0] if best_rand else float('nan'):.15f} "
          f"({time.time()-t0:.1f}s)", flush=True)
    out["stages"]["random"] = {
        "n_rand": n_rand, "n_l2": n_l2_rand,
        "top": [dict(S=s, a=a, Y=Y) for (s, a, Y) in best_rand[:10]]}
    all_cands += best_rand[:10]
    all_cands.sort(key=lambda t: -t[0])

    # ---- Stage 4: polish top-5 with fine hill-climb, then K-scan ----
    polished = []
    for (s, a, Y) in all_cands[:(15 if big else 5)]:
        res = hill_climb(a, Y, K8_LO, rng, iters=(300 if quick else (3000 if big else 800)), n_grid=128)
        if res is not None:
            polished.append(res)
    polished.sort(key=lambda t: -t["S"])
    out["stages"]["polished"] = [
        dict(S=c["S"], a=c["a"], Y=c["Y"], ell=c["info"]["ell"], d=c["info"]["d"],
             q=c["info"]["q"], M=c["info"]["M"], c=c["info"]["c"], f=c["info"]["f"],
             thetas=c["info"]["thetas"], nvals=c["info"]["nvals"],
             c1_gt_ell=c["info"]["c1_gt_ell"], f0_plus_M=c["info"]["f0_plus_M"],
             tau=c["info"]["tau"], f7_lt_c7=c["info"]["f7_lt_c7"], thm3=c["info"]["thm3"],
             nk_top=c["info"]["nk_top"])
        for c in polished[:(15 if big else 5)]]

    # K-scan on the best polished candidate (in-band stress behavior)
    ks = [K8_LO, 4.55, 4.57, 4.59, 4.61, 4.62, K7_HI * 0.9999]
    kscan = []
    if polished:
        best = polished[0]
        for K in ks:
            r = evaluate(best["a"], best["Y"], K, n_grid=128)
            if r is not None:
                kscan.append(dict(K=K, S=r["S"], l2=r["l2"], nvals=r["nvals"],
                                  thetas=r["thetas"], ell=r["ell"]))
                print(f"[stage4] K={K:.6f} S={r['S']:.15f} l2={r['l2']}", flush=True)
    out["stages"]["kscan_best"] = kscan

    out["elapsed_sec"] = time.time() - t0
    out["best_overall"] = (dict(S=polished[0]["S"], a=polished[0]["a"], Y=polished[0]["Y"])
                           if polished else None)
    (HERE / "b1_results.json").write_text(json.dumps(out, indent=1))
    print(f"done in {out['elapsed_sec']:.1f}s; best S at K8_LO = "
          f"{polished[0]['S'] if polished else float('nan'):.15f}", flush=True)


if __name__ == "__main__":
    main()
