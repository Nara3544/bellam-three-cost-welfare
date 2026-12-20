#!/usr/bin/env python3
"""B1 search stage 3: massive multi-restart annealing hill-climb in the l=2 family.

Reuses b1_search.evaluate (float engine). Annealing accepts temporary pattern
violations / score drops to cross pattern boundaries; tracks the best l=2-feasible
config. Runs at K = K_D^(8) lower bracket and at mid-band K = 4.60, then K-scans
the top candidates across the inductive band (K_D^(8), K_D^(7)).

Run: python3 b1_search3.py [--quick]
Writes: b1_results3.json
"""
from __future__ import annotations

import json
import math
import random
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "breaker"))
from b1_search import evaluate, A_D, X_D, K8_LO, K7_HI, M  # noqa: E402


def anneal(a0, Y0, K, rng, iters, T0=0.05, n_grid=96):
    cur = evaluate(a0, Y0, K, n_grid)
    if cur is None:
        return None
    curS = cur["S"] if cur["l2"] else cur["S"] - 2.0 * cur.get("viol", 1)
    best = dict(cur) if cur["l2"] else None
    best_a, best_Y = list(a0), list(Y0)
    ca, cY = list(a0), list(Y0)
    for it in range(iters):
        T = T0 * (1 - it / iters) ** 2 + 1e-4
        i = rng.randrange(M)
        na, nY = list(ca), list(cY)
        if rng.random() < 0.5:
            na[i] = min(0.97, max(1e-6, na[i] * math.exp(rng.uniform(-T, T) * 3)))
        else:
            nY[i] = max(1e-4, nY[i] * math.exp(rng.uniform(-T, T) * 3))
        r = evaluate(na, nY, K, n_grid)
        if r is None:
            continue
        rS = r["S"] if r["l2"] else r["S"] - 2.0
        if rS >= curS or rng.random() < math.exp((rS - curS) / max(T, 1e-9)):
            ca, cY, curS = na, nY, rS
            cur = r
        if r["l2"] and (best is None or r["S"] > best["S"]):
            best = dict(r)
            best_a, best_Y = list(na), list(nY)
    if best is None:
        return None
    return dict(S=best["S"], a=best_a, Y=best_Y, info=best)


def random_l2_start(rng):
    for _ in range(300):
        a = [min(0.95, max(1e-5, x * math.exp(rng.uniform(-1.5, 1.5)))) for x in A_D]
        y2 = rng.uniform(0.88, 1.35)
        y1 = y2 - rng.uniform(0.002, 0.30)
        if y1 <= 0.02:
            continue
        mode = rng.random()
        if mode < 0.5:
            ratios = sorted([rng.uniform(0.45, 1.0) for _ in range(M - 2)], reverse=True)
        else:
            ratios = [rng.uniform(0.45, 1.0) for _ in range(M - 2)]
        Y = [y1, y2] + [y2 * r for r in ratios]
        r = evaluate(a, Y, K8_LO, n_grid=64)
        if r is not None and r["l2"]:
            return a, Y
    return None


def main():
    quick = "--quick" in sys.argv
    rng = random.Random(31337)
    t0 = time.time()
    out = {"runs": []}

    n_restarts = 20 if quick else 120
    iters = 300 if quick else 1500
    for target_K, kname in [(K8_LO, "K8_LO"), (4.60, "K_mid_4.60")]:
        bests = []
        for rs in range(n_restarts):
            start = random_l2_start(rng)
            if start is None:
                continue
            res = anneal(start[0], start[1], target_K, rng, iters)
            if res is not None:
                bests.append(res)
        bests.sort(key=lambda r: -r["S"])
        print(f"[{kname}] restarts={n_restarts} best={bests[0]['S'] if bests else float('nan'):.15f} "
              f"({time.time()-t0:.1f}s)", flush=True)
        for b in bests[:8]:
            out["runs"].append(dict(kname=kname, K=target_K, S=b["S"], a=b["a"], Y=b["Y"],
                                    ell=b["info"]["ell"], d=b["info"]["d"], q=b["info"]["q"],
                                    nvals=b["info"]["nvals"], thetas=b["info"]["thetas"],
                                    c1_gt_ell=b["info"]["c1_gt_ell"],
                                    f0_plus_M=b["info"]["f0_plus_M"], tau=b["info"]["tau"],
                                    f7_lt_c7=b["info"]["f7_lt_c7"]))

    # K-scan of the overall top-6 distinct candidates
    allr = sorted(out["runs"], key=lambda r: -r["S"])
    seen = set()
    top = []
    for r in allr:
        key = (tuple(round(x, 10) for x in r["a"]), tuple(round(x, 10) for x in r["Y"]))
        if key not in seen:
            seen.add(key)
            top.append(r)
        if len(top) >= 6:
            break
    ks = [K8_LO, 4.55, 4.58, 4.60, 4.62, K7_HI - 1e-6]
    scans = []
    for r in top:
        row = {"a": r["a"], "Y": r["Y"], "S_at_optK": r["S"], "kname": r["kname"], "scan": []}
        for K in ks:
            e = evaluate(r["a"], r["Y"], K, n_grid=128)
            if e is not None:
                row["scan"].append(dict(K=K, S=e["S"], l2=e["l2"]))
        scans.append(row)
        print(f"[kscan] src={r['kname']} S_opt={r['S']:.12f} -> " +
              " ".join(f"K={s['K']:.4f}:{s['S']:.6f}{'' if s['l2'] else '(not-l2)'}"
                       for s in row["scan"]), flush=True)
    out["kscans"] = scans
    out["elapsed_sec"] = time.time() - t0
    (HERE / "b1_results3.json").write_text(json.dumps(out, indent=1))
    print(f"done in {out['elapsed_sec']:.1f}s", flush=True)


if __name__ == "__main__":
    main()
