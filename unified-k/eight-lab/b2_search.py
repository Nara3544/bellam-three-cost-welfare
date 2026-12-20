#!/usr/bin/env python3
"""Single-core search of exactly block-tied eight-cost profit strata."""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "breaker"))
import canonical_k as ck  # noqa: E402

M = 7


def load_reference():
    rec = json.loads((HERE / "b2_seed.json").read_text())
    return np.array(rec["a"], dtype=float), float(rec["x"]), float(rec["K"])


def pattern_from_bits(bits: str):
    """Encode 0 as a tie, 1 as a drop, and 2 as a rise at each adjacency."""
    assert len(bits) == M - 1 and set(bits) <= {"0", "1", "2"} and set(bits) != {"0"}
    blocks = [0]
    offsets = [0]
    for bit in bits:
        blocks.append(blocks[-1] + int(bit != "0"))
        offsets.append(offsets[-1] + {"0": 0, "1": 1, "2": -1}[bit])
    return blocks, offsets


def all_patterns():
    patterns = []
    for code in range(1, 3 ** (M - 1)):
        value = code
        chars = []
        for _ in range(M - 1):
            chars.append(str(value % 3))
            value //= 3
        patterns.append("".join(reversed(chars)))
    return patterns


def unpack(z, offsets, eps):
    a = 1.0 / (1.0 + np.exp(-np.clip(z[:M], -30.0, 30.0)))
    x = 1.0 / (1.0 + math.exp(-float(np.clip(z[M], -30.0, 30.0))))
    Y = [float(x * (1.0 - eps * off)) for off in offsets]
    return [float(v) for v in a], Y


def pack(a, x):
    vals = list(a) + [x]
    return np.array([math.log(v / (1.0 - v)) for v in vals], dtype=float)


def evaluate(z, offsets, eps, K, n_grid=64):
    a, Y = unpack(z, offsets, eps)
    seller = ck.float_seller_from_aY(a, Y)
    if seller is None:
        return None
    env = ck.FloatCanonicalEnv(seller, K, n_grid=n_grid)
    score, nvals, thetas = env.score()
    nk_top = env.n(seller[5][-1]) / (1.0 + K)
    return {
        "score": float(score),
        "nk_top": float(nk_top),
        "all_mono": bool(env._all_mono),
        "a": a,
        "Y": Y,
        "nvals": [float(v) for v in nvals],
        "thetas": [float(v) for v in thetas],
    }


def objective(z, offsets, eps, K, n_grid=64):
    if np.any(np.abs(z) > 25.0):
        return 100.0 + float(np.sum(np.maximum(np.abs(z) - 25.0, 0.0)))
    rec = evaluate(z, offsets, eps, K, n_grid)
    if rec is None or not math.isfinite(rec["score"]):
        return 100.0
    penalty = 20.0 * max(0.0, rec["nk_top"] - 1.0)
    return -rec["score"] + penalty


def optimize_start(a0, x0, offsets, eps, K, maxiter, n_grid=64):
    z0 = pack(a0, x0)
    if maxiter <= 0:
        rec = evaluate(z0, offsets, eps, K, n_grid)
        return z0, rec
    n = len(z0)
    simplex = np.tile(z0, (n + 1, 1))
    for i in range(n):
        simplex[i + 1, i] += 0.08 if i < M else 0.04
    res = minimize(
        objective,
        z0,
        args=(offsets, eps, K, n_grid),
        method="Nelder-Mead",
        options={
            "maxiter": maxiter,
            "maxfev": maxiter * 2,
            "xatol": 2e-9,
            "fatol": 2e-12,
            "initial_simplex": simplex,
        },
    )
    rec = evaluate(res.x, offsets, eps, K, 128)
    return res.x, rec


def public_record(rec, bits, eps, K, elapsed):
    if rec is None:
        return None
    return {
        "bits": bits,
        "eps": eps,
        "K": K,
        "score": rec["score"],
        "nk_top": rec["nk_top"],
        "all_mono": rec["all_mono"],
        "a": rec["a"],
        "Y": rec["Y"],
        "elapsed_sec": elapsed,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--bits", help="six adjacency signs (0=tie, 1=drop, 2=rise); default scans all 728")
    parser.add_argument("--kind", choices=("all", "drops", "rises", "mixed"), default="all")
    parser.add_argument("--eps", type=float, help="fixed profit drop per strict boundary")
    parser.add_argument("--maxiter", type=int, default=220)
    parser.add_argument("--restarts", type=int, default=1)
    parser.add_argument("--seconds", type=float, default=600.0)
    parser.add_argument("--top", type=int, default=12)
    parser.add_argument("--screen-top", type=int, default=0, help="optimize only the top initial jobs")
    args = parser.parse_args()

    np.seterr(all="ignore")
    a_ref, x_ref, K = load_reference()
    if args.bits:
        patterns = [args.bits]
    else:
        patterns = all_patterns()
        if args.kind == "drops":
            patterns = [bits for bits in patterns if "2" not in bits]
        elif args.kind == "rises":
            patterns = [bits for bits in patterns if "2" in bits and "1" not in bits]
        elif args.kind == "mixed":
            patterns = [bits for bits in patterns if "1" in bits and "2" in bits]
    scales = [args.eps] if args.eps is not None else [0.01, 0.002, 0.0005, 0.0001, 0.00002]
    start_time = time.monotonic()
    best = []
    evaluated = 0
    screened = 0
    stopped = False
    jobs = [(bits, eps) for bits in patterns for eps in scales]
    if args.screen_top:
        ranked = []
        for bits, eps in jobs:
            _, offsets = pattern_from_bits(bits)
            rec = evaluate(pack(a_ref, x_ref), offsets, eps, K, 64)
            screened += 1
            if rec is not None:
                ranked.append((rec["score"], bits, eps))
        ranked.sort(reverse=True)
        jobs = [(bits, eps) for _score, bits, eps in ranked[: args.screen_top]]

    baseline_seller = ck.float_seller_from_aY(list(a_ref), [x_ref] * M)
    baseline_env = ck.FloatCanonicalEnv(baseline_seller, K, n_grid=128)
    print(json.dumps({
        "event": "baseline",
        "K": K,
        "score": baseline_env.score()[0],
        "nk_top": baseline_env.n(baseline_seller[5][-1]) / (1.0 + K),
        "all_mono": baseline_env._all_mono,
    }), flush=True)

    for bits, eps in jobs:
        if time.monotonic() - start_time > args.seconds:
            stopped = True
            break
        _, offsets = pattern_from_bits(bits)
        local_best = None
        for restart in range(args.restarts):
            if time.monotonic() - start_time > args.seconds:
                stopped = True
                break
            if restart == 0:
                a0, x0 = a_ref.copy(), x_ref
            else:
                rng = np.random.default_rng(20261220 + restart + int(bits, 3) * 101)
                a0 = np.clip(a_ref * np.exp(rng.normal(0.0, 0.08, M)), 0.005, 0.5)
                x0 = float(np.clip(x_ref + rng.normal(0.0, 0.002), 0.5, 0.99))
            z, rec = optimize_start(a0, x0, offsets, eps, K, args.maxiter)
            evaluated += 1
            if rec is not None and (local_best is None or rec["score"] > local_best["score"]):
                local_best = rec
        if local_best is not None:
            item = public_record(local_best, bits, eps, K, time.monotonic() - start_time)
            best.append(item)
            best.sort(key=lambda row: row["score"], reverse=True)
            best = best[: args.top]
            if any(item is row for row in best):
                print(json.dumps({"event": "candidate", **item}), flush=True)
        if stopped:
            break

    print(json.dumps({
        "event": "summary",
        "evaluated": evaluated,
        "screened": screened,
        "elapsed_sec": time.monotonic() - start_time,
        "stopped": stopped,
        "best": best,
    }), flush=True)


if __name__ == "__main__":
    main()
