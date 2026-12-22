#!/usr/bin/env python3
"""Floating search for the case; evidence only, with feasibility filtering."""
import argparse
import json
import time

import numpy as np
from scipy.optimize import minimize

T = 448146 / 100000
N = 6
np.seterr(all="ignore")


def unpack(x):
    b = 1 / (1 + np.exp(x[0]))
    r = 1 / (1 + np.exp(-x[1]))
    w = b * r
    t = 1 + np.exp(x[2])
    a = 1 / (1 + np.exp(-x[3:3 + N]))
    Y = (1 - b) * np.exp(-0.1 * np.cumsum(x[3 + N:3 + 2 * N] ** 2))
    P = np.r_[1.0, np.cumprod(1 - a)]
    q = P[-1]
    S = np.r_[0.0, np.cumsum(a * Y)]
    R = S[-1]
    m = 1 / q - 1 - R + w
    s = 1 - Y[0]
    return b, s, w, t, a, Y, P, q, S, R, m


def constraints(x):
    b, s, w, t, a, Y, P, q, S, R, m = unpack(x)
    A = 1 - w / s
    return np.array((
        b - w, s - b, T * (b - w) - m,
        q * (1 - w / b) - 69 / 200,
        1 / q - (T + 1) / T,
        (T + 1) * R - 1 / q,
        T * A * b - t * m,
        m, 1 - q, s,
    ))


def raw_value(x):
    b, s, w, t, a, Y, P, q, S, R, m = unpack(x)
    A = 1 - w / s
    kappa = 2 * (1 - t ** -0.5)
    U = 1 - P[:-1] * Y
    z = T * A * U / m
    phi = np.maximum(0, z - t) * kappa / t
    beta = (T * (1 - Y + S[:-1] - w) - m + T * w * phi) / (U - w)
    return q * np.dot(a * Y, beta)


def objective(x):
    value = raw_value(x)
    penalty = sum(min(0.0, float(v)) for v in constraints(x))
    if not np.isfinite(value) or abs(value) > 1e6:
        return -1e6 + penalty
    return value + 20 * penalty


def details(x):
    b, s, w, t, a, Y, P, q, S, R, m = unpack(x)
    Y1 = Y[0]
    A = 1 - w / s
    kappa = 2 * (1 - t ** -0.5)
    U = 1 - P[:-1] * Y
    z = T * A * U / m
    phi = np.maximum(0, z - t) * kappa / t
    beta = (T * (1 - Y + S[:-1] - w) - m + T * w * phi) / (U - w)
    e = T * T * w * kappa * A / (m * t)
    d = m + T * w * kappa - e * w
    beta2 = T + e + (T * (S[:-1] - Y * (1 - P[:-1])) - d) / (U - w)
    cons = constraints(x)
    return {
        "F": float(raw_value(x)),
        "minimum_constraint_margin": float(np.min(cons)),
        "feasible_float": bool(np.all(cons >= -1e-9)),
        "identity_max_abs_error": float(np.max(np.abs(beta - beta2))),
        "all_z_ge_t": bool(np.all(z >= t)),
        "b": float(b), "s": float(s), "w": float(w), "t": float(t),
        "q": float(q), "m": float(m), "Y1": float(Y1), "R": float(R),
        "a": [float(v) for v in a], "Y": [float(v) for v in Y],
        "P": [float(v) for v in P], "S": [float(v) for v in S],
        "q_times_one_minus_w_over_s": float(q * (1 - w / s)),
        "m_upper_relaxed": float(T * (s - w)),
        "C": float(1 / q), "C_lower": float((T + 1) / T),
        "R_lower": float(1 / q / (T + 1)),
        "t_upper_original": float(T * A * b / m),
        "t_upper_relaxed": float(T * (s - w) / m),
        "AMGM_R_upper": float(Y1 * N * (1 - q ** (1 / N))),
        "AMGM_m_lower": float(1 / q - 1 + w - Y1 * N * (1 - q ** (1 / N))),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--seconds", type=float, default=8.0)
    parser.add_argument("--output")
    args = parser.parse_args()
    known = np.array([
        2.3594569523263975, -3.4441641093280047, -0.47098757955583725,
        -2.8637257514916787, -2.579300450681218, -2.4088455237092083,
        -2.301882075914813, -2.228133955878523, -2.170498598675764,
        0, 0, 0, 0, 0, 0,
    ])
    best_value = -np.inf
    best_x = None
    starts = 0
    begin = time.time()
    while starts == 0 or time.time() - begin < args.seconds:
        if starts == 0:
            initial = known.copy()
        else:
            rng = np.random.default_rng(starts)
            initial = np.r_[
                2.4 + rng.normal() * 0.3, -3.0 + rng.normal() * 0.5,
                rng.normal() * 0.5,
                np.log(0.55 / N) + rng.normal(size=N) * 0.3,
                np.abs(rng.normal(size=N)) * 0.3 * (starts % 2),
            ]
        x = initial
        for _ in range(3):
            x = minimize(lambda z: -objective(z), x, method="L-BFGS-B",
                         options={"maxiter": 200, "ftol": 1e-15}).x
        info = details(x)
        if info["feasible_float"] and info["F"] > best_value:
            best_value, best_x = info["F"], x.copy()
        starts += 1
    if best_x is None:
        raise RuntimeError("no feasible floating point found")
    result = details(best_x)
    result.update({
        "status": "floating evidence, not a proof",
        "starts": starts,
        "elapsed_seconds": time.time() - begin,
        "x": [float(v) for v in best_x],
    })
    text = json.dumps(result, indent=2, sort_keys=True)
    print(text)
    if args.output:
        with open(args.output, "w", encoding="utf-8") as handle:
            handle.write(text + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
