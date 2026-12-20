#!/usr/bin/env python3
"""Exact adverse-tie canonical checks for the best B2 pure-drop candidate."""

from __future__ import annotations

import json
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "breaker"))
import canonical_k as ck  # noqa: E402

D = 10**12
EPS = Q(1, 50000)
A_FLOAT = [
    0.047607447181201745,
    0.059843887727475314,
    0.06920129335988556,
    0.07606259059555519,
    0.08134676644310977,
    0.0857665435981816,
    0.08980017998572798,
]
X_FLOAT = 0.9166790681447651


def enclosure(value: Q, digits=18):
    scale = 10**digits
    lo = value.numerator * scale // value.denominator
    hi = -(-value.numerator * scale // value.denominator)
    return f"[{Q(lo, scale)}, {Q(hi, scale)}]"


def load_witness():
    data = json.loads((ROOT / "breaker/witnesses_k8_9_10.json").read_text())
    rec = data["exact_verified_witnesses"]["8"]
    a = [Q(n, rec["denom"]) for n in rec["a_num"]]
    x = Q(rec["x_num"], rec["denom"])
    seller = ck.ExactSeller.from_aY(a, [x] * 7)
    B, L, tau, K, count = seller.staircase_stats()
    assert count == 65
    return seller, tau, K


def candidate():
    a = [Q(round(v * D), D) for v in A_FLOAT]
    x = Q(round(X_FLOAT * D), D)
    Y = [x] * 6 + [x * (1 - EPS)]
    return ck.ExactSeller.from_aY(a, Y)


def main():
    start = time.monotonic()
    base, tau_w, K_w = load_witness()
    seller = candidate()
    assert seller.is_ordered_Y()
    assert list(seller.Y[:6]) == [seller.Y[0]] * 6
    assert seller.Y[5] > seller.Y[6]

    print("candidate a =", [str(v) for v in seller.a])
    print("candidate x =", seller.Y[0], "eps =", EPS, "Y7 =", seller.Y[6])
    print("witness tau =", enclosure(tau_w), "K float =", float(K_w))

    theta = seller.theta_at(Q(1))
    U = [1 - seller.P[i] * seller.Y[i] for i in range(7)]
    assert all(row[0] == U[i] and row[2] >= 0 for i, row in enumerate(theta))
    env = ck.ExactCanonicalEnv(seller, K_w)
    slo, shi, terms = env.score_interval(tol=Q(1, 10**20), max_splits=400)
    nlo, nhi = env.n_interval(seller.c[-1], tol=Q(1, 10**20), max_splits=400)
    print("candidate high score interval =", enclosure(slo), enclosure(shi), "width =", float(shi - slo))
    print("candidate N_top interval =", enclosure(nlo / (1 + K_w)), enclosure(nhi / (1 + K_w)))
    assert slo == shi
    assert slo < 1
    assert nlo == nhi and nhi < 1 + K_w
    print("PASS exact adverse thresholds, high score < 1, and N_top < 1 at K_w")
    print("SCOPE: this is the canonical test for low values <= c_7 plus the single high value 1;")
    print("       it does not check other high values or bound the unrestricted seller infimum.")

    base_env = ck.ExactCanonicalEnv(base, K_w)
    blo, bhi, _ = base_env.score_interval(tol=Q(1, 10**20), max_splits=100)
    assert blo == bhi == 1
    print("baseline minus candidate high score =", float(blo - slo))

    print("elapsed_sec =", time.monotonic() - start)


if __name__ == "__main__":
    main()
