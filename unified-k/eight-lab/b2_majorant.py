#!/usr/bin/env python3
"""Deterministic off-witness exact checks of C3's ordered majorant."""

from __future__ import annotations

import random
from fractions import Fraction as Q

import b2_exact as be
from c3_ordered_majorant import ForcedMajorant, check_hypotheses

ck = be.ck


def main():
    rng = random.Random(20261220)
    _, _, K0 = be.load_witness()
    checked = 0
    profiles = 0
    attempts = 0
    min_slope_ratio = None
    while profiles < 32 and attempts < 1000:
        attempts += 1
        a = [Q(rng.randint(5000, 250000), 10**6) for _ in range(7)]
        x = Q(rng.randint(500000, 950000), 10**6)
        ratios = [Q(rng.randint(650000, 1000000), 10**6) for _ in range(6)]
        Y = [x]
        for ratio in ratios:
            Y.append(Y[-1] * ratio)
        try:
            seller = ck.ExactSeller.from_aY(a, Y)
        except AssertionError:
            continue
        K = K0 if profiles % 2 == 0 else Q(8)
        ok, _ = check_hypotheses(seller, K)
        if not ok:
            continue
        majorant = ForcedMajorant(seller, K)
        delta = Q(1, 1000)
        f1 = ForcedMajorant(seller, K + delta).F
        f2 = ForcedMajorant(seller, K + 2 * delta).F
        beta = (f1 - majorant.F) / delta
        assert f2 == majorant.F + 2 * (f1 - majorant.F)
        qS = seller.q * sum(ai * yi for ai, yi in zip(seller.a, seller.Y))
        assert beta > 0 and beta >= qS
        slope_ratio = beta / qS
        if min_slope_ratio is None or slope_ratio < min_slope_ratio:
            min_slope_ratio = slope_ratio
        env = ck.ExactCanonicalEnv(seller, K)
        s = 1 - seller.Y[0]
        points = set(seller.c[1:])
        points.update((seller.c[i - 1] + seller.c[i]) / 2 for i in range(1, 8))
        points.update(1 - seller.P[i] * seller.Y[i] for i in range(7))
        for v in points:
            if v < s or v > seller.c[-1]:
                continue
            _lo, hi = env.n_interval(v, tol=Q(1, 10**12), max_splits=100)
            assert hi <= majorant.h(v), (profiles, float(v), float(hi), float(majorant.h(v)))
            checked += 1
        profiles += 1
    assert profiles == 32
    print("PASS in-domain random ordered majorant checks:", profiles, "profiles,", checked,
          "exact point intervals; attempts", attempts)
    print("PASS exact affine-slope checks; minimum beta/(q*sum W) =", float(min_slope_ratio))
    print("SCOPE: deterministic point checks, not a substitute for C3's induction proof.")


if __name__ == "__main__":
    main()
