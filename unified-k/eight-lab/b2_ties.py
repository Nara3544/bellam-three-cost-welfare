#!/usr/bin/env python3
"""Exact witness margins for adverse-threshold jumps under profit rises."""

from __future__ import annotations

from fractions import Fraction as Q

import b2_exact as be

ck = be.ck


def main():
    seller, tau, K = be.load_witness()
    a, x, P, d = seller.a, seller.Y[0], seller.P, seller.d
    s = 1 - x
    assert K * s > d
    print("strict activation K*s-d =", float(K * s - d))

    p = [Q(0)]
    for ai in a:
        p.append(p[-1] + ai)
    for i in range(2, 7):
        total = sum(
            (P[i - 1] / P[j]) * a[j - 1] ** 2 * (1 - P[i] / P[j]) / (s + x * p[j - 1])
            for j in range(1, i)
        )
        phi = d - K * x * (s + x * p[i]) * total
        assert phi > 0
        print("raw monotonicity margin Phi", i, "=", float(phi))

    U = [1 - P[i] * x for i in range(7)]
    env = ck.ExactCanonicalEnv(seller, K)
    values = []
    for u in U:
        lo, hi = env.n_interval(u, tol=Q(1, 10**20), max_splits=100)
        assert lo == hi
        values.append(lo)
    jumps = 0
    for i in range(1, 7):
        for r in range(i):
            assert values[r] < values[i]
            jumps += 1
    print("PASS strict n_K ordering for", jumps, "possible downward threshold jumps")
    print("n_K(U_i) floats =", [float(v) for v in values])

    eps = Q(1, 10**6)
    for j in range(6):
        Y = [x - eps if i <= j else x for i in range(7)]
        profile = ck.ExactSeller.from_aY(a, Y)
        theta = profile.theta_at(Q(1))
        idx = j + 1
        assert theta[idx][2] < idx
        assert theta[idx][0] < U[idx]
        profile_env = ck.ExactCanonicalEnv(profile, K)
        lo, hi, _ = profile_env.score_interval(tol=Q(1, 10**18), max_splits=400)
        assert hi < 1
        print(
            "rise after Y" + str(j + 1),
            "theta index", idx + 1,
            "r", theta[idx][2],
            "score interval", float(lo), float(hi),
            "width", float(hi - lo),
        )
    print("PASS exact representative rise scores at eps=1e-6")
    print("SCOPE: the analytic jump argument covers rise directions; pure ordered drops are not proved excluded here.")


if __name__ == "__main__":
    main()
