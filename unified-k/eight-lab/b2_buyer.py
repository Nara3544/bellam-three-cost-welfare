#!/usr/bin/env python3
"""Exact canonical argmax/tree buyer extraction and all-reserve audits."""

from __future__ import annotations

import argparse
from bisect import bisect_right
from fractions import Fraction as Q

import b2_exact as be

ck = be.ck


def argmax_up_to(env, t: Q, tol=Q(1, 10**20), max_splits=200):
    """Return an exact maximizer when every constant-regime segment is monotone."""
    seller = env.s
    if t <= seller.c[1]:
        return t
    best_u = env.v_act
    best_lo = best_hi = Q(0)
    if seller.c[1] > env.v_act:
        value = env.K - seller.d / seller.c[1]
        if value > best_lo:
            best_u, best_lo, best_hi = seller.c[1], value, value

    j_max = bisect_right(seller.c, t)
    if j_max >= seller.k:
        j_max = seller.k - 1
    while j_max >= 2 and seller.c[j_max - 1] >= t:
        j_max -= 1
    for j in range(2, j_max + 1):
        for uL, uR, mr in seller.subintervals(j):
            if uL >= t:
                break
            hi_end = min(uR, t)
            if hi_end <= uL:
                continue
            assert env._prove_psi_nondecreasing(j, uL, hi_end, mr)
            lo, hi = env._psi_interval_on_mr(hi_end, hi_end, mr, tol, max_splits)
            assert lo == hi
            if lo > best_lo:
                best_u, best_lo, best_hi = hi_end, lo, hi
    assert best_lo == best_hi
    return best_u


def extract_buyer(seller, K: Q):
    env = ck.ExactCanonicalEnv(seller, K)
    buyers = {Q(1): Q(1)}
    stack = [(Q(1), Q(1))]
    visited = 0
    while stack and visited < 4000:
        v, weight = stack.pop()
        visited += 1
        for idx, (threshold, _m, r) in enumerate(seller.theta_at(v)):
            if r < 0 or threshold <= env.v_act:
                continue
            i = idx + 1
            u = argmax_up_to(env, threshold)
            if u <= env.v_act:
                continue
            eu = seller.E(u)
            assert eu > 0
            child_weight = weight * seller.f[i] * (v - seller.c[i]) / eu
            buyers[u] = buyers.get(u, Q(0)) + child_weight
            if u > seller.c[1]:
                stack.append((u, child_weight))
    assert not stack
    return buyers, env


def score(seller, K: Q):
    env = ck.ExactCanonicalEnv(seller, K)
    lo, hi, _ = env.score_interval(tol=Q(1, 10**20), max_splits=200)
    assert lo == hi
    nlo, nhi = env.n_interval(seller.c[-1], tol=Q(1, 10**20), max_splits=200)
    assert nlo == nhi and nhi < 1 + K
    return lo


def audit(seller, buyer, label):
    result = ck.audit_primal_exact(seller.c, seller.f, buyer)
    print(label, "ratio =", be.enclosure(result["ratio"]))
    print(label, "odds =", be.enclosure(result["odds"]))
    print(label, "buyers/cuts/probes =", result["n_buyers"], result["n_cuts"], result["n_probes"])
    print(label, "best R float =", float(result["best_R"]))
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--baseline-only", action="store_true")
    args = parser.parse_args()

    base, tau_w, K_w = be.load_witness()
    buyer, _ = extract_buyer(base, K_w)
    result = audit(base, buyer, "baseline")
    assert result["ratio"] == tau_w
    print("PASS exact extractor reproduces the diagonal witness ratio")
    if args.baseline_only:
        return

    seller = be.candidate()
    lo = K_w
    hi = K_w + Q(1, 1000)
    assert score(seller, lo) < 1
    assert score(seller, hi) > 1
    for _ in range(48):
        mid = (lo + hi) / 2
        if score(seller, mid) > 1:
            hi = mid
        else:
            lo = mid
    env_lo = ck.ExactCanonicalEnv(seller, lo)
    env_hi = ck.ExactCanonicalEnv(seller, hi)
    nlo_lo, nlo_hi = env_lo.n_interval(seller.c[-1], tol=Q(1, 10**20), max_splits=200)
    nhi_lo, nhi_hi = env_hi.n_interval(seller.c[-1], tol=Q(1, 10**20), max_splits=200)
    assert nlo_lo == nlo_hi and nhi_lo == nhi_hi
    uniform_top_upper = nhi_hi / (1 + lo)
    assert uniform_top_upper < 1
    print("K star bracket floats =", float(lo), float(hi), "width =", float(hi - lo))
    print("gamma star bracket =", be.enclosure(lo / (1 + lo), 24), be.enclosure(hi / (1 + hi), 24))
    print("uniform N_top upper over bracket =", be.enclosure(uniform_top_upper, 24))
    K_probe = (lo + hi) / 2
    buyer, _ = extract_buyer(seller, K_probe)
    result = audit(seller, buyer, "candidate")
    print("candidate ratio minus witness =", float(result["ratio"] - tau_w))
    print("candidate ratio minus probe gamma =", float(result["ratio"] - K_probe / (1 + K_probe)))
    assert lo / (1 + lo) <= result["ratio"] <= hi / (1 + hi)
    assert lo / (1 + lo) > tau_w
    assert result["ratio"] > tau_w
    print("PASS one-high canonical root bracket and exact reserve ratio lie in the same interval")
    print("SCOPE: other high values and the unrestricted seller infimum are not certified.")


if __name__ == "__main__":
    main()
