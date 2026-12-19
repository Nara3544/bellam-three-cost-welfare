#!/usr/bin/env python3
"""Standalone pure-stdlib exact rational verifier for k=8, 9, 10 staircase witnesses.

Uses ONLY Python standard library (fractions.Fraction, json, pathlib) -- zero floats,
zero numpy/scipy. Run with assertions enabled (never -O).
"""

from __future__ import annotations

import json
import sys
from fractions import Fraction as Q
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled (never -O)")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import canonical_k as ck  # noqa: E402


def main() -> None:
    data = json.loads((HERE / "witnesses_k8_9_10.json").read_text())
    for ks in ("8", "9", "10"):
        rec = data["exact_verified_witnesses"][ks]
        k = rec["k"]
        denom = rec["denom"]
        a_q = [Q(n, denom) for n in rec["a_num"]]
        x_q = Q(rec["x_num"], denom)
        s_q = 1 - x_q
        assert s_q == Q(rec["s_num"], denom)
        assert all(aq == Q(s) for aq, s in zip(a_q, rec["a_str"]))
        assert x_q == Q(rec["x_str"]) and s_q == Q(rec["s_str"])
        assert len(a_q) == k - 1
        assert all(0 < ai < 1 for ai in a_q) and 0 < x_q < 1

        seller = ck.ExactSeller.from_aY(a_q, [x_q] * (k - 1))
        B, L, tau_q, K_q, n_buyers = seller.staircase_stats()
        assert n_buyers == 1 + 2 ** (k - 2) == rec["buyer_support_size"]

        tau_lo = Q(rec["tau_upper_lo_str"])
        tau_hi = Q(rec["tau_upper_hi_str"])
        K_lo = Q(rec["K_upper_lo_str"])
        K_hi = Q(rec["K_upper_hi_str"])
        assert tau_lo <= tau_q < tau_hi
        assert K_lo <= K_q < K_hi

        # Exact canonical score == 1
        env = ck.ExactCanonicalEnv(seller, K_q)
        slo, shi, _ = env.score_interval(tol=Q(1, 10**20), max_splits=50)
        assert slo == shi == 1

        # Independent primal audit across ALL exact reserve breakpoints, midpoints, and tail
        tree = seller.staircase_tree()
        pr = ck.audit_primal_exact(seller.c, seller.f, tree)
        assert pr["ratio"] == tau_q
        assert pr["odds"] == K_q
        assert pr["best_R"] == 0
        assert pr["n_cuts"] == rec["primal_cuts"]
        assert pr["n_probes"] == rec["primal_probes"]
        # Strict uniform inequality W_R < tau_hi * FB for EVERY reserve probe
        FB = pr["FB"]
        assert all(w < tau_hi * FB for w in pr["W_vals"])
        assert all(w * (1 + K_hi) < K_hi * FB for w in pr["W_vals"])

        print(
            f"PASS k={k}: buyers={n_buyers}, cuts={pr['n_cuts']}, probes={pr['n_probes']}, "
            f"best_R=0, canonical=[1,1], tau in [{tau_lo}, {tau_hi}), K in [{K_lo}, {K_hi})"
        )


if __name__ == "__main__":
    main()
