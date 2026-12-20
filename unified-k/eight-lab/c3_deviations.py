#!/usr/bin/env python3
"""C3 deviation battery: the ordered-k8 necessary test on targeted profiles.

For each targeted deviation from the exact k = 8 staircase witness we compute,
in zero-float exact rational arithmetic:

  * the true adverse-tie canonical high score J_K (zero-width interval when the
    exact engine's monotonicity shortcut applies),
  * the unrelaxed forced majorant F (c3_ordered_majorant.py),
  * the verdict of the necessary test:
        EXCLUDED     F <= 1  => no strict failure at this profile and K,
                     under every well-defined tie rule;
        SURVIVES     F > 1   => the necessary test does not exclude this point
                     (the majorant is too loose here; NOT evidence of failure);
        OUT-OF-SCOPE ordered/active hypotheses fail (bypass or inactive).

Interval-in-K upgrade (exact): for a fixed profile F(K) is EXACTLY AFFINE in K,
because the majorant recurrence is affine in K with profile-fixed coefficients.
We compute alpha, beta with F(K) = alpha + beta*K from two exact evaluations,
verify the affine identity at a third K exactly, and report beta's exact sign.
When beta > 0 and F(K_top) <= 1, the profile is excluded for EVERY K in the
activation region [d/s, K_top] at once (F increasing, activation easier at
larger K), not just at the tested points.  This is the interval form of the
C3 necessary test.

K is tested at the exact witness bracket endpoints K_lo, K_hi (width 10^-16)
and the witness odds K_w.  Every in-scope point asserts J_K <= F.

Bypass contrast points (lowering Y_1 below Y_2, or dropping a middle Y_i
alone) are reported separately: they are outside the ordered test's scope,
the hypothesis checker must catch them, and their exact scores quantify the
bypass-side penalty at the witness (see C3.md, challenge to
wave3/teamC_breaker/C1_REASSESSMENT.md section 4).

Run with assertions enabled.  Single core; no sweeps: a fixed battery of
O(50) exact point evaluations, each well under one second.
"""

from __future__ import annotations

import sys
import time
from fractions import Fraction as Q
from pathlib import Path

if not __debug__:
    raise RuntimeError("c3 scripts must run with assertions enabled (never -O)")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "breaker"))
import canonical_k as ck  # noqa: E402
from c3_ordered_majorant import (  # noqa: E402
    ForcedMajorant,
    check_hypotheses,
    load_k8_witness,
    necessary_test,
)


def build_profiles(w):
    """Targeted deviations from the k=8 witness (exact rationals).

    Ordered profiles keep Y nonincreasing; scope-breaking profiles are kept
    deliberately to demonstrate the hypothesis checker.
    """
    a, x = w["a"], w["x"]
    ordered = []
    breaking = []

    def tail_drop(i, eps):
        """Lower Y_i..Y_7 by eps: stays ordered (nonincreasing preserved)."""
        return [x] * (i - 1) + [x - eps] * (8 - i)

    ordered.append(("diagonal (witness)", [x] * 7))
    for eps in (Q(1, 100), Q(1, 1000), Q(1, 10000)):
        ordered.append((f"tail drop from 7, eps={eps}", tail_drop(7, eps)))
    for eps in (Q(1, 100), Q(1, 1000)):
        ordered.append((f"tail drop from 4, eps={eps}", tail_drop(4, eps)))
    ordered.append(("tail drop from 2, eps=1/1000", tail_drop(2, Q(1, 1000))))
    for eps in (Q(1, 1000), Q(1, 10000)):
        ordered.append((f"head raise Y1 += {eps}", [x + eps] + [x] * 6))
    ordered.append(("two-step tail drop Y6,Y7 -= 1/1000",
                    [x] * 5 + [x - Q(1, 1000)] * 2))
    e = Q(1, 1000)
    ordered.append(("partial ties [x,x,x-e,x-e,x-2e,x-2e,x-3e]",
                    [x, x, x - e, x - e, x - 2 * e, x - 2 * e, x - 3 * e]))
    ordered.append(("tail scale Y5..Y7 *= (1 - 1/1000)",
                    [x] * 4 + [x * Q(999, 1000)] * 3))
    for idx, delta in ((2, Q(1, 1000)), (2, -Q(1, 1000)), (5, Q(1, 1000))):
        a2 = list(a)
        a2[idx] += delta
        ordered.append((f"hazard a{idx+1} {'+' if delta > 0 else '-'} 1/1000 (Y fixed)",
                        ("a", a2, [x] * 7)))
    # Cost-preserving hazard moves: keep all costs c fixed, perturb a_3,
    # rebuild masses; Y derived.  Ordering re-checked exactly by the tester.
    base = ck.ExactSeller.from_aY(a, [x] * 7)
    for delta, bucket in ((Q(1, 1000), breaking), (-Q(1, 1000), ordered)):
        a2 = list(a)
        a2[2] += delta
        P = [Q(1)]
        for ai in a2:
            P.append(P[-1] * (1 - ai))
        q2 = P[-1]
        F = [q2 / Pi for Pi in P]
        f2 = [F[0]] + [F[i] - F[i - 1] for i in range(1, 8)]
        if all(fi > 0 for fi in f2):
            bucket.append((f"cost-preserving a3 {'+' if delta > 0 else '-'} 1/1000",
                           ("cf", list(base.c), f2)))
    # Deliberate scope-breakers (hypothesis checker must catch these).
    breaking.append(("mid drop Y4 alone -= 1/1000 (breaks order)",
                     [x] * 3 + [x - Q(1, 1000)] + [x] * 3))
    return ordered, breaking


def make_seller(spec, w):
    if isinstance(spec, tuple) and spec[0] == "a":
        return ck.ExactSeller.from_aY(spec[1], spec[2])
    if isinstance(spec, tuple) and spec[0] == "cf":
        return ck.ExactSeller.from_cf(spec[1], spec[2])
    return ck.ExactSeller.from_aY(w["a"], spec)


def affine_F(seller, K1, K2):
    """Exact alpha, beta with F(K) = alpha + beta*K (F is exactly affine in K)."""
    F1 = ForcedMajorant(seller, K1).F
    F2 = ForcedMajorant(seller, K2).F
    beta = (F2 - F1) / (K2 - K1)
    alpha = F1 - beta * K1
    return alpha, beta


def main() -> None:
    w = load_k8_witness()
    K_lo, K_w, K_hi = w["K_lo"], w["K_w"], w["K_hi"]
    ordered, breaking = build_profiles(w)

    print(f"C3 ordered-k8 necessary test: {len(ordered)} ordered + {len(breaking)} scope-breaking profiles")
    print(f"witness K_w = {float(K_w):.17g}, bracket width = {float(K_hi - K_lo):.1e}, s = {float(w['s']):.12f}")
    header = f"{'profile':46s} {'J_K@K_w (exact)':>20s} {'F@K_hi (exact)':>20s} {'beta sign':>10s} {'verdict@K_hi':14s}"
    print(header)
    print("-" * len(header))
    t0 = time.time()
    n_excl = n_surv = n_oos = 0
    min_beta = None
    for name, spec in ordered + breaking:
        try:
            seller = make_seller(spec, w)
        except AssertionError as e:
            print(f"{name:46s} invalid profile: {e}")
            n_oos += 1
            continue
        ok, reasons = check_hypotheses(seller, K_w)
        # Exact affinity of F in K, verified at three points.
        alpha, beta = affine_F(seller, K_lo, K_hi)
        F_mid = ForcedMajorant(seller, K_w).F
        assert alpha + beta * K_w == F_mid, "F not affine in K exactly"
        if min_beta is None or beta < min_beta:
            min_beta = beta
        res = necessary_test(seller, K_hi)
        J_str = f"{float(res['J_lo']):.12f}" + (" (zw)" if res["J_lo"] == res["J_hi"] else " (!)")
        F_str = f"{float(res['F']):.12f}"
        b_str = "+" if beta > 0 else ("0" if beta == 0 else "-")
        if ok:
            b = u = slope = Q(0)
            model = ForcedMajorant(seller, K_hi)
            for a, D, Z, W in zip(seller.a, model.D, model.Z, model.W):
                assert 0 <= b < D and u >= b / D
                slope += W * (1 + u - b / D)
                u += a * (1 - b / Z)
                b = (1 - a) * b + a * Z
            assert beta == seller.q * slope >= seller.q * model.S > 0
            # Interval verdict: beta > 0 and F(K_hi) <= 1 excludes all K in [d/s, K_hi].
            if beta > 0 and res["F"] <= 1:
                verdict = "EXCLUDED-ALL"
            elif res["F"] <= 1:
                verdict = "EXCLUDED@K_hi"
            else:
                verdict = "SURVIVES"
            assert res["J_hi"] <= res["F"]
        else:
            verdict = "OUT-OF-SCOPE"
        print(f"{name:46s} {J_str:>20s} {F_str:>20s} {b_str:>10s} {verdict:14s}")
        if verdict.startswith("EXCLUDED"):
            n_excl += 1
        elif verdict == "SURVIVES":
            n_surv += 1
        else:
            n_oos += 1
            for r in reasons[:2]:
                print(f"{'':46s}   reason: {r}")
    t1 = time.time()
    print("-" * len(header))
    print(f"totals: EXCLUDED={n_excl}  SURVIVES={n_surv}  OUT-OF-SCOPE/invalid={n_oos}")
    print(f"min exact F-slope beta over battery = {float(min_beta):.6f} (> 0: F increasing in K)")
    assert min_beta > 0
    print(f"elapsed {t1 - t0:.1f}s single core")

    # Per-K consistency across the witness bracket (exact comparisons).
    print("\nBracket consistency (exact): verdicts identical at K_lo, K_w, K_hi for every profile:")
    consistent = True
    for name, spec in ordered:
        seller = make_seller(spec, w)
        verdicts = set()
        for K in (K_lo, K_w, K_hi):
            res = necessary_test(seller, K)
            ok, _ = check_hypotheses(seller, K)
            verdicts.add((ok, res["F"] <= 1))
        if len(verdicts) != 1:
            consistent = False
            print(f"  INCONSISTENT: {name}: {verdicts}")
    print(f"  {'all consistent' if consistent else 'MISMATCH FOUND'}")
    assert consistent

    # Bypass contrast (out of ordered scope): exact scores quantify the penalty.
    print("\nBypass contrast (OUT-OF-SCOPE for the ordered test; exact scores only):")
    x = w["x"]
    for eps in (Q(1, 1000), Q(1, 10**6)):
        seller = ck.ExactSeller.from_aY(w["a"], [x - eps] + [x] * 6)
        assert seller.has_bypass_at_1()
        res = necessary_test(seller, K_w)
        print(
            f"  lower Y1 by {float(eps):.0e} (K_w): bypass=True "
            f"J = [{float(res['J_lo']):.12f},{float(res['J_hi']):.12f}] "
            f"verdict {res['verdict']}"
        )
    print("c3_deviations: DONE")


if __name__ == "__main__":
    main()
