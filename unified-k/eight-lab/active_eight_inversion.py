#!/usr/bin/env python3
"""active_eight_inversion.py — Test LOCAL_BARRIER's quantitative limsup bound.

LOCAL_BARRIER.md proves: at a minimizing diagonal satisfying condition (A),
for a sequence converging to the diagonal with Y_i < Y_{i+1} at a fixed
index i (an inversion), the limsup of the high score S is at most

    1 − z_{i+1} · [n(U_{i+1}) − n(U_i)],

where z_i are defined by the high-equality condition Σ z_i·n(U_i) = 1.
Since S = q·Σ W_i·n(θ_i(1)) and θ_i(1) = U_i on the diagonal, we have
z_i = q·W_i = q·a_i·Y_i.

We test this bound exactly at the k=8 witness by constructing rational
sequences approaching the diagonal with a single inversion at each
index i = 1..6, and computing the exact high score S at each point.

The witness is an upper-bound witness, not a proved minimizer, so this
is a test of the *inequality* at a specific diagonal, not a verification
of LOCAL_BARRIER's theorem (which requires a minimizing diagonal).

Run:  python3 -B active_eight_inversion.py
"""

from __future__ import annotations

import sys
from fractions import Fraction as Q
from pathlib import Path

if not __debug__:
    raise RuntimeError("must run with assertions enabled (never -O)")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "breaker"))
import canonical_k as ck  # noqa: E402

sys.path.insert(0, str(HERE))
from c3_ordered_majorant import load_k8_witness  # noqa: E402


def high_score_exact(seller: ck.ExactSeller, K: Q) -> Q:
    """Compute the exact adverse-tie high score S at the given seller and K."""
    env = ck.ExactCanonicalEnv(seller, K)
    lo, hi, _ = env.score_interval(tol=Q(1, 10**22), max_splits=300)
    assert lo == hi, f"score not zero-width: [{float(lo)}, {float(hi)}]"
    return lo


def main() -> None:
    w = load_k8_witness()
    seller = w["seller"]
    K = w["K_w"]
    x = w["x"]
    a = w["a"]
    m = 7
    q = seller.q

    # Compute n(U_i) at the diagonal witness for the LOCAL_BARRIER bound.
    env = ck.ExactCanonicalEnv(seller, K)
    U = [1 - seller.P[i] * seller.Y[i] for i in range(m)]
    n_vals = []
    for i in range(m):
        n_lo, n_hi = env.n_interval(U[i], tol=Q(1, 10**24), max_splits=200)
        assert n_lo == n_hi
        n_vals.append(n_lo)

    # z_i = q * W_i = q * a_i * Y_i (from high equality: sum z_i * n(U_i) = 1)
    W = [a[i] * x for i in range(m)]
    z = [q * W[i] for i in range(m)]

    # Verify high equality: sum z_i * n(U_i) = 1
    high_eq = sum(z[i] * n_vals[i] for i in range(m))
    assert high_eq == 1, f"high equality fails: {float(high_eq)} != 1"

    print("=== LOCAL_BARRIER limsup bound test at k=8 witness ===")
    print(f"K_w = {float(K):.15f}")
    print(f"q = {float(q):.12f}")
    print(f"high equality sum z_i*n(U_i) = {float(high_eq):.15f}")
    print()

    all_ok = True
    for inv_idx in range(m - 1):  # 0-based: invert Y[inv_idx] < Y[inv_idx+1]
        i_1based = inv_idx + 1
        z_next = z[inv_idx + 1]  # z_{i+1}
        n_diff = n_vals[inv_idx + 1] - n_vals[inv_idx]  # n(U_{i+1}) - n(U_i)
        bound = 1 - z_next * n_diff

        print(f"--- Inversion at i={i_1based} (lower Y_{i_1based} = x - eps) ---")
        print(f"  z_{i_1based+1} = q*W_{i_1based+1} = {float(z_next):.12f}")
        print(f"  n(U_{i_1based+1}) - n(U_{i_1based}) = {float(n_diff):.12f}")
        print(f"  Predicted limsup bound: 1 - z*n_diff = {float(bound):.12f}")

        for eps_denom in [100, 1000, 10000, 100000]:
            eps = Q(1, eps_denom)
            Y = [x] * m
            Y[inv_idx] = x - eps
            try:
                dev = ck.ExactSeller.from_aY(a, Y)
            except AssertionError:
                print(f"  eps=1/{eps_denom}: constructor failed (cost ordering)")
                continue

            is_ordered = all(Y[j] >= Y[j + 1] for j in range(m - 1))
            if is_ordered:
                print(f"  eps=1/{eps_denom}: ordered, skipping")
                continue

            try:
                S = high_score_exact(dev, K)
            except Exception as e:
                print(f"  eps=1/{eps_denom}: score failed: {e}")
                continue

            exceeds = S > bound
            if exceeds:
                all_ok = False
            print(f"  eps=1/{eps_denom}: S = {float(S):.12f}  "
                  f"bound = {float(bound):.12f}  "
                  f"{'EXCEEDS' if exceeds else 'ok'}")

        print()

    # Also test raising Y_{i+1} above x.
    print("=== Reverse inversion: Y_i = x < Y_{i+1} = x + eps ===")
    for inv_idx in range(m - 1):
        i_1based = inv_idx + 1
        z_next = z[inv_idx + 1]
        n_diff = n_vals[inv_idx + 1] - n_vals[inv_idx]
        bound = 1 - z_next * n_diff

        print(f"--- Inversion at i={i_1based} (raise Y_{i_1based+1} = x + eps) ---")
        print(f"  bound = {float(bound):.12f}")
        for eps_denom in [100, 1000, 10000]:
            eps = Q(1, eps_denom)
            Y = [x] * m
            Y[inv_idx + 1] = x + eps
            try:
                dev = ck.ExactSeller.from_aY(a, Y)
                S = high_score_exact(dev, K)
                exceeds = S > bound
                if exceeds:
                    all_ok = False
                print(f"  eps=1/{eps_denom}: S = {float(S):.12f}  "
                      f"{'EXCEEDS' if exceeds else 'ok'}")
            except Exception as e:
                print(f"  eps=1/{eps_denom}: failed: {type(e).__name__}")
        print()

    print(f"Overall: {'ALL WITHIN BOUNDS' if all_ok else 'SOME EXCEED BOUNDS'}")
    print("active_eight_inversion: done")


if __name__ == "__main__":
    main()
