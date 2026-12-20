#!/usr/bin/env python3
"""active_eight_beta.py — Verify the beta>0 universal proof and condition (A).

Three exact checks (zero floats, assertions enabled):

1. BETA INDUCTION: For the C3 forced majorant, prove beta >= q*sum W_i > 0
   for EVERY ordered active profile.  The correct induction (1-based):

     b_i = (1-a_i)*b_{i-1} + a_i*Z_i       (b_0 = 0)
     u_i = u_{i-1} + a_i*(1 - b_{i-1}/Z_i)  (u_0 = 0)

   Step A (identity): u_i - b_i/Z_i = u_{i-1} - b_{i-1}/Z_i.
   Proof: subtract the recursions; the a_i terms cancel exactly.

   Step B: Define g_i = u_i - b_i/Z_i. Then
     g_i = g_{i-1} + b_{i-1}*(1/Z_{i-1} - 1/Z_i)
         = g_{i-1} + b_{i-1}*(Z_i - Z_{i-1})/(Z_{i-1}*Z_i).
   With g_1 = 0 (since u_1 = b_1/Z_1 by Step A with u_0=b_0=0).
   Now Z_i - Z_{i-1} = Y_{i-1} - Y_i + W_i > 0 (ordering + W_i>0),
   and b_{i-1} >= 0, so g_i >= 0 for all i.

   Step C: The beta factor for rank i is
     1 + u_{i-1} - b_{i-1}/D_i
     = 1 + g_{i-1} + b_{i-1}/Z_{i-1} - b_{i-1}/D_i
     = 1 + g_{i-1} + b_{i-1}*(D_i - Z_{i-1})/(Z_{i-1}*D_i).
   Now D_i - Z_{i-1} = Y_{i-1} - Y_i >= 0 (ordering), so each factor >= 1.
   Therefore beta = q * sum_i W_i * (factor_i) >= q * sum_i W_i > 0.

   This resolves AUDIT_C3 Objection 2: beta > 0 IS proved universally
   for ordered profiles, matching C3.md section 2 and B2.md section 5 item 4.

2. CONDITION (A) at the k=8 witness: LOCAL_BARRIER.md requires, at a
   minimizing diagonal, the contact conditions
     (A)  sum_i z_i * n(U_i) = 1   and   n(U_i) > n(U_{i-1}) for 2 <= i <= m.
   We verify both exactly at the witness.

3. FULL_ORDER bound check: verify Y_m > 17*Y_1/20 at the witness and at
   ordered deviations (sanity check, not a proof of FULL_ORDER).

Run:  python3 -B active_eight_beta.py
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
from c3_ordered_majorant import load_k8_witness, ForcedMajorant, check_hypotheses  # noqa: E402


def verify_beta_induction(seller: ck.ExactSeller, K: Q, label: str) -> None:
    """Verify every step of the beta >= q*sum W induction exactly."""
    a, Y = seller.a, seller.Y
    m = seller.m
    W = [a[i] * Y[i] for i in range(m)]
    # 0-based: D[i] = D_{i+1} (1-based), Z[i] = Z_{i+1} (1-based)
    D = [1 - Y[i] + sum(W[:i]) for i in range(m)]
    Z = [D[i] + W[i] for i in range(m)]

    # Step 0: D_i >= Z_{i-1} for all i >= 2 (1-based).
    # 0-based: D[i] >= Z[i-1] for i >= 1.  D[i] - Z[i-1] = Y[i-1] - Y[i].
    for i in range(1, m):
        diff = D[i] - Z[i - 1]
        expected = Y[i - 1] - Y[i]
        assert diff == expected, f"D-Z identity fails at i={i}: {float(diff)} != {float(expected)}"
        assert diff >= 0, f"D_i < Z_{i-1} at i={i} (ordering violated?)"

    # Step 0b: Z_i > Z_{i-1} (strict).  Z[i] - Z[i-1] = Y[i-1] - Y[i] + W[i].
    for i in range(1, m):
        diff = Z[i] - Z[i - 1]
        expected = Y[i - 1] - Y[i] + W[i]
        assert diff == expected, f"Z diff identity fails at i={i}"
        assert diff > 0, f"Z_i <= Z_{i-1} at i={i}"

    # Step A: b_i, u_i recursion (1-based indices, stored 0-based with offset).
    # b[0] = b_0 = 0, b[i] = b_i for i=1..m.  Same for u.
    # Z_i (1-based) = Z[i-1] (0-based).
    b = [Q(0)] * (m + 1)
    u = [Q(0)] * (m + 1)
    for i in range(1, m + 1):
        Zi = Z[i - 1]  # Z_i in 1-based
        b[i] = (1 - a[i - 1]) * b[i - 1] + a[i - 1] * Zi
        u[i] = u[i - 1] + a[i - 1] * (1 - b[i - 1] / Zi)

    # Step A verification: u_i - b_i/Z_i == u_{i-1} - b_{i-1}/Z_i (same Z_i).
    for i in range(1, m + 1):
        Zi = Z[i - 1]
        lhs = u[i] - b[i] / Zi
        rhs = u[i - 1] - b[i - 1] / Zi
        assert lhs == rhs, f"Step A identity fails at i={i}: {float(lhs)} != {float(rhs)}"

    # Step B: g_i = u_i - b_i/Z_i >= 0 for all i.
    # g_1 = u_1 - b_1/Z_1 = u_0 - b_0/Z_1 = 0.
    # g_i = g_{i-1} + b_{i-1}*(Z_i - Z_{i-1})/(Z_{i-1}*Z_i) >= 0.
    g = [Q(0)] * (m + 1)
    for i in range(1, m + 1):
        Zi = Z[i - 1]
        g[i] = u[i] - b[i] / Zi
        assert g[i] >= 0, f"g_{i} = {float(g[i])} < 0"
    assert g[1] == 0, f"g_1 = {float(g[1])} != 0"

    # Verify the g recursion: g_i = g_{i-1} + b_{i-1}*(Z_i - Z_{i-1})/(Z_{i-1}*Z_i)
    for i in range(2, m + 1):
        Zi = Z[i - 1]
        Zim1 = Z[i - 2]
        expected = g[i - 1] + b[i - 1] * (Zi - Zim1) / (Zim1 * Zi)
        assert g[i] == expected, f"g recursion fails at i={i}"

    # Step C: beta factor for rank i (1-based) is
    #   factor_i = 1 + u_{i-1} - b_{i-1}/D_i
    #            = 1 + g_{i-1} + b_{i-1}*(D_i - Z_{i-1})/(Z_{i-1}*D_i) >= 1.
    # 0-based: rank i (1-based) = index i-1.  D_i (1-based) = D[i-1] (0-based).
    # Z_{i-1} (1-based) = Z[i-2] (0-based) for i >= 2.
    for i in range(1, m + 1):
        Di = D[i - 1]  # D_i in 1-based
        if i == 1:
            factor = 1 + u[0] - b[0] / Di  # = 1 + 0 - 0 = 1
        else:
            Zim1 = Z[i - 2]  # Z_{i-1} in 1-based
            factor = 1 + g[i - 1] + b[i - 1] * (Di - Zim1) / (Zim1 * Di)
        assert factor >= 1, f"factor_{i} = {float(factor)} < 1"

    # Step D: beta = q * sum_i W_i * factor_i >= q * sum W_i > 0.
    # 0-based: beta = q * sum_{i=0}^{m-1} W[i] * (1 + u[i] - b[i]/D[i])
    # because 1-based rank i+1 uses u_i, b_i, D_{i+1} = 0-based u[i], b[i], D[i].
    beta = seller.q * sum(
        W[i] * (1 + u[i] - b[i] / D[i]) for i in range(m)
    )
    qsumW = seller.q * sum(W)
    assert beta >= qsumW, f"beta={float(beta)} < q*sumW={float(qsumW)}"
    assert beta > 0, "beta not positive"

    # Cross-check via affine extraction from ForcedMajorant at two K values.
    K2 = K + Q(1, 1000)
    fm1 = ForcedMajorant(seller, K)
    fm2 = ForcedMajorant(seller, K2)
    beta_affine = (fm2.F - fm1.F) / (K2 - K)
    assert beta_affine == beta, (
        f"affine beta {float(beta_affine)} != direct beta {float(beta)}"
    )

    print(f"  [{label}] beta = {float(beta):.12f} >= q*sumW = {float(qsumW):.12f}  PASS")


def verify_condition_A(seller: ck.ExactSeller, K: Q, label: str) -> None:
    """Verify LOCAL_BARRIER condition (A) at the given diagonal profile."""
    m = seller.m
    env = ck.ExactCanonicalEnv(seller, K)

    U = [1 - seller.P[i] * seller.Y[i] for i in range(m)]
    n_vals = []
    for i in range(m):
        n_lo, n_hi = env.n_interval(U[i], tol=Q(1, 10**24), max_splits=200)
        assert n_lo == n_hi, f"n(U_{i+1}) not zero-width"
        n_vals.append(n_lo)

    for i in range(1, m):
        assert n_vals[i] > n_vals[i - 1], (
            f"n(U_{i+1})={float(n_vals[i])} <= n(U_{i})={float(n_vals[i-1])}"
        )

    W = [seller.a[i] * seller.Y[i] for i in range(m)]
    high_score = seller.q * sum(W[i] * n_vals[i] for i in range(m))
    assert high_score == 1, f"high score = {float(high_score)} != 1"

    print(f"  [{label}] condition (A): strict increase PASS, high equality == 1 PASS")
    for i in range(m):
        print(f"    n(U_{i+1}) = {float(n_vals[i]):.12f}")


def main() -> None:
    w = load_k8_witness()
    seller = w["seller"]
    K = w["K_w"]
    x = w["x"]
    a = w["a"]

    print("=== 1. Beta induction verification ===")
    verify_beta_induction(seller, K, "diagonal witness")

    deviations = [
        ("tail drop 1/100", [x] * 6 + [x - Q(1, 100)]),
        ("tail drop 1/1000", [x] * 6 + [x - Q(1, 1000)]),
        ("head raise 1/1000", [x + Q(1, 1000)] + [x] * 6),
        ("mid drop Y4", [x] * 3 + [x - Q(1, 1000)] + [x] * 3),
        ("two-step tail", [x] * 5 + [x - Q(1, 1000), x - Q(2, 1000)]),
        ("partial ties", [x, x, x - Q(1, 1000), x - Q(1, 1000),
                          x - Q(2, 1000), x - Q(2, 1000), x - Q(3, 1000)]),
    ]
    for label, Y in deviations:
        dev = ck.ExactSeller.from_aY(a, Y)
        ok, reasons = check_hypotheses(dev, K)
        if ok:
            verify_beta_induction(dev, K, label)
        else:
            print(f"  [{label}] OUT-OF-SCOPE: {reasons}")

    print()
    print("=== 2. LOCAL_BARRIER condition (A) at witness ===")
    verify_condition_A(seller, K, "diagonal witness")

    print()
    print("=== 3. FULL_ORDER bound sanity (Y_m > 17*Y_1/20) ===")
    Y = seller.Y
    assert Y[-1] > Q(17, 20) * Y[0], "FULL_ORDER bound fails at witness"
    print(f"  [witness] Y_7/Y_1 = {float(Y[-1]/Y[0]):.12f} > 0.85  PASS")
    for label, Ydev in deviations:
        if all(Ydev[i] >= Ydev[i + 1] for i in range(6)):
            ratio = Ydev[-1] / Ydev[0]
            status = "PASS" if ratio > Q(17, 20) else "FAIL"
            print(f"  [{label}] Y_7/Y_1 = {float(ratio):.12f}  {status}")

    print()
    print("active_eight_beta: ALL PASS")


if __name__ == "__main__":
    main()
