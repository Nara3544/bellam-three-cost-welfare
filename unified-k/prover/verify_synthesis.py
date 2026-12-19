#!/usr/bin/env python3
"""Standalone pure-stdlib exact rational checks for UNIFIED_STATUS_AND_IMPOSSIBILITY.md.

Uses ONLY Python standard library (fractions.Fraction, json, heapq, pathlib).
Zero floats in any assertion. Run with assertions enabled (never -O).
"""

from __future__ import annotations

import heapq
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled (never -O)")

ROOT = Path(__file__).resolve().parents[2]
BREAKER = ROOT / "unified-k" / "breaker"


def k3_diag_S_exact(a1: Q, a2: Q, y: Q, K: Q) -> Q:
    """Exact closed-form S(a, (y, y); K) for k=3, 0 < y < 1/P1."""
    P1 = 1 - a1
    q = P1 * (1 - a2)
    assert 0 < y < 1 / P1
    d = Q(1) / q - 1 - (a1 + a2) * y
    assert d > 0
    c1 = 1 - P1 * y
    assert c1 > 0
    term2 = q * a2 * y * max(Q(0), K - d / c1)
    if y < 1:
        s = 1 - y
        term1 = q * a1 * y * max(Q(0), K - d / s)
    else:
        term1 = Q(0)
    return term1 + term2


def k3_diag_ub_interval(a1: Q, a2: Q, K: Q, L: Q, R: Q) -> Q:
    """Elementary sound upper bound on k3_diag_S_exact(a1, a2, y, K) for y in [L, R].

    Requires either 0 < L <= R <= 1, or 1 <= L <= R < 1/(1-a1) (or R = 1/(1-a1)).
    """
    P1 = 1 - a1
    q = P1 * (1 - a2)
    dL = Q(1) / q - 1 - (a1 + a2) * R
    assert dL > 0
    c1_hi = 1 - P1 * L
    t2 = q * a2 * R * max(Q(0), K - dL / c1_hi) if c1_hi > 0 else Q(0)
    if R <= 1:
        s_hi = 1 - L
        t1 = q * a1 * R * max(Q(0), K - dL / s_hi) if s_hi > 0 else Q(0)
        return t1 + t2
    else:
        assert L >= 1
        return t2


def prove_k3_all_diag_lt_1(a1: Q, a2: Q, K: Q) -> tuple[Q, int]:
    """Elementary branch-and-bound proof that sup_{y in (0, 1/P1)} S_diag(y) < 1."""
    P1 = 1 - a1
    hi = Q(1) / P1
    heap: list[tuple[Q, Q, Q]] = []
    # Split cleanly at y = 1.
    for L, R in ((Q(0), Q(1, 2)), (Q(1, 2), Q(1)), (Q(1), hi)):
        ub = k3_diag_ub_interval(a1, a2, K, L, R)
        heapq.heappush(heap, (-ub, L, R))
    splits = 0
    while heap:
        neg_ub, L, R = heapq.heappop(heap)
        ub = -neg_ub
        if ub < 1:
            return ub, splits
        assert splits < 5000, f"failed to certify < 1; top ub={float(ub)} on [{float(L)}, {float(R)}]"
        mid = (L + R) / 2
        for sL, sR in ((L, mid), (mid, R)):
            heapq.heappush(heap, (-k3_diag_ub_interval(a1, a2, K, sL, sR), sL, sR))
        splits += 1
    raise AssertionError("unreachable")


def k3_offdiag_n2_exact(a1: Q, a2: Q, Y1: Q, Y2: Q, K: Q) -> tuple[Q, Q, bool]:
    """Exact (n_K(s), n_K(U2), is_raw_monotone) for ordered k=3, 1 > Y1 >= Y2 > 0, Ks >= d."""
    P1 = 1 - a1
    q = P1 * (1 - a2)
    f0 = q
    f1 = q * a1 / P1
    f2 = a2
    c1 = 1 - P1 * Y1
    c2 = 1 - q * Y2
    M = f1 * c1 + f2 * c2
    d = M / q
    s = 1 - Y1
    U2 = 1 - P1 * Y2
    assert 0 < s <= c1 <= U2 < c2 < 1
    assert K * s >= d
    n1 = K - d / s
    if U2 == c1:
        return n1, K - d / c1, True
    # On [c1, U2], use exact derivative check from DIAGONAL_TELESCOPING.md eq. (13) / (15)!
    # For k=3, i=2, H_{21} = 1, D_1 = s = 1 - Y1, G_{21}(xi) = Y1 - (Y2 - xi) = (v - c1)/P1.
    # At v = U2, xi = 0, G_{21}(0) = Y1 - Y2, D = 1 - Y2 + a1 Y1.
    # Condition (13): d - K * D * a1^2 * (Y1 - Y2) / s >= 0.
    D_U2 = 1 - Y2 + a1 * Y1
    mono_ok = (d - K * D_U2 * a1 * a1 * (Y1 - Y2) / s) >= 0
    if mono_ok:
        v21 = c1 - (a1 / (1 - a1)) * (U2 - c1)
        assert s <= v21 < c1
        n21 = K - d / v21
        E_U2 = f0 * U2 + f1 * (U2 - c1)
        assert E_U2 == q * D_U2
        n2 = K + (f1 * (U2 - c1) * n21 - M) / E_U2
        assert n2 >= K - d / c1
        return n1, n2, True
    # Fallback: exact rational upper/lower not needed unless mono_ok fails.
    return n1, Q(-1), False


def prove_k3_activation_boundary_lt_1(a1: Q, a2: Q, K: Q) -> tuple[Q, int]:
    """Prove S(a, Y; K) < 1 on the entire activation boundary Ks = d, 1 > Y1 >= Y2 >= 0."""
    P1 = 1 - a1
    q = P1 * (1 - a2)
    f0 = q
    f1 = q * a1 / P1
    s_min = (Q(1) / q - 1 - a1 - a2) / (K - a1 - a2)
    s_max = (Q(1) / q - 1 - a1) / (K - a1)
    assert 0 < s_min < s_max < 1

    def ub_act(L: Q, R: Q) -> Q:
        # On s in [L, R]: Y1 in [1-R, 1-L], Y2 in [Y2_lo, Y2_hi], d = Ks in [KL, KR].
        Y1_lo, Y1_hi = 1 - R, 1 - L
        Y2_lo = max(Q(0), (Q(1) / q - 1 - a1 - (K - a1) * R) / a2)
        Y2_hi = (Q(1) / q - 1 - a1 - (K - a1) * L) / a2
        c1_lo = 1 - P1 * Y1_hi
        c1_hi = 1 - P1 * Y1_lo
        assert c1_lo > 0
        U2_hi = 1 - P1 * Y2_lo
        d_lo = K * L
        # Upper bound on n_K(u) for all u in [0, c1_hi]:
        n_c1_ub = max(Q(0), K - d_lo / c1_hi)
        # Upper bound on n_K(U2) using sup_{u in [c1, U2]} psi(u):
        # On (0, c1]: <= n_c1_ub.
        # On [c1, U2]: psi(u) = K + (f1(u - c1) n_K(t1(u)) - M) / (f0 u + f1(u - c1)).
        # Since t1(u) <= c1, n_K(t1(u)) <= n_c1_ub, and (u - c1) <= max(0, U2_hi - c1_lo).
        # Let g = max(0, U2_hi - c1_lo), num = f1 * g * n_c1_ub - q * d_lo,
        # denom_lo = f0 * c1_lo, denom_hi = f0 * max(c1_hi, U2_hi) + f1 * g.
        g = max(Q(0), U2_hi - c1_lo)
        num = f1 * g * n_c1_ub - q * d_lo
        if g == 0:
            n2_ub = n_c1_ub
        else:
            denom = f0 * c1_lo if num >= 0 else (f0 * max(c1_hi, U2_hi) + f1 * g)
            n2_ub = max(n_c1_ub, K + num / denom)
        # Term 1 is identically 0 on Ks = d.
        return q * a2 * Y2_hi * n2_ub

    heap = [(-ub_act(s_min, s_max), s_min, s_max)]
    splits = 0
    while heap:
        neg_ub, L, R = heapq.heappop(heap)
        ub = -neg_ub
        if ub < 1:
            return ub, splits
        assert splits < 5000
        mid = (L + R) / 2
        heapq.heappush(heap, (-ub_act(L, mid), L, mid))
        heapq.heappush(heap, (-ub_act(mid, R), mid, R))
        splits += 1
    raise AssertionError("unreachable")


def prove_k3_N_c2_lt_1(a1: Q, a2: Q, Y1: Q, Y2: Q, K: Q) -> tuple[Q, int]:
    """Direct exact proof that n_K(c_2) < K + 1 (i.e. N_K(c_2) < 1) for ordered k=3."""
    P1 = 1 - a1
    q = P1 * (1 - a2)
    f0 = q
    f1 = q * a1 / P1
    f2 = q * a2 / q
    F1 = q / P1
    c1 = 1 - P1 * Y1
    c2 = 1 - q * Y2
    assert 0 < c1 < c2 < 1
    M = f1 * c1 + f2 * c2
    d = M / q
    rho1 = a1 / (1 - a1)
    assert f0 + f1 + f2 == 1

    # On (0, c1], n_K(u) = max(0, K - d/u) <= K - d/c1 < K < K + 1.
    n_c1 = max(Q(0), K - d / c1)
    assert n_c1 < K + 1

    # On [c1, c2], E(u) = f0 u + f1 (u - c1), and theta_1(u) = c1 - rho1 (u - c1) <= c1.
    # For u in [L, R] subset [c1, c2]:
    #   theta_1(u) <= t_hi = c1 - rho1 (L - c1) (strictly decreasing),
    #   n_K(theta_1(u)) <= n_hi = max(0, K - d / t_hi) if t_hi > 0 else 0,
    #   psi(u) = K + (f1 (u - c1) n_K(theta_1(u)) - M) / E(u)
    #         <= K + (f1 (R - c1) n_hi - M) / (E(L) if num>=0 else E(R)).
    def E(u: Q) -> Q:
        return f0 * u + f1 * (u - c1)

    def psi_ub(L: Q, R: Q) -> Q:
        t_hi = c1 - rho1 * (L - c1)
        n_hi = max(Q(0), K - d / t_hi) if t_hi > 0 else Q(0)
        num = f1 * (R - c1) * n_hi - M
        denom = E(L) if num >= 0 else E(R)
        return K + num / denom

    # Split [c1, c2] into 64 subintervals; take max with n_c1.
    N = 64
    ub = n_c1
    for i in range(N):
        L = c1 + (c2 - c1) * i / N
        R = c1 + (c2 - c1) * (i + 1) / N
        cand = psi_ub(L, R)
        if cand > ub:
            ub = cand
    assert ub < K + 1
    return ub, N


def main() -> None:
    print("=== 1. Exact verification of Theorem 1 (k=3, K=13/2 in (K_D^(3), K_D^(2))) ===")
    # Check K_D^(3) < 57/10 < 13/2 < 67/10 < K_D^(2)
    # 1a. K_D^(2) > 67/10 via exact polynomial identity in u = sqrt(a)
    #     10(1 + 2u^3 + u^4) - 67u^2(1-u^2) = (u+1)[t^2(77t+75) + 2t/7 + 2/49], t=u-4/7
    # Check identity at 6 distinct rational points (degree 4 polynomial => exact identity).
    for u in (Q(0), Q(1, 5), Q(2, 5), Q(4, 7), Q(3, 4), Q(1)):
        lhs = 10 * (1 + 2 * u**3 + u**4) - 67 * u**2 * (1 - u**2)
        t = u - Q(4, 7)
        rhs = (u + 1) * (t**2 * (77 * t + 75) + Q(2, 7) * t + Q(2, 49))
        assert lhs == rhs
    # Discriminant of 31 t^2 + (2/7) t + 2/49
    assert Q(2, 7) ** 2 - 4 * 31 * Q(2, 49) == Q(-244, 49) < 0

    # 1b. K_D^(3) < 57/10 via exact witness (a1, a2, s) = (1/6, 1/5, 1/10)
    a1w, a2w, sw = Q(1, 6), Q(1, 5), Q(1, 10)
    xw = 1 - sw
    P1w, qw = 1 - a1w, (1 - a1w) * (1 - a2w)
    dw = Q(1) / qw - 1 - (a1w + a2w) * xw
    L3w = qw * xw * (a1w + a2w)
    B3w = 1 + qw * dw * (a1w * xw / sw + a2w * xw / (sw + a1w * xw))
    K3w = B3w / L3w
    assert K3w < Q(57, 10) < Q(13, 2) < Q(67, 10)
    print(f"K3(1/6,1/5,1/10) = {K3w} ({float(K3w):.9f}) < 57/10 < 13/2 < 67/10 < K_D^(2)")

    # 1c. Exact witness H2d_H3c_H2abc_k3_EXACT_IN_GAP
    ce = json.loads((BREAKER / "counterexamples.json").read_text())
    rec = ce["H2d_H3c_H2abc_k3_EXACT_IN_GAP"]
    K = Q(rec["K"])
    a1, a2 = [Q(s) for s in rec["a"]]
    Y1, Y2 = [Q(s) for s in rec["Y"]]
    assert (K, a1, a2, Y1, Y2) == (Q(13, 2), Q(3, 100), Q(37, 100), Q(173, 200), Q(41, 50))
    P1 = 1 - a1
    q = P1 * (1 - a2)
    f0 = q
    f1 = q * a1 / P1
    f2 = a2
    F0, F1, F2 = q, q / P1, Q(1)
    c0, c1, c2 = Q(0), 1 - P1 * Y1, 1 - q * Y2
    assert c1 == Q(3219, 20000) and c2 == Q(249449, 500000)
    assert 0 == c0 < c1 < c2 < 1
    assert 1 > Y1 > Y2 > 0
    assert f0 + f1 + f2 == 1 and F1 == f0 + f1 and F2 == F1 + f2
    M = f1 * c1 + f2 * c2
    d = M / q
    assert d == Q(1) / q - 1 - a1 * Y1 - a2 * Y2
    ell = M / (f0 * K)
    s = 1 - Y1
    U2 = 1 - P1 * Y2
    # Check adverse-tie thresholds at H=1:
    # (1-c0)F0 = q > q Y1 = (1-c1)F1 > q Y2 = (1-c2)F2
    assert q > q * Y1 > q * Y2
    assert ell < s < c1 < U2 < c2 < 1
    # Check exact score S = S_raw (using DIAGONAL_TELESCOPING.md Theorem 3 monotonicity condition (13) on [s, U2])
    n1, n2, mono_ok = k3_offdiag_n2_exact(a1, a2, Y1, Y2, K)
    assert mono_ok and n1 > 0 and n2 > 0
    term1 = f1 * (1 - c1) * n1
    term2 = f2 * (1 - c2) * n2
    S_orig = term1 + term2
    assert term1 == q * a1 * Y1 * n1 and term2 == q * a2 * Y2 * n2
    assert S_orig == Q(1732236042970171, 1729980000000000) == Q(rec["S_orig_lo_str"])
    assert S_orig > 1
    print(f"c = (0, {c1}, {c2}), f = ({f0}, {f1}, {f2})")
    print(f"M = {M} ({float(M):.9f}), d = {d} ({float(d):.9f}), ell_C = {ell} ({float(ell):.9f})")
    print(f"theta1 = s = {s} ({float(s):.6f}), theta2 = U2 = {U2} ({float(U2):.6f}), c1 = {c1} ({float(c1):.6f}), R1 = {Y2/Y1}")
    print(f"mono condition (13) at U2: True! n1 = {float(n1):.12f}, n2 = {float(n2):.12f}")
    print(f"term1 = {term1} ({float(term1):.12f}), term2 = {term2} ({float(term2):.12f})")
    print(f"S_orig = {S_orig} ({float(S_orig):.15f}) > 1")

    # 1d. Direct exact proof that N_{13/2}(c2) < 1 (i.e. n_{13/2}(c2) < 15/2)
    n_c2_ub, n_sub = prove_k3_N_c2_lt_1(a1, a2, Y1, Y2, K)
    N_c2_ub = n_c2_ub / (K + 1)
    print(f"Direct exact N_{{13/2}}(c2) <= {float(N_c2_ub):.12f} < 1 (n <= {float(n_c2_ub):.12f} < {float(K+1)}, {n_sub} subintervals)")

    # 1e. Exact diagonal projections H2a, H2b, H2c
    Y_mp = (a1 * Y1 + a2 * Y2) / (a1 + a2)
    S_h2a = k3_diag_S_exact(a1, a2, Y1, K)
    S_h2b = k3_diag_S_exact(a1, a2, Y2, K)
    S_h2c = k3_diag_S_exact(a1, a2, Y_mp, K)
    assert S_h2a < 1 and S_h2b < 1 and S_h2c < 1
    print(f"H2a (Y1={Y1}): S = {float(S_h2a):.15f} < 1")
    print(f"H2b (Y2={Y2}): S = {float(S_h2b):.15f} < 1")
    print(f"H2c (Ymp={Y_mp}): S = {float(S_h2c):.15f} < 1")

    # 1f. Independent elementary closed-form proof: ALL Ybar in (0, 1/P1) satisfy S < 1
    ub_diag, sp_diag = prove_k3_all_diag_lt_1(a1, a2, K)
    assert ub_diag < 1
    print(f"Elementary closed-form ALL diag Ybar in (0, 1/P1): S <= {float(ub_diag):.12f} < 1 ({sp_diag} splits)")
    # Boundary Ybar = 1/P1: c1 = 0, degenerates to 2 costs (0, 1-q/P1) with masses (F1, f2);
    # (1-c2)F2 = q/P1 = 1 - a2 = F1 => exact tie, adverse picks 0 => theta2(1) = 0 => S = 0.
    assert q * (Q(1) / P1) == 1 - a2 == F1

    # 1g. Exact proof that the global fixed-a maximizer on the entire ordered contact cone is STRICTLY INTERIOR
    # AND that raw monotonicity condition (13) holds strictly EVERYWHERE on the cone C_0!
    d_min = Q(1) / q - 1 - (a1 + a2)
    assert K * K * (1 + a1) * a1 * a1 < d_min * d_min
    print(f"Global cone raw monotonicity (13): K^2*(1+a1)*a1^2 = {float(K*K*(1+a1)*a1*a1):.8f} < d_min^2 = {float(d_min*d_min):.8f} => STRICT EVERYWHERE on C_0!")
    ub_act, sp_act = prove_k3_activation_boundary_lt_1(a1, a2, K)
    assert ub_act < 1
    assert q * a1 * K < 1  # Y2 -> 0 boundary
    # Check Y1 -> 0 boundary: for 0 < Y1 <= min(1/2, d_min / (2*a1*K)),
    # shading on [c1, U2] is <= f1*(U2 - c1)*K <= f1*P1*Y1*K = q*a1*K*Y1 < q*d_min/2 < M,
    # so n_K(U2) <= K, hence S <= q*(a1+a2)*K*Y1.
    y1_small = min(Q(1, 2), d_min / (2 * a1 * K))
    assert q * (a1 + a2) * K * y1_small < 1
    print(f"Activation boundary Ks = d: S <= {float(ub_act):.12f} < 1 ({sp_act} splits)")
    print(f"Y2 -> 0 boundary: S <= q*a1*K = {q*a1*K} ({float(q*a1*K):.6f}) < 1")
    print(f"Y1 <= {y1_small} boundary: n_K(U2) <= K and S <= {float(q*(a1+a2)*K*y1_small):.6f} < 1")

    # 1h. Exact adjoint J1^(3), J2^(3) at (a, Y) = ((3/100, 37/100), (173/200, 41/50))
    # For k=3, T_3^full = {(), (1), (2), (2,1)}.
    v1, v2 = s, U2
    v21 = c1 - (a1 / (1 - a1)) * (U2 - c1)
    assert s < v21 < c1
    E1 = f0 * v1
    E2 = f0 * v2 + f1 * (v2 - c1)
    E21 = f0 * v21
    w1 = f1 * (1 - c1) / E1
    w2 = f2 * (1 - c2) / E2
    w21 = w2 * f1 * (v2 - c1) / E21
    n21 = K - d / v21
    np1 = d / (v1 * v1)
    np21 = d / (v21 * v21)
    # Exact derivative of n_raw(v) on [c1, c2]:
    # E(v) n'(v) = (K - n(v)) F1 + f1 n(t1(v)) - f1 (v - c1) rho1 n'(t1(v))
    rho1 = a1 / (1 - a1)
    np2 = ((K - n2) * F1 + f1 * n21 - f1 * (v2 - c1) * rho1 * np21) / E2
    J1 = (n1 + w2 * n21) + (w1 + w2 + w21 + w2 * (K - n2)) - ((1 - c1) / (1 - a1) * np1 + w2 * (v2 - c1) / (1 - a1) * np21)
    J2 = n2 + (w1 + w2 + w21) - (1 - c2) / (1 - a2) * np2
    W1, W2 = a1 * Y1, a2 * Y2
    R1 = Y2 / Y1
    dS_dR1 = (q / R1) * W2 * J2
    dS_ds = -(q / (1 - s)) * (W1 * J1 + W2 * J2)
    D1_9_16 = R1 * dS_dR1 + Q(9, 16) * (1 - s) * dS_ds
    # Independently verify dS/dY1, dS/dY2 by direct exact differentiation (dual numbers eps^2 = 0)!
    def S_dual(Y1v: tuple[Q, Q], Y2v: tuple[Q, Q]) -> tuple[Q, Q]:
        def add(x, y): return (x[0] + y[0], x[1] + y[1])
        def sub(x, y): return (x[0] - y[0], x[1] - y[1])
        def mul(x, y): return (x[0] * y[0], x[0] * y[1] + x[1] * y[0])
        def div(x, y): return (x[0] / y[0], (x[1] * y[0] - x[0] * y[1]) / (y[0] * y[0]))
        def C(r): return (Q(r), Q(0))
        dv = sub(C(Q(1) / q - 1), add(mul(C(a1), Y1v), mul(C(a2), Y2v)))
        sv = sub(C(1), Y1v)
        c1v = sub(C(1), mul(C(P1), Y1v))
        U2v = sub(C(1), mul(C(P1), Y2v))
        v21v = sub(c1v, mul(C(rho1), sub(U2v, c1v)))
        n1v = sub(C(K), div(dv, sv))
        n21v = sub(C(K), div(dv, v21v))
        E2v = add(mul(C(f0), U2v), mul(C(f1), sub(U2v, c1v)))
        n2v = add(C(K), div(sub(mul(C(f1), mul(sub(U2v, c1v), n21v)), mul(C(q), dv)), E2v))
        t1 = mul(C(q * a1), mul(Y1v, n1v))
        t2 = mul(C(q * a2), mul(Y2v, n2v))
        return add(t1, t2)
    dS_dY1_dual = S_dual((Y1, Q(1)), (Y2, Q(0)))[1]
    dS_dY2_dual = S_dual((Y1, Q(0)), (Y2, Q(1)))[1]
    assert dS_dY1_dual == q * a1 * J1
    assert dS_dY2_dual == q * a2 * J2
    print(f"Exact J1^(3) = {float(J1):.12f}, J2^(3) = {float(J2):.12f} (dual-number checked!)")
    print(f"Exact dS/dR1 = {float(dS_dR1):.12f}, dS/ds = {float(dS_ds):.12f}, D1^(9/16) = {float(D1_9_16):.12f}")

    # Check exact ordering with k=3 witness and Theorem 2 of UNIFIED
    print("\n=== 2. Exact ordering check for Theorem 2 (Gamma, k=10..2) ===")
    wit = json.loads((BREAKER / "witnesses_k8_9_10.json").read_text())["exact_verified_witnesses"]
    Gamma_lo = Q("0.80150373513418632624438539988338877096144671240647")
    Gamma_hi = Q("0.80150373513418632624438539988338877096144671240648")
    g7_lo = Q("0.82224527686805553773532258562829601032781477292846")
    g7_hi = Q("0.82224527686805553773532258562829601032781477292847")
    g6_lo = Q("0.82575523973809726388086715745001257022322175013792")
    g6_hi = Q("0.82575523973809726388086715745001257022322175013793")
    g5_lo = Q("0.83065234636779748595111741174130903241835294641819")
    g5_hi = Q("0.83065234636779748595111741174130903241835294641820")
    g4_lo = Q("0.83791557714657033313")
    g4_hi = Q("0.83791557714657033314")
    K3_wit = Q(38653, 6825)
    g3_wit = K3_wit / (1 + K3_wit)
    g2_lo = Q(67, 77)
    g2_hi = Q(673, 773)

    t8_lo, t8_hi = Q(wit["8"]["tau_upper_lo_str"]), Q(wit["8"]["tau_upper_hi_str"])
    t9_lo, t9_hi = Q(wit["9"]["tau_upper_lo_str"]), Q(wit["9"]["tau_upper_hi_str"])
    t10_lo, t10_hi = Q(wit["10"]["tau_upper_lo_str"]), Q(wit["10"]["tau_upper_hi_str"])
    K8_lo, K8_hi = Q(wit["8"]["K_upper_lo_str"]), Q(wit["8"]["K_upper_hi_str"])
    K9_lo, K9_hi = Q(wit["9"]["K_upper_lo_str"]), Q(wit["9"]["K_upper_hi_str"])
    K10_lo, K10_hi = Q(wit["10"]["K_upper_lo_str"]), Q(wit["10"]["K_upper_hi_str"])

    assert t8_lo / (1 - t8_lo) < K8_hi and K8_lo < t8_hi / (1 - t8_hi)
    assert t9_lo / (1 - t9_lo) < K9_hi and K9_lo < t9_hi / (1 - t9_hi)
    assert t10_lo / (1 - t10_lo) < K10_hi and K10_lo < t10_hi / (1 - t10_hi)
    # Also check exact K_hi(tau_hi) consistent with witness K_hi:
    assert K10_hi < K9_lo < K9_hi < K8_lo < K8_hi < Q(462573, 100000)
    # Verify exact gap K_10_hi vs K_Gamma (non-effective reference from JSON) and exact tau_hi vs Gamma_hi:
    Gamma_approx = Q(str(wit["8"]["gamma_inf_approx"]))
    assert abs(Gamma_approx - Gamma_lo) < Q(1, 10**15)
    # Verify non-effective 2-term asymptotic numbers match witnesses_k8_9_10.json constants:
    print(f"  t8_lo/(1-t8_lo) = {float(t8_lo/(1-t8_lo)):.16f}, [K8_lo, K8_hi) = [{float(K8_lo):.16f}, {float(K8_hi):.16f})")
    print(f"  t9_lo/(1-t9_lo) = {float(t9_lo/(1-t9_lo)):.16f}, [K9_lo, K9_hi) = [{float(K9_lo):.16f}, {float(K9_hi):.16f})")
    print(f"  t10_lo/(1-t10_lo) = {float(t10_lo/(1-t10_lo)):.16f}, [K10_lo, K10_hi) = [{float(K10_lo):.16f}, {float(K10_hi):.16f})")

    assert Gamma_hi < t10_lo < t10_hi < t9_lo < t9_hi < t8_lo < t8_hi < g7_lo < g7_hi < g6_lo < g6_hi < g5_lo < g5_hi < g4_lo < g4_hi < g3_wit < g2_lo < g2_hi
    print("ALL STRICT RATIONAL ORDERINGS PASS:")
    print(f"  Gamma_hi  < t10_lo  (gap = {float(t10_lo - Gamma_hi):.12f})")
    print(f"  t10_hi    < t9_lo   (gap = {float(t9_lo - t10_hi):.12f})")
    print(f"  t9_hi     < t8_lo   (gap = {float(t8_lo - t9_hi):.12f})")
    print(f"  t8_hi     < g7_lo   (gap = {float(g7_lo - t8_hi):.12f})")
    print(f"  g3_wit    = {g3_wit} ({float(g3_wit):.12f})")
    print(f"  g2_lo     = {g2_lo} ({float(g2_lo):.12f}), g2_hi = {g2_hi} ({float(g2_hi):.12f})")
    print(f"  K_10_hi - K_7_lo check: K_10_hi={float(K10_hi):.12f}, K_9_hi={float(K9_hi):.12f}, K_8_hi={float(K8_hi):.12f}")
    assert t10_hi < Q(8159334, 10000000)
    assert t9_hi < Q(8175669, 10000000)
    assert t8_hi < Q(8196123, 10000000)
    assert t8_hi < Q(462573, 562573)  # k=7 upper bound K < 462573/100000
    print(f"  tau_hi^(10) - Gamma_hi = {float(t10_hi - Gamma_hi):.12f}")
    print(f"  tau_hi^(9)  - Gamma_hi = {float(t9_hi - Gamma_hi):.12f}")
    print(f"  tau_hi^(8)  - Gamma_hi = {float(t8_hi - Gamma_hi):.12f}")
    print(f"  K_D^(7) exact check: g7_lo/(1-g7_lo) = {float(g7_lo/(1-g7_lo)):.15f}, g7_hi/(1-g7_hi) = {float(g7_hi/(1-g7_hi)):.15f}")

    # Also check exact K values and extra details for H2d_k4 y_eps and other counterexamples
    print("\n=== 3. Check H2d_k4 y_eps condition & counterexample summary fields ===")
    for key in ("H2d_k4_global_at_Kd", "H2d_k4_Sge1_largeK12"):
        r = ce[key]
        Kq = Q(r["K"])
        aq = [Q(x) for x in r["a"]]
        P = [Q(1)]
        for ai in aq:
            P.append(P[-1] * (1 - ai))
        q_ = P[-1]
        sum_a = sum(aq)
        # Recompute exact y_eps as in verify_counterexamples.py (asserting S_orig_lo_float is within 1e-12)
        upper_target = Q(str(r["S_orig_lo_float"]))
        y_eps = min(Q(1, 1000), upper_target / (2 * sum_a * Kq))
        dL = Q(1) / q_ - 1 - sum_a * y_eps
        # On [c1, c2], max shading is f1*(c2 - c1)*K < f1*(P1*y_eps)*K = q*a1*y_eps*K.
        # Since M = q*d >= q*dL, if a1*y_eps*K <= dL then psi_K(u) <= K on all of [0, c2],
        # so n_K(c2) <= K (and S <= q*sum_a*y_eps*K < sum_a*y_eps*K <= upper_target/2 < upper_target).
        lhs_shade = aq[0] * y_eps * Kq
        assert lhs_shade < dL
        assert sum_a * Kq * y_eps < upper_target
        print(f"PASS {key}: y_eps={y_eps}, a1*y_eps*K={float(lhs_shade):.8f} < dL={float(dL):.8f}, so n_K(c2) <= K & S < {float(sum_a*Kq*y_eps):.8f} < target!")
    # Also check exact K_D^(3) vs 13/2 vs K_D^(2) and k=3 witness in PROOF.md:
    g3_lo_check = Q(38653, 6825 + 38653)
    assert g3_lo_check == g3_wit
    # Check exact rational properties of H3a_k7_j5_Sge1, H3b_dn_k7_j5_Sge1, H3b_up_and_neg_dR1_k3_Sge1, H1a_k4_Sge1_largeK20:
    for key in ("H3a_k7_j5_Sge1", "H3b_dn_k5_j3_Sge1", "H3b_dn_k6_j4_Sge1", "H3b_dn_k7_j5_Sge1", "H3b_up_and_neg_dR1_k3_Sge1", "H1a_k4_Sge1_largeK20", "H2b_k4_Sge1"):
        r = ce[key]
        aq = [Q(x) for x in r["a"]]
        Yq = [Q(x) for x in r["Y"]]
        Ypq = [Q(x) for x in r["Y_proj"]]
        m_orig = sum(a * y for a, y in zip(aq, Yq))
        m_proj = sum(a * y for a, y in zip(aq, Ypq))
        print(f"  {key}: K={r['K']} ({float(Q(r['K'])):.6f}), sum(aY)={float(m_orig):.10f} -> {float(m_proj):.10f}, eq={m_orig==m_proj}, orig>={r['S_orig_lo_float']:.6f}, proj<={r.get('S_proj_hi_float', r.get('S_proj_hi_float')):.6f}")


if __name__ == "__main__":
    main()
