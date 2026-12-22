#!/usr/bin/env python3
"""Exact Fraction verification of the strongest apparent Motion 3 counterexample
from c2_results.json (sample_all_lower[3], k=3, j=2, rhs10=7.32e-05).

Verifies:
  (a) Motion 3 parameter constraints: B_{j-1} > B_j and 0 < t < min(1, (B_{j-1}-B_j)/B_{j-1})
  (b) H2 condition 1: P(R_0) <= 1  (P = lambda * n_X, canonical prefix of competitor X)
  (c) H2 condition 2: S_X <= 1  (equivalently sum_i f_i^X (1-c_i) P(theta_i^X(1)) <= lambda)
  (d) Whether eq.(10) RHS > 0 is a genuine counterexample (requires H1 AND H2)

All arithmetic is pure fractions.Fraction (zero floats). Inputs are the exact
binary representations of the float64 values stored in c2_results.json.
"""

from __future__ import annotations

import json
import sys
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
BREAKER_DIR = HERE.parent.parent / "breaker"
sys.path.insert(0, str(BREAKER_DIR))
import canonical_k as ck  # noqa: E402


def load_case():
    with open(HERE / "c2_results.json") as f:
        data = json.load(f)
    rec = data["c2a_motion_disjunction"]["sample_all_lower"][3]
    return rec


def to_q(x: float) -> Q:
    """Exact binary representation of a float64 as a Fraction."""
    return Q(x)


def main() -> None:
    rec = load_case()
    print("=== Case: sample_all_lower[3] ===")
    print(f"k={rec['k']}, j={rec['j']}, tag={rec['tag']}")
    print(f"gamma_lp={rec['gamma']:.16f}, K_lp={rec['K']:.16f}")
    print(f"M3: t={rec['motions']['M3']['t']:.16e}, rhs10={rec['motions']['M3']['rhs10']:.6e}")
    print(f"M3: H2_holds={rec['motions']['M3']['H2_holds']}, S_at_Klp={rec['motions']['M3']['S_at_Klp']:.10f}")
    print()

    # --- Exact seller F_old from (a, Y) ---
    a_float = rec["a"]
    Y_float = rec["Y"]
    a_exact = [to_q(x) for x in a_float]
    Y_exact = [to_q(x) for x in Y_float]
    F_old = ck.ExactSeller.from_aY(a_exact, Y_exact)

    print("--- F_old (exact) ---")
    print(f"  c = {[str(c) for c in F_old.c]}")
    print(f"  f = {[str(f) for f in F_old.f]}")
    print(f"  F = {[str(F) for F in F_old.F]}")
    print(f"  M = {F_old.M} = {float(F_old.M):.16f}")
    print(f"  d = {F_old.d} = {float(F_old.d):.16f}")
    print(f"  q = {F_old.q} = {float(F_old.q):.16f}")
    print()

    # --- Motion 3 competitor X ---
    k = F_old.k
    j = rec["j"]  # j=2
    t_float = rec["motions"]["M3"]["t"]
    t = to_q(t_float)

    c = F_old.c
    F = F_old.F
    f = F_old.f

    # Motion 3: F_i -> (1-t)F_i for i < j, f_j -> f_j + t*F_{j-1}
    # For k=3, j=2: f_0 -> (1-t)f_0, f_1 -> (1-t)f_1, f_2 -> f_2 + t*F_1
    f_X = []
    for i in range(k):
        if i < j:
            f_X.append(f[i] * (1 - t))
        elif i == j:
            f_X.append(f[j] + t * F[j - 1])
        else:
            f_X.append(f[i])

    # Verify sum = 1
    assert sum(f_X) == 1, f"f_X sum = {sum(f_X)} != 1"

    X = ck.ExactSeller.from_cf(list(c), f_X)

    print("--- X (M3 competitor, exact) ---")
    print(f"  c = {[str(cc) for cc in X.c]}")
    print(f"  f = {[str(ff) for ff in X.f]}")
    print(f"  t = {t} = {float(t):.16e}")
    print()

    # --- (a) Motion 3 parameter constraints ---
    print("=== (a) Motion 3 parameter constraints ===")
    B_prev = (1 - c[j - 1]) * F[j - 1]  # B_{j-1}
    B_curr = (1 - c[j]) * F[j]           # B_j
    print(f"  B_{j-1} = {B_prev} = {float(B_prev):.16f}")
    print(f"  B_{j}   = {B_curr} = {float(B_curr):.16f}")
    print(f"  B_{j-1} - B_j = {B_prev - B_curr} = {float(B_prev - B_curr):.16e}")
    strict_drop = B_prev > B_curr
    print(f"  Strict drop B_{j-1} > B_j: {strict_drop}")

    t_max = min(Q(1), (B_prev - B_curr) / B_prev)
    print(f"  t_max = min(1, (B_{j-1}-B_j)/B_{j-1}) = {t_max} = {float(t_max):.16e}")
    t_valid = Q(0) < t < t_max
    print(f"  0 < t < t_max: {t_valid}  (t={float(t):.6e}, t_max={float(t_max):.6e})")
    print()

    # --- K and lambda from LP ---
    gamma_lp = to_q(rec["gamma"])
    lam = 1 - gamma_lp
    K = gamma_lp / lam
    print("=== LP parameters (exact from float64) ===")
    print(f"  gamma_lp = {gamma_lp} = {float(gamma_lp):.16f}")
    print(f"  lambda   = {lam} = {float(lam):.16f}")
    print(f"  K        = {K} = {float(K):.16f}")
    print()

    # --- (b,c) H2 verification for competitor X ---
    print("=== (b,c) H2 verification for X ===")
    env_X = ck.ExactCanonicalEnv(X, K)

    # H2 condition 1: P(R_0) <= 1 where R_0 = max(c_old[-1], c_X[-1], max supp(Q1))
    # For this case, R_0 = c[-1] (top cost) since all buyers are <= c[-1] or = 1
    R0 = max(F_old.c[-1], X.c[-1])
    print(f"  R_0 = {R0} = {float(R0):.16f}")

    # P(R_0) = lambda * n_X(R_0)
    # n_X is only defined up to c_X[-1]; R_0 = c[-1] = c_X[-1] here
    n_lo, n_hi = env_X.n_interval(R0)
    P_R0_lo = lam * n_lo
    P_R0_hi = lam * n_hi
    print(f"  n_X(R_0) in [{float(n_lo):.10f}, {float(n_hi):.10f}]")
    print(f"  P(R_0) = lambda * n_X(R_0) in [{float(P_R0_lo):.10f}, {float(P_R0_hi):.10f}]")
    H2_cond1 = P_R0_hi <= 1
    print(f"  H2 condition 1 (P(R_0) <= 1): {H2_cond1}")
    print()

    # H2 condition 2: S_X <= 1
    # S_X = sum_i f_i^X * (1-c_i) * n_X(theta_i^X(1))
    #     = q_X * sum_i a_i^X * Y_i^X * n_X(theta_i^X(1))
    S_lo, S_hi, terms = env_X.score_interval()
    print(f"  S_X in [{float(S_lo):.10f}, {float(S_hi):.10f}]")
    print(f"  S_X > 1 (H2 condition 2 fails): {S_lo > 1}")
    print(f"  S_X <= 1 (H2 condition 2 holds): {S_hi <= 1}")
    print()
    print("  Per-term breakdown (theta_i, term_lo, term_hi):")
    for idx, (t_i, tl, th_val) in enumerate(terms):
        print(f"    i={idx+1}: theta={float(t_i):.10f}, term in [{float(tl):.10f}, {float(th_val):.10f}]")
    print()

    # --- Summary ---
    print("=== Summary ===")
    H2_holds_exact = H2_cond1 and (S_hi <= 1)
    H2_fails_exact = (not H2_cond1) or (S_lo > 1)
    print(f"  H2 condition 1 (P(R_0) <= 1): {H2_cond1}")
    print(f"  H2 condition 2 (S_X <= 1):    {S_hi <= 1} (S_X in [{float(S_lo):.10f}, {float(S_hi):.10f}])")
    print(f"  H2 holds (both conditions):   {H2_holds_exact}")
    print(f"  H2 definitively fails:        {H2_fails_exact}")
    print()

    if H2_fails_exact:
        print("  CONCLUSION: H2 fails exactly. The apparent eq.(10) violation (rhs10 > 0)")
        print("  is NOT a genuine counterexample to Theorem 3, because Theorem 3")
        print("  requires H1 AND H2 as hypotheses.")
    elif H2_holds_exact:
        print("  CONCLUSION: H2 holds exactly. The apparent eq.(10) violation would be")
        print("  a GENUINE counterexample to Theorem 3 (pending H1 verification).")
    else:
        print("  CONCLUSION: H2 status is undetermined (interval straddles 1).")
        print("  Need tighter tolerance or exact rational K from LP.")
    print()

    # --- Also verify S_X at X's OWN K* (for context) ---
    print("=== Context: S_X at X's own canonical K* ===")
    # Solve for K* where max(S_X, N_K(c_top)) = 1
    # We use interval bisection on K
    def gap_at_K(K_val: Q) -> tuple:
        env = ck.ExactCanonicalEnv(X, K_val)
        S_lo, S_hi, _ = env.score_interval(tol=Q(1, 10**15))
        n_top_lo, n_top_hi = env.n_interval(X.c[-1], tol=Q(1, 10**15))
        NK_top_lo = n_top_lo / (1 + K_val)
        NK_top_hi = n_top_hi / (1 + K_val)
        max_lo = max(S_lo, NK_top_lo)
        max_hi = max(S_hi, NK_top_hi)
        return max_lo - 1, max_hi - 1

    # Bisection for K*
    lo_K = Q(1, 2)
    hi_K = Q(20)
    for _ in range(60):
        mid_K = (lo_K + hi_K) / 2
        g_lo, g_hi = gap_at_K(mid_K)
        if g_lo > 0:
            hi_K = mid_K
        elif g_hi <= 0:
            lo_K = mid_K
        else:
            # Interval straddles 0, tighten tolerance
            lo_K = mid_K
    K_star_lo = lo_K
    K_star_hi = hi_K
    gamma_star_lo = K_star_lo / (1 + K_star_lo)
    gamma_star_hi = K_star_hi / (1 + K_star_hi)
    print(f"  K*_X in [{float(K_star_lo):.10f}, {float(K_star_hi):.10f}]")
    print(f"  gamma*_X in [{float(gamma_star_lo):.10f}, {float(gamma_star_hi):.10f}]")
    print(f"  gamma_lp(F_old) = {float(gamma_lp):.10f}")
    print(f"  gamma*_X > gamma_lp(F_old): {gamma_star_lo > gamma_lp}")
    print(f"  (Float report said d_gamma_vs_lp = {rec['motions']['M3']['d_gamma_vs_lp']:.3e})")


if __name__ == "__main__":
    main()
