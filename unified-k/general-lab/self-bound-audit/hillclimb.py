"""Hill-climb to minimise the slack of bounds (1) and (3).

Starts from random admissible sellers and perturbs costs/masses to reduce
the minimum slack across all live targets.  Looks for a negative slack
(counterexample).  Uses the independent exact engine for score evaluation
and float for the outer optimization loop (scores are re-verified exactly
at each accepted step).

Usage: python3 -B hillclimb.py [seed] [iterations] [restarts]
"""
import math
import random
import sys
from fractions import Fraction as Q
from pathlib import Path

sys.dont_write_bytecode = True
sys.setrecursionlimit(10000)
sys.path.insert(0, str(Path(__file__).resolve().parent))

from independent_engine import Seller, CanonicalEnv
from audit_bounds import (aligned_quantities, kappa_frac, phi_frac, TOL, QUANT)


def compute_slacks(s: Seller, K: Q, T: Q):
    """Return (min_bound1_slack, bound3_slack, j, N) or None."""
    k = s.k
    m = k - 1
    if m < 2:
        return None
    try:
        env = CanonicalEnv(s, K)
        th_root = s.theta_at(Q(1))
        root_scores = []
        for idx, (ti, mi, ri) in enumerate(th_root):
            if ri < 0 or ti <= 0:
                root_scores.append(Q(0))
            else:
                lo, hi = env.n_interval(ti, tol=Q(1, 10**8), max_splits=80)
                if hi - lo > Q(1, 10**8):
                    return None
                root_scores.append(hi)
        j = sum(1 for x in root_scores if x == 0)
        if j == 0 or j >= m:
            return None
        N = m - j
        aq = aligned_quantities(s, j)
    except (AssertionError, ArithmeticError, ZeroDivisionError):
        return None
    q, w, A, m_prime = aq["q"], aq["w"], aq["A"], aq["m_prime"]
    U, D, W = aq["U"], aq["D"], aq["W"]
    p_low = [s.f[l] / q for l in range(1, j + 1)]
    c_low = [s.c[l] for l in range(1, j + 1)]
    t_low = [T * A * c / m_prime for c in c_low]
    kappa_low = [kappa_frac(T, j, t) for t in t_low]

    # Bound (1) slacks
    b1_slacks = []
    for i in range(N):
        N_i = root_scores[j + i]
        low_i = sum(p_low[l] * (U[i] - c_low[l]) * kappa_low[l] for l in range(j))
        slack = (K * D[i] - m_prime + low_i) - N_i * (U[i] - w)
        b1_slacks.append(float(slack))
    min_b1 = min(b1_slacks) if b1_slacks else float("inf")

    # Bound (3) slack
    S_high = sum(s.f[j + i + 1] * (1 - s.c[j + i + 1]) * root_scores[j + i]
                 for i in range(N))
    sum_W = sum(W)
    lhs3 = S_high + (T - K) * q * sum_W
    best_rhs = None
    for t in t_low:
        rhs_t = Q(0)
        for i in range(N):
            z_i = T * A * U[i] / m_prime
            phi_val = phi_frac(z_i, t, j)
            beta_i = (T * D[i] - m_prime + T * w * phi_val) / (U[i] - w)
            rhs_t += W[i] * beta_i
        rhs_t *= q
        if best_rhs is None or rhs_t > best_rhs:
            best_rhs = rhs_t
    b3_slack = float(best_rhs - lhs3)

    return min_b1, b3_slack, j, N


def random_seller(rng, k):
    """Random seller via random costs and masses."""
    gaps = [rng.randint(1, 10) for _ in range(k)]
    tot = sum(gaps)
    c = [Q(0)]
    acc = 0
    for g in gaps[:-1]:
        acc += g
        c.append(Q(acc, tot))
    ms = [rng.randint(1, 12) for _ in range(k)]
    mt = sum(ms)
    f = [Q(m, mt) for m in ms]
    try:
        return Seller(c, f)
    except AssertionError:
        return None


def perturb(s: Seller, rng, scale=0.05):
    """Perturb costs and masses slightly, return new Seller or None."""
    k = s.k
    c = list(s.c)
    f = list(s.f)
    # Perturb interior costs
    for i in range(1, k - 1):
        if rng.random() < 0.5:
            delta = Q(rng.randint(-100, 100), 1000) * scale
            new_c = c[i] + delta
            if c[i - 1] < new_c < c[i + 1]:
                c[i] = new_c
    # Perturb top cost
    if rng.random() < 0.3:
        delta = Q(rng.randint(-100, 100), 1000) * scale
        new_c = c[-1] + delta
        if c[-2] < new_c < 1:
            c[-1] = new_c
    # Perturb masses
    for i in range(k):
        if rng.random() < 0.3:
            delta = Q(rng.randint(-50, 50), 1000) * scale
            new_f = f[i] + delta
            if new_f > 0:
                f[i] = new_f
    # Renormalize masses
    tot = sum(f)
    f = [x / tot for x in f]
    try:
        return Seller(c, f)
    except AssertionError:
        return None


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    iterations = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    restarts = int(sys.argv[3]) if len(sys.argv) > 3 else 20
    rng = random.Random(seed)

    best_overall = float("inf")
    best_config = None
    total_evaluated = 0

    for restart in range(restarts):
        k = rng.choice((4, 5, 6))
        s = random_seller(rng, k)
        if s is None:
            continue
        K = Q(rng.randint(25, 55), 10)
        T = K + Q(rng.randint(5, 40), 10)

        result = compute_slacks(s, K, T)
        if result is None:
            continue
        cur_b1, cur_b3, cur_j, cur_N = result
        cur_score = min(cur_b1, cur_b3)
        total_evaluated += 1

        # Hill-climb
        scale = 0.1
        for it in range(iterations):
            s_new = perturb(s, rng, scale)
            if s_new is None:
                scale *= 0.95
                continue
            result = compute_slacks(s_new, K, T)
            total_evaluated += 1
            if result is None:
                scale *= 0.95
                continue
            new_b1, new_b3, new_j, new_N = result
            new_score = min(new_b1, new_b3)
            if new_score < cur_score:
                s = s_new
                cur_b1, cur_b3, cur_j, cur_N = new_b1, new_b3, new_j, new_N
                cur_score = new_score
                scale = min(0.2, scale * 1.05)
                if cur_score < best_overall:
                    improved = cur_score < best_overall * 0.95
                    best_overall = cur_score
                    best_config = (list(s.c), list(s.f), K, T, cur_j, cur_N,
                                   cur_b1, cur_b3)
                    if improved:
                        print(f"  new best: {cur_score:.6e} (b1={cur_b1:.3e}, b3={cur_b3:.3e}) "
                              f"j={cur_j} N={cur_N} K={float(K):.3f} T={float(T):.3f}", flush=True)
            else:
                scale *= 0.98
            if scale < 1e-4:
                break

    print()
    print(f"restarts={restarts} iterations={iterations} evaluated={total_evaluated}")
    print(f"best overall min slack: {best_overall:.6e}")
    if best_config:
        c, f, K, T, j, N, b1, b3 = best_config
        print(f"  k={len(c)} j={j} N={N} K={float(K):.6f} T={float(T):.6f}")
        print(f"  bound1 slack={b1:.6e}  bound3 slack={b3:.6e}")
        print(f"  c={[float(x) for x in c]}")
        print(f"  f={[float(x) for x in f]}")
    if best_overall < -1e-9:
        print("NEGATIVE SLACK FOUND -- POTENTIAL COUNTEREXAMPLE")
        return 1
    print("No negative slack found")
    return 0


if __name__ == "__main__":
    sys.exit(main())
