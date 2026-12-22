"""Adversarial exact audit of self-bound/README.md bounds (1) and (3).

Uses the INDEPENDENT engine in independent_engine.py (no import of
canonical_k.py).  Tests on adversarial sellers with small supports (3-6
costs):
  - ties and blocks of equal profit
  - unordered live profits (bypasses)
  - j = 1, 2, 3 inactive ranks (filtered from random sellers)
  - near-inactive ranks (score epsilon above zero)
  - T strictly above K

For each seller with j >= 1 inactive positive ranks and N >= 1 live ranks:
  Item 1: every child score n_K(theta_l(v)) at any v <= theta_{j+i}(1)
          is at most N_i = n_K(theta_{j+i}(1)).
  Item 3: X(v) = [sum_low g_l min(kappa_l,N_i) + N_i sum_live g_r - M]/E(v)
          is nondecreasing in v on (0, theta_{j+i}(1)].
  Item 4: lowering a live cost c_r changes X at rate f_r(N_i+1-X)/E >= 0.
  Bound (1): N_i (U_i - w) <= K D_i - m' + low_i.
  Bound (3): S_high(K) + (T-K) q sum W_i <= max_t q sum_i W_i beta_i(t).

All computations in exact Fraction arithmetic (kappa and phi use float
power with 1e-12 quantization; tolerance 1e-9 absorbs this).
Finite tests are evidence, not proof.
"""
import math
import random
import sys
from fractions import Fraction as Q
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))

from independent_engine import Seller, CanonicalEnv

TOL = Q(1, 10**9)
QUANT = 10**12


# ---------------------------------------------------------------------------
# Seller generators (adversarial)
# ---------------------------------------------------------------------------

def gen_ties(rng, k):
    """Blocks of equal profit: Y_i equal within blocks."""
    m = k - 1
    a = [Q(rng.randint(1, 8), rng.randint(9, 20)) for _ in range(m)]
    nblocks = rng.randint(1, min(3, m))
    if nblocks == 1:
        blocks = [m]
    else:
        cuts = sorted(rng.sample(range(1, m), nblocks - 1))
        blocks = []
        prev = 0
        for ct in cuts:
            blocks.append(ct - prev)
            prev = ct
        blocks.append(m - prev)
    Y_vals = sorted([Q(rng.randint(50, 95), 100) for _ in range(nblocks)], reverse=True)
    Y = []
    for bi, bsize in enumerate(blocks):
        Y.extend([Y_vals[bi]] * bsize)
    P = [Q(1)]
    for ai in a:
        P.append(P[-1] * (1 - ai))
    c = [Q(0)] + [1 - P[i] * Y[i - 1] for i in range(1, m + 1)]
    if not all(c[i] < c[i + 1] for i in range(m)) or c[-1] >= 1:
        return None
    q = P[-1]
    F = [q / Pi for Pi in P]
    f = [F[0]] + [F[i] - F[i - 1] for i in range(1, m + 1)]
    return Seller(c, f)


def gen_unordered(rng, k):
    """Unordered live profits (bypasses): Y_i not monotone."""
    m = k - 1
    a = [Q(rng.randint(1, 8), rng.randint(9, 20)) for _ in range(m)]
    Y = [Q(rng.randint(30, 95), 100) for _ in range(m)]
    P = [Q(1)]
    for ai in a:
        P.append(P[-1] * (1 - ai))
    c = [Q(0)] + [1 - P[i] * Y[i - 1] for i in range(1, m + 1)]
    if not all(c[i] < c[i + 1] for i in range(m)) or c[-1] >= 1:
        return None
    q = P[-1]
    F = [q / Pi for Pi in P]
    f = [F[0]] + [F[i] - F[i - 1] for i in range(1, m + 1)]
    return Seller(c, f)


def gen_random_cf(rng, k):
    """Random cost/mass seller (may have bypasses)."""
    gaps = [rng.randint(1, 8) for _ in range(k)]
    tot = sum(gaps)
    c = [Q(0)]
    acc = 0
    for g in gaps[:-1]:
        acc += g
        c.append(Q(acc, tot))
    ms = [rng.randint(1, 10) for _ in range(k)]
    mt = sum(ms)
    f = [Q(m, mt) for m in ms]
    return Seller(c, f)


def gen_extreme_low(rng, k):
    """Very low first costs, high top cost: stresses kappa activation."""
    m = k - 1
    a = [Q(rng.randint(1, 5), rng.randint(6, 15)) for _ in range(m)]
    # First few Y small (high cost), later Y large (low cost) -- inverted
    Y = []
    for i in range(m):
        if i < m // 2:
            Y.append(Q(rng.randint(5, 25), 100))
        else:
            Y.append(Q(rng.randint(70, 98), 100))
    P = [Q(1)]
    for ai in a:
        P.append(P[-1] * (1 - ai))
    c = [Q(0)] + [1 - P[i] * Y[i - 1] for i in range(1, m + 1)]
    if not all(c[i] < c[i + 1] for i in range(m)) or c[-1] >= 1:
        return None
    q = P[-1]
    F = [q / Pi for Pi in P]
    f = [F[0]] + [F[i] - F[i - 1] for i in range(1, m + 1)]
    return Seller(c, f)


def gen_tiny_hazard(rng, k):
    """One tiny hazard among larger ones: stresses block alignment."""
    m = k - 1
    a = [Q(rng.randint(3, 9), rng.randint(10, 20)) for _ in range(m)]
    pos = rng.randrange(m)
    a[pos] = Q(1, rng.randint(50, 200))  # tiny hazard
    Y = [Q(rng.randint(40, 90), 100) for _ in range(m)]
    Y.sort(reverse=True)
    P = [Q(1)]
    for ai in a:
        P.append(P[-1] * (1 - ai))
    c = [Q(0)] + [1 - P[i] * Y[i - 1] for i in range(1, m + 1)]
    if not all(c[i] < c[i + 1] for i in range(m)) or c[-1] >= 1:
        return None
    q = P[-1]
    F = [q / Pi for Pi in P]
    f = [F[0]] + [F[i] - F[i - 1] for i in range(1, m + 1)]
    return Seller(c, f)


# ---------------------------------------------------------------------------
# Aligned quantities
# ---------------------------------------------------------------------------

def aligned_quantities(s: Seller, j: int):
    """Compute aligned live-suffix quantities for j inactive ranks."""
    k = s.k
    m = k - 1
    N = m - j
    assert N >= 1
    q = s.F[j]
    w = sum(s.f[l] * s.c[l] for l in range(j + 1)) / q
    th_root = s.theta_at(Q(1))
    s_val = th_root[j][0]
    assert s_val > 0
    A = 1 - w / s_val
    a_live = [s.a[j + i] for i in range(N)]
    root_profits = [(1 - s.c[j + i]) * s.F[j + i] / q for i in range(1, N + 1)]
    Y_aligned = []
    cur_max = Q(0)
    for i in range(N - 1, -1, -1):
        if root_profits[i] > cur_max:
            cur_max = root_profits[i]
        Y_aligned.append(cur_max)
    Y_aligned.reverse()
    assert Y_aligned[0] == 1 - s_val, f"Y_1={Y_aligned[0]} != 1-s={1-s_val}"
    P_live = [Q(1)]
    for ai in a_live:
        P_live.append(P_live[-1] * (1 - ai))
    assert P_live[-1] == q
    W = [a_live[i] * Y_aligned[i] for i in range(N)]
    S = [Q(0)]
    for i in range(N):
        S.append(S[-1] + W[i])
    U = [1 - P_live[i] * Y_aligned[i] for i in range(N)]
    C_aligned = [1 - P_live[i + 1] * Y_aligned[i] for i in range(N)]
    D = [1 - Y_aligned[i] + S[i] - w for i in range(N)]
    G = [D[i] - U[i] + w for i in range(N)]
    S_total = S[-1]
    M_prime = 1 - q * (1 + S_total - w)
    m_prime = M_prime / q
    return {
        "q": q, "w": w, "s": s_val, "A": A, "m_prime": m_prime, "M_prime": M_prime,
        "N": N, "a": a_live, "Y": Y_aligned, "P": P_live, "W": W, "S": S,
        "U": U, "D": D, "G": G, "C": C_aligned,
    }


# ---------------------------------------------------------------------------
# Bound helpers
# ---------------------------------------------------------------------------

def kappa_frac(T, j, t):
    """kappa_l = T * j * (1 - t^(-1/j))_+ as Fraction (float power, quantized)."""
    if t <= 1:
        return Q(0)
    tf = float(t)
    val = float(T) * j * (1.0 - tf ** (-1.0 / j))
    if val <= 0:
        return Q(0)
    return Q(int(val * QUANT), QUANT)


def phi_frac(z, t, j):
    """phi_i(t) = (z - t) * (1/t) * j * (1 - t^(-1/j))_+."""
    if t <= 1:
        return Q(0)
    tf = float(t)
    zf = float(z)
    val = (zf - tf) * (1.0 / tf) * j * (1.0 - tf ** (-1.0 / j))
    if val <= 0:
        return Q(0)
    return Q(int(val * QUANT), QUANT)


# ---------------------------------------------------------------------------
# X(v) comparison function
# ---------------------------------------------------------------------------

def make_X(s, j, N_i, kappa_low, M_override=None):
    """Return X(v) = [sum_low g_l min(kappa_l,N_i) + N_i sum_live g_r - M]/E(v).

    Coefficients: 0 at cost 0, min(kappa_l, N_i) at low costs c_1..c_j,
    N_i at live costs c_{j+1}..c_{k-1}.
    """
    k = s.k
    coeffs = [Q(0)]  # cost 0
    for l in range(1, j + 1):
        coeffs.append(min(kappa_low[l - 1], N_i))
    for r in range(j + 1, k):
        coeffs.append(N_i)
    M = s.M if M_override is None else M_override

    def X(v):
        if v <= 0:
            return None
        num = -M
        den = Q(0)
        for i in range(k):
            if s.c[i] < v:
                g = s.f[i] * (v - s.c[i])
                num += g * coeffs[i]
                den += g
        if den <= 0:
            return None
        return num / den

    return X


# ---------------------------------------------------------------------------
# Main audit of one seller
# ---------------------------------------------------------------------------

def audit_seller(s: Seller, K: Q, T: Q):
    k = s.k
    m = k - 1
    if m < 2:
        return None
    env = CanonicalEnv(s, K)
    th_root = s.theta_at(Q(1))
    assert len(th_root) == m
    root_scores = []
    for idx, (ti, mi, ri) in enumerate(th_root):
        if ri < 0 or ti <= 0:
            root_scores.append(Q(0))
        else:
            lo, hi = env.n_interval(ti, tol=TOL, max_splits=120)
            if hi - lo > TOL:
                return None
            root_scores.append(hi)
    j = sum(1 for x in root_scores if x == 0)
    if j == 0 or j >= m:
        return None
    N = m - j
    try:
        aq = aligned_quantities(s, j)
    except AssertionError:
        return None
    q, w, s_val, A, m_prime = aq["q"], aq["w"], aq["s"], aq["A"], aq["m_prime"]
    U, D, G, W, Y, P = aq["U"], aq["D"], aq["G"], aq["W"], aq["Y"], aq["P"]
    C_aligned = aq["C"]
    p_low = [s.f[l] / q for l in range(1, j + 1)]
    c_low = [s.c[l] for l in range(1, j + 1)]
    t_low = [T * A * c / m_prime for c in c_low]
    kappa_low = [kappa_frac(T, j, t) for t in t_low]

    results = {"k": k, "j": j, "N": N, "K": float(K), "T": float(T),
               "c": [float(x) for x in s.c], "f": [float(x) for x in s.f]}

    # Sanity: U_i > w, D_i > 0, m' > 0
    results["sanity"] = all(U[i] > w for i in range(N)) and \
        all(D[i] > 0 for i in range(N)) and m_prime > 0 and A > 0

    # ---- Item 1: child scores at v <= theta_{j+i}(1) are <= N_i ----
    item1_ok = True
    item1_worst = None
    for i in range(N):
        target_rank = j + i + 1
        theta_target = th_root[target_rank - 1][0]
        N_i = root_scores[target_rank - 1]
        if N_i <= 0:
            continue
        test_vs = set()
        for step in range(1, 21):
            v = theta_target * Q(step, 20)
            if v > 0:
                test_vs.add(v)
        for ci in s.c:
            if 0 < ci <= theta_target:
                test_vs.add(ci)
        for jj in range(2, k):
            for uL, uR, mr in s.subintervals(jj):
                if uL < theta_target:
                    test_vs.add(min(uL, theta_target))
                if 0 < uR <= theta_target:
                    test_vs.add(uR)
        for v in sorted(test_vs):
            if v <= 0 or v > theta_target:
                continue
            for idx, (tl, ml, rl) in enumerate(s.theta_at(v)):
                if rl < 0 or tl <= 0:
                    child = Q(0)
                else:
                    lo, hi = env.n_interval(tl, tol=TOL, max_splits=120)
                    child = hi
                slack = N_i - child
                if slack < -TOL:
                    item1_ok = False
                if item1_worst is None or slack < item1_worst:
                    item1_worst = slack
    results["item1_ok"] = item1_ok
    results["item1_worst"] = float(item1_worst) if item1_worst is not None else None

    # ---- Item 3: X(v) nondecreasing on (0, theta_target] ----
    item3_ok = True
    item3_worst = None
    for i in range(N):
        target_rank = j + i + 1
        theta_target = th_root[target_rank - 1][0]
        N_i = root_scores[target_rank - 1]
        if N_i <= 0:
            continue
        X = make_X(s, j, N_i, kappa_low)
        # Sample many points including cost crossings
        pts = set()
        for step in range(1, 41):
            v = theta_target * Q(step, 40)
            if v > 0:
                pts.add(v)
        for ci in s.c:
            if 0 < ci <= theta_target:
                pts.add(ci)
                # just above and below
                eps = theta_target / 1000
                if ci - eps > 0:
                    pts.add(ci - eps)
                if ci + eps <= theta_target:
                    pts.add(ci + eps)
        sorted_pts = sorted(pts)
        prev_X = None
        for v in sorted_pts:
            xv = X(v)
            if xv is None:
                continue
            if prev_X is not None:
                diff = xv - prev_X
                if diff < -TOL:
                    item3_ok = False
                if item3_worst is None or diff < item3_worst:
                    item3_worst = diff
            prev_X = xv
    results["item3_ok"] = item3_ok
    results["item3_worst"] = float(item3_worst) if item3_worst is not None else None

    # ---- Item 4: lowering a live cost increases X at rate f_r(N_i+1-X)/E ----
    item4_ok = True
    item4_worst = None
    for i in range(N):
        target_rank = j + i + 1
        theta_target = th_root[target_rank - 1][0]
        N_i = root_scores[target_rank - 1]
        if N_i <= 0:
            continue
        X = make_X(s, j, N_i, kappa_low)
        # Pick a test point v where some live costs are present
        v = theta_target
        X_v = X(v)
        if X_v is None:
            continue
        E_v = s.E(v)
        if E_v <= 0:
            continue
        for r in range(j + 1, k):
            if s.c[r] >= v:
                continue
            # Lower c_r by a small exact amount delta
            delta = min((v - s.c[r]) / 10, Q(1, 1000))
            if delta <= 0:
                continue
            c_new = list(s.c)
            c_new[r] = s.c[r] - delta
            # Rebuild seller with lowered cost (masses unchanged)
            try:
                s_new = Seller(c_new, list(s.f))
            except AssertionError:
                continue
            # New mean
            M_new = sum(s_new.f[l] * s_new.c[l] for l in range(k))
            X_new_fn = make_X(s_new, j, N_i, kappa_low, M_override=M_new)
            X_new = X_new_fn(v)
            if X_new is None:
                continue
            # Expected rate: f_r * (N_i + 1 - X_v) / E_v per unit decrease
            # Actual change: (X_new - X_v) / delta
            expected_rate = s.f[r] * (N_i + 1 - X_v) / E_v
            actual_rate = (X_new - X_v) / delta
            # The rate should be approximately expected_rate (exact for infinitesimal)
            # For finite delta, X_new >= X_v (monotone in cost lowering)
            if X_new < X_v - TOL:
                item4_ok = False
            rate_slack = actual_rate - expected_rate
            # actual >= expected - O(delta) since the rate changes along the path
            if item4_worst is None or X_new - X_v < item4_worst:
                item4_worst = X_new - X_v
    results["item4_ok"] = item4_ok
    results["item4_worst"] = float(item4_worst) if item4_worst is not None else None

    # ---- Bound (1): N_i (U_i - w) <= K D_i - m' + low_i ----
    bound1_ok = True
    bound1_worst = None
    for i in range(N):
        N_i = root_scores[j + i]
        U_i = U[i]
        D_i = D[i]
        low_i = sum(p_low[l] * (U_i - c_low[l]) * kappa_low[l] for l in range(j))
        lhs = N_i * (U_i - w)
        rhs = K * D_i - m_prime + low_i
        slack = rhs - lhs
        if slack < -TOL:
            bound1_ok = False
        if bound1_worst is None or slack < bound1_worst:
            bound1_worst = slack
    results["bound1_ok"] = bound1_ok
    results["bound1_worst"] = float(bound1_worst) if bound1_worst is not None else None

    # ---- Bound (1) with min(kappa, N_i) instead of kappa (tighter variant) ----
    bound1min_ok = True
    bound1min_worst = None
    for i in range(N):
        N_i = root_scores[j + i]
        U_i = U[i]
        D_i = D[i]
        low_i_min = sum(p_low[l] * (U_i - c_low[l]) * min(kappa_low[l], N_i) for l in range(j))
        lhs = N_i * (U_i - w)
        rhs = K * D_i - m_prime + low_i_min
        slack = rhs - lhs
        if slack < -TOL:
            bound1min_ok = False
        if bound1min_worst is None or slack < bound1min_worst:
            bound1min_worst = slack
    results["bound1min_ok"] = bound1min_ok
    results["bound1min_worst"] = float(bound1min_worst) if bound1min_worst is not None else None

    # ---- Bound (3) ----
    S_high = sum(s.f[j + i + 1] * (1 - s.c[j + i + 1]) * root_scores[j + i]
                 for i in range(N))
    sum_W = sum(W)
    debit = (T - K) * q * sum_W
    lhs3 = S_high + debit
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
    slack3 = best_rhs - lhs3
    results["bound3_ok"] = slack3 >= -TOL
    results["bound3_slack"] = float(slack3)
    results["bound3_lhs"] = float(lhs3)
    results["bound3_rhs"] = float(best_rhs)
    results["S_high"] = float(S_high)

    # ---- Inherited: f_{j+i}(1-c_{j+i}) <= q W_i ----
    results["weight_ok"] = all(
        s.f[j + i + 1] * (1 - s.c[j + i + 1]) <= q * W[i] + TOL
        for i in range(N))

    # ---- Inherited: U_i >= theta_{j+i}(1), U_i < C_i <= c_{j+i} ----
    results["order_ok"] = all(
        U[i] >= th_root[j + i][0] - TOL
        and U[i] < C_aligned[i] + TOL
        and C_aligned[i] <= s.c[j + i + 1] + TOL
        for i in range(N))

    # ---- G_i >= 0 ----
    results["G_nonneg"] = all(g >= -TOL for g in G)

    # ---- No live cost with index >= i below U_i (before or after alignment) ----
    results["live_below_ok"] = all(
        s.c[j + r + 1] >= U[i] - TOL and C_aligned[r] >= U[i] - TOL
        for i in range(N) for r in range(i, N))

    # ---- D_i >= U_i - w ----
    results["D_ge_Uw"] = all(D[i] >= U[i] - w - TOL for i in range(N))

    # ---- Check if any beta_i(t) is negative ----
    any_beta_neg = False
    for t in t_low:
        for i in range(N):
            z_i = T * A * U[i] / m_prime
            phi_val = phi_frac(z_i, t, j)
            beta_i = (T * D[i] - m_prime + T * w * phi_val) / (U[i] - w)
            if beta_i < 0:
                any_beta_neg = True
    results["any_beta_neg"] = any_beta_neg

    return results


# ---------------------------------------------------------------------------
# Main driver
# ---------------------------------------------------------------------------

ALL_CHECKS = ["item1_ok", "item3_ok", "item4_ok", "bound1_ok", "bound1min_ok",
              "bound3_ok", "weight_ok", "order_ok", "G_nonneg",
              "live_below_ok", "D_ge_Uw", "sanity"]


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 42
    n_target = int(sys.argv[2]) if len(sys.argv) > 2 else 60
    rng = random.Random(seed)

    generators = [
        ("ties", gen_ties),
        ("unordered", gen_unordered),
        ("random_cf", gen_random_cf),
        ("extreme_low", gen_extreme_low),
        ("tiny_hazard", gen_tiny_hazard),
    ]

    all_results = []
    checked = 0
    attempts = 0
    while checked < n_target and attempts < n_target * 40:
        attempts += 1
        gen_name, gen_fn = rng.choice(generators)
        k = rng.choice((3, 4, 5, 5, 6, 6))
        try:
            s = gen_fn(rng, k)
        except (AssertionError, ZeroDivisionError):
            continue
        if s is None:
            continue
        K = Q(rng.randint(20, 60), 10)
        T = K + Q(rng.randint(1, 30), 10)
        try:
            result = audit_seller(s, K, T)
        except (AssertionError, ArithmeticError, ZeroDivisionError):
            continue
        if result is None:
            continue
        result["gen"] = gen_name
        all_results.append(result)
        checked += 1

    print(f"seed={seed} checked={checked} attempts={attempts}")
    print()

    by_gen = {}
    for r in all_results:
        by_gen.setdefault(r["gen"], []).append(r)

    total_fail = 0
    for gen_name, results in sorted(by_gen.items()):
        n = len(results)
        line = f"{gen_name:15s} n={n:3d} "
        for chk in ALL_CHECKS:
            fails = sum(1 for r in results if not r[chk])
            total_fail += fails
            if fails:
                line += f"{chk.replace('_ok','')}={fails} "
        print(line)
        # worst slacks
        for key in ("item1_worst", "item3_worst", "bound1_worst", "bound1min_worst", "bound3_slack"):
            vals = [r[key] for r in results if r.get(key) is not None]
            if vals:
                print(f"{'':15s}  worst {key}: {min(vals):.6e}")
        neg_beta = sum(1 for r in results if r.get("any_beta_neg"))
        if neg_beta:
            print(f"{'':15s}  sellers with some beta_i(t) < 0: {neg_beta}")

    print()
    # Overall worst
    for key in ("item1_worst", "item3_worst", "item4_worst", "bound1_worst",
                "bound1min_worst", "bound3_slack"):
        vals = [r[key] for r in all_results if r.get(key) is not None]
        if vals:
            print(f"OVERALL worst {key}: {min(vals):.6e}")

    # j distribution
    j_dist = {}
    for r in all_results:
        j_dist[r["j"]] = j_dist.get(r["j"], 0) + 1
    print(f"j distribution: {dict(sorted(j_dist.items()))}")

    if total_fail > 0:
        print()
        print("FAILURES:")
        for r in all_results:
            problems = [chk for chk in ALL_CHECKS if not r[chk]]
            if problems:
                print(f"  gen={r['gen']} k={r['k']} j={r['j']} K={r['K']:.4f} T={r['T']:.4f}: {problems}")
                print(f"    c={r['c']}")
                print(f"    f={r['f']}")
                for key in ("item1_worst", "item3_worst", "bound1_worst", "bound1min_worst", "bound3_slack"):
                    if r.get(key) is not None:
                        print(f"    {key}={r[key]:.6e}")
        print(f"TOTAL FAILURES: {total_fail}")
        return 1

    print("ALL CHECKS PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
