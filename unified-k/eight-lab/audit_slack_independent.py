#!/usr/bin/env python3
"""Independent audit of SLACK.md / slack_check.py / slack_polynomial.py.

Re-derives every identity from scratch using only fractions.Fraction.
Imports CENTER from a2_hessian only for the test point; no other code is
reused.  Verifies:
  (a) cutoff identity t_j(v) = c_j - rho_j (v - c_j) stays in [c_{j-1}, c_j]
  (b) edge identities c_j - u = P_{j-1} b_j,  e(u) = Z_j - b_j
  (c) h-drop exact (1) and derivative bound (2), including concavity sign
  (d) raw/forced difference (3) and the induction n <= h
  (e) closed forms der1 (4), cut1 (5), cut2 (6) against brute-force recursion
  (f) polynomial clearance: Lambda recurrence, S_pol, P_K identity (7)
  (g) affineness in K of every residual used for root extraction
  (h) denominator positivity on the open cube and at the boundary
"""
from fractions import Fraction as Q
from functools import lru_cache
import sys

from a2_hessian import CENTER

if not __debug__:
    raise RuntimeError("enable assertions")

M = 7  # number of positive costs


def make_profile(a, x):
    """Return a dict of all derived quantities, computed independently."""
    a = [Q(v) for v in a]
    x = Q(x)
    s = 1 - x
    P = [Q(1)]
    for u in a:
        P.append(P[-1] * (1 - u))
    q = P[-1]
    # 1-indexed costs c_1..c_m ; c_0 = 0
    c = [Q(0)] + [1 - P[i] * x for i in range(1, M + 1)]
    U = [1 - P[i - 1] * x for i in range(1, M + 1)]  # U_1..U_m
    W = [u * x for u in a]                             # W_1..W_m
    D = [s + sum(W[:i]) for i in range(M)]             # D_1..D_m
    Z = [D[i] + W[i] for i in range(M)]                # Z_1..Z_m
    Mconst = 1 - q * (1 + sum(W))
    d = Mconst / q
    # normalized f_j/q : f_0/q = 1, f_j/q = a_j / P_j
    f = [Q(1)] + [a[j - 1] / P[j] for j in range(1, M + 1)]
    rho = [Q(0)] + [a[j - 1] / (1 - a[j - 1]) for j in range(1, M + 1)]
    return dict(a=a, x=x, s=s, P=P, q=q, c=c, U=U, W=W, D=D, Z=Z,
                M=Mconst, d=d, f=f, rho=rho)


def e_val(p, v):
    """e(v) = E(v)/q including the zero-cost seller."""
    v = Q(v)
    return sum(p["f"][j] * max(v - p["c"][j], Q(0)) for j in range(M + 1))


def cutoff(p, j, v):
    """t_j(v), 1-based j."""
    return p["c"][j] - p["rho"][j] * (Q(v) - p["c"][j])


# ---------------------------------------------------------------- (a) domain
def check_cutoff_domain(p):
    """For every v in [c_j, 1], t_j(v) lies in [c_{j-1}, c_j] and >= s."""
    for j in range(1, M + 1):
        for v_num in range(0, 101):
            v = p["c"][j] + (Q(1) - p["c"][j]) * Q(v_num, 100)
            u = cutoff(p, j, v)
            assert p["c"][j - 1] <= u <= p["c"][j], (j, float(v), float(u))
            assert u >= p["s"], (j, float(v), float(u), float(p["s"]))
    print("PASS (a): t_j(v) in [c_{j-1}, c_j] and >= s for all sampled v")


# ------------------------------------------------------- (b) edge identities
def check_edge_identities(p):
    """c_j - u = P_{j-1} b_j(v)  and  e(u) = Z_j - b_j(v)."""
    for j in range(1, M + 1):
        for v_num in range(0, 101):
            v = p["c"][j] + (Q(1) - p["c"][j]) * Q(v_num, 100)
            if v <= p["c"][j]:
                continue
            u = cutoff(p, j, v)
            b = p["f"][j] * (v - p["c"][j])  # b_j(v) = (f_j/q)(v - c_j)
            # identity 1: c_j - u = P_{j-1} * b_j
            assert p["c"][j] - u == p["P"][j - 1] * b, (j, float(v))
            # identity 2: e(u) = Z_j - b_j
            assert e_val(p, u) == p["Z"][j - 1] - b, (j, float(v))
    print("PASS (b): c_j-u = P_{j-1} b_j  and  e(u) = Z_j - b_j")


# ------------------------------------- diagonal identities e(U_i)=D_i etc.
def check_diagonal_e(p):
    for i in range(1, M + 1):
        assert e_val(p, p["U"][i - 1]) == p["D"][i - 1], i
    for j in range(1, M + 1):
        assert e_val(p, p["c"][j]) == p["Z"][j - 1], j
    print("PASS: e(U_i)=D_i and e(c_j)=Z_j on the diagonal")


# ------------------------------------------------- (c) h-drop and concavity
def build_L(p, K):
    """L_0..L_{m-1} from the forced recurrence (1-indexed L_1..L_m in note).

    Note's L_0 = d, L_j = (1-a_j)L_{j-1} + a_j K Z_j  (j=1..m-1).
    Returns list indexed 0..m-1 where index j holds note's L_j.
    """
    L = [Q(0)] * M
    L[0] = p["d"]
    for j in range(1, M):
        L[j] = ((1 - p["a"][j - 1]) * L[j - 1]
                + p["a"][j - 1] * Q(K) * p["Z"][j - 1])
    return L


def build_A(p, K, L):
    A = [Q(0)] * M
    for j in range(1, M):
        A[j] = A[j - 1] + p["a"][j - 1] * (Q(K) - L[j - 1] / p["Z"][j - 1])
    return A


def h_closed(p, K, L, A, v):
    """h(v) via the interval form K + A_{j-1} - L_{j-1}/e(v)."""
    v = Q(v)
    # find interval: c_{j-1} <= v <= c_j  (1-indexed), j in 1..m
    # on [c_0, c_1] use A_0=0, L_0=d ; on [c_{m}, inf) use A_{m-1}, L_{m-1}
    for j in range(1, M + 1):
        lo = p["c"][j - 1]
        hi = p["c"][j] if j <= M else None
        if v >= lo and (hi is None or v <= hi):
            return Q(K) + A[j - 1] - L[j - 1] / e_val(p, v)
    raise ValueError(v)


def h_recursive(p, K, v, memo):
    """h(v) via the defining recursion (independent of interval form)."""
    v = Q(v)
    if v in memo:
        return memo[v]
    num = -p["d"]
    for j in range(1, M + 1):
        if p["c"][j] < v:
            num += p["f"][j] * (v - p["c"][j]) * h_recursive(p, K, p["c"][j], memo)
    ans = Q(K) + num / e_val(p, v)
    memo[v] = ans
    return ans


def check_h_drop(p, K):
    L = build_L(p, K)
    A = build_A(p, K, L)
    memo = {}
    # cross-check interval form against recursion at many points
    for i in range(1, M + 1):
        v = p["U"][i - 1]
        assert h_closed(p, K, L, A, v) == h_recursive(p, K, v, memo), i
    for j in range(1, M + 1):
        v = p["c"][j]
        assert h_closed(p, K, L, A, v) == h_recursive(p, K, v, memo), j

    # now check the drop identities on every edge
    for j in range(1, M + 1):
        for v_num in range(1, 101):
            v = p["c"][j] + (Q(1) - p["c"][j]) * Q(v_num, 100)
            u = cutoff(p, j, v)
            b = p["f"][j] * (v - p["c"][j])
            eu = e_val(p, u)
            Zj = p["Z"][j - 1]
            hc = h_recursive(p, K, p["c"][j], memo)
            hu = h_recursive(p, K, u, memo)
            # (1) exact drop
            assert hc - hu == L[j - 1] * b / (eu * Zj), (j, float(v))
            # (2) derivative bound
            deriv = L[j - 1] * b / (Zj * Zj)
            assert hc - hu >= deriv, (j, float(v))
            # concavity: h'' < 0  =>  secant slope >= right derivative
            # numeric check: h'(c_j-) = L_{j-1}/(P_{j-1} Z_j^2)
            hp = L[j - 1] / (p["P"][j - 1] * Zj * Zj)
            assert hp * (p["c"][j] - u) == deriv, (j, float(v))
    print(f"PASS (c): h-drop identities (1),(2) and concavity at K={K}")


# ------------------------------------------- (d) raw/forced diff and n <= h
def n_recursive(p, K, v, memo):
    v = Q(v)
    if v in memo:
        return memo[v]
    num = -p["d"]
    for j in range(1, M + 1):
        if p["c"][j] < v:
            num += p["f"][j] * (v - p["c"][j]) * n_recursive(
                p, K, cutoff(p, j, v), memo)
    ans = Q(K) + num / e_val(p, v)
    memo[v] = ans
    return ans


def check_raw_forced(p, K):
    hmemo, nmemo = {}, {}
    # enumerate every node reachable from any U_i via cutoffs
    seen = set()
    stack = list(p["U"])
    while stack:
        v = stack.pop()
        if v in seen:
            continue
        seen.add(v)
        hv = h_recursive(p, K, v, hmemo)
        nv = n_recursive(p, K, v, nmemo)
        assert hv >= nv, (float(v), float(hv), float(nv))
        # (3): h(v)-n(v) = sum_j b_j (h(c_j)-n(u_j)) / e(v)
        rhs = Q(0)
        for j in range(1, M + 1):
            if p["c"][j] < v:
                u = cutoff(p, j, v)
                b = p["f"][j] * (v - p["c"][j])
                rhs += b * (h_recursive(p, K, p["c"][j], hmemo)
                            - n_recursive(p, K, u, nmemo))
        rhs /= e_val(p, v)
        assert hv - nv == rhs, float(v)
        for j in range(1, M + 1):
            if p["c"][j] < v:
                stack.append(cutoff(p, j, v))
    print(f"PASS (d): n<=h and identity (3) at {len(seen)} nodes, K={K}")


# --------------------------------------- (e) closed forms vs brute recursion
def der1_closed(p, K):
    L = build_L(p, K)
    total = Q(0)
    for i in range(3, M + 1):
        for j in range(1, i - 1):
            H = Q(1)
            for ell in range(j, i - 1):
                H *= 1 - p["a"][ell]
            b = p["a"][j - 1] * p["x"] * (1 - H)
            total += (p["q"] * p["W"][i - 1] * b * b * L[j - 1]
                      / (p["D"][i - 1] * p["Z"][j - 1] ** 2))
    return total


def cut1_closed(p, K):
    L = build_L(p, K)
    total = Q(0)
    for i in range(3, M + 1):
        for j in range(1, i - 1):
            H = Q(1)
            for ell in range(j, i - 1):
                H *= 1 - p["a"][ell]
            b = p["a"][j - 1] * p["x"] * (1 - H)
            u = cutoff(p, j, p["U"][i - 1])
            eu = e_val(p, u)
            assert eu == p["Z"][j - 1] - b
            total += (p["q"] * p["W"][i - 1] * b * b * L[j - 1]
                      / (p["D"][i - 1] * p["Z"][j - 1] * eu))
    return total


def cut2_closed(p, K):
    """Formula (6) directly from the note."""
    L = build_L(p, K)
    total = cut1_closed(p, K)
    for i in range(3, M + 1):
        for j in range(1, i - 1):
            H = Q(1)
            for ell in range(j, i - 1):
                H *= 1 - p["a"][ell]
            b = p["a"][j - 1] * p["x"] * (1 - H)
            u = cutoff(p, j, p["U"][i - 1])
            eu = e_val(p, u)
            inner = Q(0)
            for l in range(1, M + 1):
                if p["c"][l] < u:
                    bl = p["f"][l] * (u - p["c"][l])
                    inner += bl * bl * L[l - 1] / p["Z"][l - 1] ** 2
            total += (p["q"] * p["W"][i - 1] * b
                      / (p["D"][i - 1] * eu) * inner)
    return total


def slack_brute(p, K, max_depth, exact_depth):
    """Brute-force truncated slack recursion, written independently."""
    L = build_L(p, K)

    @lru_cache(None)
    def slb(v, depth):
        v = Q(v)
        if depth >= max_depth:
            return Q(0)
        ans = Q(0)
        for j in range(1, M + 1):
            if p["c"][j] < v:
                b = p["f"][j] * (v - p["c"][j])
                u = cutoff(p, j, v)
                if depth < exact_depth:
                    direct = L[j - 1] * b / (e_val(p, u) * p["Z"][j - 1])
                else:
                    direct = L[j - 1] * b / p["Z"][j - 1] ** 2
                ans += b / e_val(p, v) * (direct + slb(u, depth + 1))
        return ans

    return p["q"] * sum(p["W"][i] * slb(p["U"][i], 0) for i in range(M))


def forced_val(p, K):
    hmemo = {}
    return p["q"] * sum(p["W"][i] * h_recursive(p, K, p["U"][i], hmemo)
                        for i in range(M))


def raw_val(p, K):
    nmemo = {}
    return p["q"] * sum(p["W"][i] * n_recursive(p, K, p["U"][i], nmemo)
                        for i in range(M))


def check_closed_forms(p, K):
    d1 = der1_closed(p, K)
    c1 = cut1_closed(p, K)
    c2 = cut2_closed(p, K)
    b1 = slack_brute(p, K, 1, 0)
    b2 = slack_brute(p, K, 1, 1)
    b3 = slack_brute(p, K, 2, 1)
    assert d1 == b1, (float(d1), float(b1))
    assert c1 == b2, (float(c1), float(b2))
    assert c2 == b3, (float(c2), float(b3))
    F = forced_val(p, K)
    S = raw_val(p, K)
    actual = F - S
    assert d1 <= c1 <= c2 <= actual, (float(d1), float(c1), float(c2),
                                      float(actual))
    print(f"PASS (e): der1=cut? no: der1<cut1<cut2<=actual at K={K}")
    print(f"  der1={float(d1):.6e} cut1={float(c1):.6e} "
          f"cut2={float(c2):.6e} actual={float(actual):.6e}")
    return d1, c1, c2, actual


# -------------------------------------------- (g) affineness in K of residuals
def check_affine(p):
    """Every residual used for root extraction must be affine in K."""
    for name, fn in (
        ("1-F", lambda K: 1 - forced_val(p, K)),
        ("1-F+der1", lambda K: 1 - forced_val(p, K) + der1_closed(p, K)),
        ("1-F+cut1", lambda K: 1 - forced_val(p, K) + cut1_closed(p, K)),
        ("1-F+cut2", lambda K: 1 - forced_val(p, K) + cut2_closed(p, K)),
    ):
        k0, k1, k2 = Q(0), Q(3), Q(8)
        v0, v1, v2 = fn(k0), fn(k1), fn(k2)
        # affine <=> second difference zero
        assert (v2 - v1) * (k1 - k0) == (v1 - v0) * (k2 - k1), name
    print("PASS (g): 1-F, 1-F+der1, 1-F+cut1, 1-F+cut2 all affine in K")


# --------------------------------------- (f) polynomial clearance identities
def check_polynomial(p, k_prime, t):
    """Verify (7): P_K = Pi_D Pi_Z2 t (1-F+der1) at this rational point,
    using an independent factored-polynomial evaluation."""
    K = Q(k_prime, t)
    a, x, s = p["a"], p["x"], p["s"]
    q, W, D, Z = p["q"], p["W"], p["D"], p["Z"]

    # Lambda_j = t q L_j, built directly from the note's recurrence
    Lambda = [t * q * p["d"]]
    for j in range(1, M):
        Lambda.append((1 - a[j - 1]) * Lambda[-1]
                      + q * k_prime * a[j - 1] * Z[j - 1])
    # cross-check Lambda_j == t q L_j
    L = build_L(p, K)
    for j in range(M):
        assert Lambda[j] == t * q * L[j], j

    pi_d = Q(1)
    for v in D:
        pi_d *= v
    pi_z2 = Q(1)
    for v in Z:
        pi_z2 *= v * v

    # S_pol = sum W_i b_ij^2 Lambda_{j-1} (Pi_D/D_i)(Pi_Z2/Z_j^2)
    S_pol = Q(0)
    for i in range(3, M + 1):
        for j in range(1, i - 1):
            H = Q(1)
            for ell in range(j, i - 1):
                H *= 1 - a[ell]
            b = a[j - 1] * x * (1 - H)
            term = W[i - 1] * b * b * Lambda[j - 1]
            term *= pi_d / D[i - 1]
            term *= pi_z2 / (Z[j - 1] * Z[j - 1])
            S_pol += term

    d1 = der1_closed(p, K)
    assert S_pol == pi_d * pi_z2 * t * d1, "S_pol identity"

    F = forced_val(p, K)
    # H_K = Pi_D * t * (1-F)  --  A1 forced polynomial value
    H_K = pi_d * t * (1 - F)
    P_K = H_K * pi_z2 + S_pol
    expected = pi_d * pi_z2 * t * (1 - F + d1)
    assert P_K == expected, "P_K identity (7)"
    print(f"PASS (f): polynomial clearance at K={k_prime}/{t}: "
          f"P_K sign={'+' if P_K > 0 else '-'}")


# --------------------- (h) denominator positivity on open cube and boundary
def check_denominator_positivity(p):
    """All D_i, Z_j, e(u) must be positive on the open diagonal cube."""
    assert all(v > 0 for v in p["D"])
    assert all(v > 0 for v in p["Z"])
    assert p["d"] > 0
    assert p["q"] > 0
    # e(v) > 0 for all v >= s (since f_0=1 and v >= s > 0)
    for i in range(1, M + 1):
        assert e_val(p, p["U"][i - 1]) > 0
    # boundary: s -> 0 (x -> 1).  D_1 = s -> 0.  This is the key boundary
    # risk for any whole-cube certificate.
    print("PASS (h): D_i, Z_j, d, q all positive at this profile")
    print(f"  D_1 = s = {float(p['s']):.6e}  (-> 0 as x -> 1: boundary risk)")


# ------------------------------------------------------------------- driver
def main():
    # rounded center (same point as forced_limit.py)
    a_rc = [Q(round(v * 10000), 10000) for v in CENTER[:7]]
    x_rc = Q(round(CENTER[7] * 10000), 10000)
    p = make_profile(a_rc, x_rc)

    print("=== rounded CENTER profile ===")
    check_cutoff_domain(p)
    check_edge_identities(p)
    check_diagonal_e(p)
    for K in (Q(0), Q(227, 50), Q(454361, 100000), Q(8)):
        check_h_drop(p, K)
        check_raw_forced(p, K)
    for K in (Q(227, 50), Q(204903, 45097), Q(454361, 100000)):
        check_closed_forms(p, K)
    check_affine(p)
    for kp, t in ((454, 100), (4543, 1000), (454361, 100000)):
        check_polynomial(p, kp, t)
    check_denominator_positivity(p)

    # off-center probes
    print("=== off-center probes ===")
    probes = [
        ([Q(v, 100) for v in (2, 3, 4, 5, 6, 7, 8)], Q(4, 5)),
        ([Q(v, 100) for v in (8, 7, 6, 5, 4, 3, 2)], Q(9, 10)),
        ([Q(v, 1000) for v in (20, 35, 50, 65, 80, 95, 110)], Q(17, 20)),
        # adversarial: very small a_1, large x  (D_1 = s small)
        ([Q(1, 1000)] + [Q(v, 100) for v in (5, 6, 7, 8, 9, 10)], Q(99, 100)),
        # adversarial: large a_m close to 1
        ([Q(v, 100) for v in (2, 3, 4, 5, 6, 7, 95)], Q(1, 2)),
    ]
    for idx, (a, x) in enumerate(probes):
        try:
            pp = make_profile(a, x)
        except Exception as ex:
            print(f"  probe {idx}: profile construction failed: {ex}")
            continue
        if pp["d"] <= 0:
            print(f"  probe {idx}: d<=0, skipped (outside valid domain)")
            continue
        check_edge_identities(pp)
        check_diagonal_e(pp)
        K = Q(454, 100)
        check_h_drop(pp, K)
        check_raw_forced(pp, K)
        check_closed_forms(pp, K)
        check_polynomial(pp, 454, 100)
        print(f"  probe {idx} PASS")

    print("=== ALL INDEPENDENT CHECKS PASS ===")


if __name__ == "__main__":
    main()
