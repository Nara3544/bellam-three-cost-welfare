#!/usr/bin/env python3
"""
Independent exact-rational audit tests for four lemma notes.
Uses only stdlib `fractions`. Builds random diagonal sellers from the
definitions in prover/DIAGONAL_TELESCOPING.md section 0 and checks:

  A. Basic identities: F_i = q/P_i, f_i/F_{i-1} = rho_i, f_i/F_i = a_i,
     M = q*d with d = 1/q - 1 - A*x, sum f_i = 1.
  B. First-best gain E(v) piecewise formula (eq 1 of DIAGONAL_TELESCOPING).
  C. Tree count |T_k| = 1 + 2^(k-2) and strict distinctness of buyer values.
  D. Telescoping identity (Thm 2 eq 10): 1 - S_raw = B_k - K*L_k
     for random K (not necessarily satisfying K*s >= d).
  E. High-buyer cutoff identity: theta_i(1) = U_i = 1 - P_{i-1}*x.
  F. Primal identity (Thm 4): inf over reserves R of E[L(R,V)] = L_k / Z_k,
     verified by brute-force enumeration of all critical reserves.
  G. Raw recursion monotonicity and derivative bound (eq 14) on the first
     segment where n_raw(v) = K - d/v (exact derivative d/v^2).

All checks use exact Fraction arithmetic. Random sellers are generated
with a fixed seed for reproducibility.
"""

import sys
import random
from fractions import Fraction as F

FAILURES = []
CHECKS = 0


def check(name, cond, detail=""):
    global CHECKS
    CHECKS += 1
    if not cond:
        FAILURES.append(f"{name}: {detail}")


def random_diagonal_seller(k, rng):
    """Build a random diagonal seller with k costs (m = k-1 positive ranks)."""
    m = k - 1
    a = [F(rng.randint(1, 19), rng.randint(20, 40)) for _ in range(m)]
    s = F(rng.randint(1, 19), rng.randint(20, 40))
    x = F(1) - s

    P = [F(1)]
    for ai in a:
        P.append(P[-1] * (F(1) - ai))
    q = P[m]

    p = [F(0)]
    for ai in a:
        p.append(p[-1] + ai)
    A = p[m]

    c = [F(0)] + [F(1) - P[i] * x for i in range(1, m + 1)]
    f = [q] + [q * a[i] / P[i + 1] for i in range(m)]
    F_cum = []
    run = F(0)
    for fi in f:
        run += fi
        F_cum.append(run)

    M = sum(f[i] * c[i] for i in range(m + 1))
    d = F(1) / q - F(1) - A * x

    return {
        'k': k, 'm': m, 'a': a, 's': s, 'x': x,
        'P': P, 'q': q, 'p': p, 'A': A,
        'c': c, 'f': f, 'F': F_cum, 'M': M, 'd': d,
    }


def E_of_v(seller, v):
    """First-best gain E(v) = sum_l f_l * (v - c_l)^+."""
    return sum(seller['f'][l] * max(F(0), v - seller['c'][l])
               for l in range(seller['m'] + 1))


def build_tree(seller):
    """Build the canonical threshold tree T_k exactly per the definition.

    T_k = {()} u {(1)} u {(i_1,...,i_r) : r>=1, 2<=i_1<=k-1,
          i_1-2 >= i_2 > i_3 > ... > i_r >= 1}

    Returns dict word -> (h, v, b, E, w).
    """
    m = seller['m']
    a = seller['a']
    s = seller['s']
    x = seller['x']
    P = seller['P']
    q = seller['q']
    p = seller['p']
    c = seller['c']
    f = seller['f']

    nodes = {}

    # root
    v_root = F(1)
    E_root = E_of_v(seller, v_root)
    nodes[()] = (F(0), v_root, None, E_root, F(1))

    def make_node(word, h_u, w_u):
        """Create node for word given parent's h and weight."""
        j = word[-1]
        aj = a[j - 1]
        rhoj = aj / (F(1) - aj)
        h_c = P[j - 1] - rhoj * h_u
        v_c = F(1) - h_c * x
        # verify t_j identity
        t_j = c[j] - rhoj * (v_u - c[j])
        check(f"t_j k={seller['k']} w={word}", v_c == t_j)
        ell = j
        b_w = F(1) + p[ell - 1] - h_c / P[ell - 1]
        E_c = E_of_v(seller, v_c)
        w_c = w_u * f[j] * (v_u - c[j]) / E_c
        nodes[word] = (h_c, v_c, b_w, E_c, w_c)
        return h_c, v_c, w_c

    # BFS over words
    from collections import deque
    queue = deque()
    queue.append(((), F(0), F(1), F(1)))  # (word, h, w, v)

    while queue:
        word, h_u, w_u, v_u = queue.popleft()
        depth = len(word)

        if depth == 0:
            # root: children are (1), (2), ..., (m)
            for j in range(1, m + 1):
                child = (j,)
                h_c, v_c, w_c = make_node(child, h_u, w_u)
                queue.append((child, h_c, w_c, v_c))
        elif depth == 1:
            i1 = word[0]
            if i1 == 1:
                continue  # (1) has no children (1-2 = -1)
            # children (i1, j) for j = 1, ..., i1-2
            for j in range(1, i1 - 1):
                child = word + (j,)
                h_c, v_c, w_c = make_node(child, h_u, w_u)
                queue.append((child, h_c, w_c, v_c))
        else:
            # depth >= 2: last letter i_r, children have j < i_r
            last = word[-1]
            for j in range(1, last):
                child = word + (j,)
                h_c, v_c, w_c = make_node(child, h_u, w_u)
                queue.append((child, h_c, w_c, v_c))

    return nodes


def raw_recursion(seller, K):
    """Compute n_raw on [s, c_{k-1}] piecewise. Returns a function."""
    m = seller['m']
    a = seller['a']
    s = seller['s']
    x = seller['x']
    P = seller['P']
    q = seller['q']
    c = seller['c']
    f = seller['f']
    d = seller['d']
    M = seller['M']

    def t_j(j, v):
        rhoj = a[j - 1] / (F(1) - a[j - 1])
        return c[j] - rhoj * (v - c[j])

    cache = {}

    def n_raw(v):
        if v in cache:
            return cache[v]
        if v <= c[1]:
            result = K - d / v
        else:
            i = 2
            while i <= m and v > c[i]:
                i += 1
            if i > m:
                i = m
            E_v = E_of_v(seller, v)
            s_sum = F(0)
            for j in range(1, i):
                tj = t_j(j, v)
                s_sum += f[j] * (v - c[j]) * n_raw(tj)
            result = K + (s_sum - M) / E_v
        cache[v] = result
        return result

    return n_raw


def S_raw(seller, K, n_raw):
    """S_raw = sum_{i=1}^{m} f_i (1-c_i) n_raw(U_i)."""
    m = seller['m']
    x = seller['x']
    P = seller['P']
    f = seller['f']
    c = seller['c']
    total = F(0)
    for i in range(1, m + 1):
        U_i = F(1) - P[i - 1] * x
        total += f[i] * (F(1) - c[i]) * n_raw(U_i)
    return total


def compute_B_L(seller, nodes):
    """Compute B_k and L_k from tree nodes."""
    M = seller['M']
    B = F(1)
    L = F(0)
    for word, (h, v, b, E, w) in nodes.items():
        if word == ():
            continue
        B += M * w
        L += w * E
    return B, L


def test_basic_identities(seller):
    k = seller['k']
    m = seller['m']
    a = seller['a']
    P = seller['P']
    q = seller['q']
    f = seller['f']
    F_cum = seller['F']
    M = seller['M']
    d = seller['d']
    A = seller['A']
    x = seller['x']
    c = seller['c']

    for i in range(m + 1):
        check(f"A:F{i}=q/P{i} k={k}", F_cum[i] == q / P[i])
    check(f"A:sumf=1 k={k}", sum(f) == F(1))
    for i in range(1, m + 1):
        rho = a[i - 1] / (F(1) - a[i - 1])
        check(f"A:f{i}/F{i-1}=rho k={k}", f[i] / F_cum[i - 1] == rho)
        check(f"A:f{i}/F{i}=a k={k}", f[i] / F_cum[i] == a[i - 1])
    check(f"A:M=qd k={k}", M == q * d)
    check(f"A:d k={k}", d == F(1) / q - F(1) - A * x)
    for i in range(1, m + 1):
        check(f"A:c{i}>c{i-1} k={k}", c[i] > c[i - 1])
    check(f"A:(1-c0)F0=q k={k}", (F(1) - c[0]) * F_cum[0] == q)
    for i in range(1, m + 1):
        check(f"A:(1-c{i})F{i}=qx k={k}", (F(1) - c[i]) * F_cum[i] == q * x)


def test_E_formula(seller):
    m = seller['m']
    s = seller['s']
    x = seller['x']
    P = seller['P']
    q = seller['q']
    p = seller['p']

    for i in range(1, m + 1):
        for t in [F(0), F(1, 3), F(1, 2), F(2, 3), F(1)]:
            h = P[i] + t * (P[i - 1] - P[i])
            v = F(1) - h * x
            b = F(1) + p[i - 1] - h / P[i - 1]
            E_formula = q * (s + x * b)
            E_direct = E_of_v(seller, v)
            check(f"B:E k={seller['k']} i={i} t={t}", E_formula == E_direct)


def test_tree_count(seller, nodes):
    k = seller['k']
    expected = 1 + 2 ** (k - 2)
    check(f"C:count k={k}", len(nodes) == expected,
          f"expected {expected} got {len(nodes)}")
    values = [v for (h, v, b, E, w) in nodes.values()]
    check(f"C:distinct k={k}", len(set(values)) == len(values))


def test_telescoping(seller, nodes):
    k = seller['k']
    for K in [F(1, 2), F(2), F(5), F(91, 20), F(10)]:
        n_raw = raw_recursion(seller, K)
        S = S_raw(seller, K, n_raw)
        B, L = compute_B_L(seller, nodes)
        lhs = F(1) - S
        rhs = B - K * L
        check(f"D:tele k={k} K={K}", lhs == rhs,
              f"1-S={float(lhs):.6f} B-KL={float(rhs):.6f}")


def test_high_cutoff(seller):
    k = seller['k']
    m = seller['m']
    a = seller['a']
    x = seller['x']
    P = seller['P']
    c = seller['c']

    for i in range(1, m + 1):
        rhoi = a[i - 1] / (F(1) - a[i - 1])
        t_i_at_1 = c[i] - rhoi * (F(1) - c[i])
        U_i = F(1) - P[i - 1] * x
        check(f"G:theta{i}=U{i} k={k}", t_i_at_1 == U_i)


def test_primal_identity(seller, nodes):
    """inf_R E[L(R,V)] = L_k / Z_k by brute-force reserve enumeration."""
    k = seller['k']
    m = seller['m']
    a = seller['a']
    c = seller['c']
    f = seller['f']

    Z = sum(w for (h, v, b, E, w) in nodes.values())
    buyer = [(v, w / Z) for (h, v, b, E, w) in nodes.values()]

    B, L = compute_B_L(seller, nodes)
    target = L / Z

    critical_R = set()
    critical_R.add(F(0))
    critical_R.add(F(1))
    critical_R.add(F(2))
    for (h, v, b, E, w) in nodes.values():
        critical_R.add(v)
        for j in range(1, m + 1):
            if c[j] < v:
                rhoj = a[j - 1] / (F(1) - a[j - 1])
                tj = c[j] - rhoj * (v - c[j])
                critical_R.add(tj)
    sorted_R = sorted(critical_R)
    for idx in range(len(sorted_R) - 1):
        critical_R.add((sorted_R[idx] + sorted_R[idx + 1]) / F(2))

    def loss_at_R(R, v):
        if R >= v:
            return E_of_v(seller, v)
        total = F(0)
        for j in range(1, m + 1):
            if c[j] >= v:
                continue
            rhoj = a[j - 1] / (F(1) - a[j - 1])
            tj = c[j] - rhoj * (v - c[j])
            if R <= tj:
                total += f[j] * (v - c[j])
        return total

    best = None
    for R in critical_R:
        expected_loss = sum(prob * loss_at_R(R, v) for v, prob in buyer)
        if best is None or expected_loss < best:
            best = expected_loss

    check(f"F:primal k={k}", best == target,
          f"best={float(best):.10f} target={float(target):.10f}")


def test_first_segment_derivative(seller):
    """On [s, c_1], n_raw(v) = K - d/v, so n' = d/v^2 exactly.
    Check 0 <= n' <= (K*F - q*n)/E."""
    k = seller['k']
    s = seller['s']
    q = seller['q']
    d = seller['d']
    c = seller['c']
    F0 = seller['F'][0]

    K = F(3)
    if K * s < d:
        K = d / s + F(1)

    for t in [F(1, 4), F(1, 2), F(3, 4)]:
        v = s + t * (c[1] - s)
        n_v = K - d / v
        deriv = d / (v * v)  # exact derivative
        E_v = E_of_v(seller, v)
        # F(v) = F_0 = q on [s, c_1]
        upper = (K * F0 - q * n_v) / E_v
        check(f"G:deriv>=0 k={k} t={t}", deriv >= 0)
        check(f"G:deriv<=upper k={k} t={t}", deriv <= upper,
              f"deriv={float(deriv):.8f} upper={float(upper):.8f}")
        # Also check the identity: (K*F - q*n)/E = d/v^2 on this segment
        check(f"G:identity k={k} t={t}", upper == deriv,
              f"upper={float(upper):.10f} deriv={float(deriv):.10f}")


def main():
    n_tests = 0
    for k in range(2, 10):
        for trial in range(3):
            rng = random.Random(1000 * k + trial)
            seller = random_diagonal_seller(k, rng)
            test_basic_identities(seller)
            test_E_formula(seller)
            nodes = build_tree(seller)
            test_tree_count(seller, nodes)
            test_telescoping(seller, nodes)
            test_high_cutoff(seller)
            test_first_segment_derivative(seller)
            if k <= 6:
                test_primal_identity(seller, nodes)
            n_tests += 1

    print(f"Ran {CHECKS} checks across {n_tests} random sellers (k=2..9)")
    if FAILURES:
        print(f"FAILURES: {len(FAILURES)}")
        for f in FAILURES[:30]:
            print(f"  {f}")
        sys.exit(1)
    else:
        print("ALL CHECKS PASSED")
        sys.exit(0)


if __name__ == "__main__":
    main()
