"""C4: Exact rational validation of the l=2 (three-low-atom) derivation in C4.md.

Part A: the score-algebra identity.  With the INACTIVE-ONE coordinates
(a_1..a_5, s, Y_2/Y_1..Y_5/Y_4) and low parameters (xi, t_1, t_2, sigma_1,
sigma_2), define W_i, D_i, U_i, q, M, S, L, G, A, B, C, E, h exactly as in
seven-cost/INACTIVE-ONE.md §1-§3, put the low shading term at its C4 bound
    Lambda_i = xi * sum_j 2K_*(1-t_j) sigma_j [K_* q t_j^2 U_i/(M+xi) - 1],
form H_i = K_* + [(K_*+1)(D_i-U_i) - (M+xi)/q + Lambda_i]/D_i and
J_upper = q sum_i W_i H_i/(1+xi).  Then EXACTLY (equality, not inequality):
    (1-h)(1+xi)(1-J_upper)
      = (1-h)A + hB + 2h sum_j (1-t_j) sigma_j [C - t_j^2 (1-h) E].
This is the C4.md §4 strengthened inequality at equality; checked on random
exact rational coordinate tuples.

Part B: the low-term chain (C4.md §3), each step exact on random rationals:
  (i)   a(U_i+xi) <= U_i  whenever s <= U_i   (a = s/(s+xi));
  (ii)  U_i/(a(1+xi)c_j) = K_* q t_j^2 U_i/(M+xi)  given t_j^2 = b/(a c_j),
        b = Mbar/(K_* q), Mbar = (M+xi)/(1+xi);
  (iii) Lambda_i = xi sum_j beta_j sigma_j (Ubar_i - c_j)/c_j  (assembly
        identity from f_j/q = sigma_j w / c_j, w = xi/(1+xi),
        Ubar_i = (U_i+xi)/(1+xi));
  (iv)  bracket positivity: K_* q t_j^2 U_i/(M+xi) - 1 > 0 whenever
        Ubar_i > w + a c_j  (and w + a c_j < sbar <= Ubar_i for c_j < sbar).

Part C: framework sanity — the general contribution (h B_low/K_*)[C -
rho(1-h)E] at B_low = K_*(1-t), rho = t equals INACTIVE-ONE §3's j=1 low
terms hC(1-t) - h(1-h)Et(1-t) (also checked in c4_cone_compare.py Q3).

Run:  python3 -B c4_l2_bound.py
"""
from fractions import Fraction as Q
import random

K = Q(462573, 100000)  # K_* (seven-cost value; structure is K-independent)


def coords(rng):
    """Random exact active-suffix coordinates: a_1..a_5, s, ratios."""
    r = 5
    a = [Q(rng.randrange(1, 90), 100) for _ in range(r)]
    s = Q(rng.randrange(1, 90), 100)
    ratios = [Q(rng.randrange(20, 100), 100) for _ in range(r - 1)]
    Y = [1 - s]
    for i in range(1, r):
        Y.append(Y[-1] * ratios[i - 1])
    return a, s, Y


def suffix_quantities(a, Y):
    """W, D, U, q, M, S, L, G, A, B, C, E exactly as INACTIVE-ONE §1/§3."""
    r = len(a)
    W = [a[i] * Y[i] for i in range(r)]
    p = [Q(1)]
    for v in a:
        p.append(p[-1] * (1 - v))
    q = p[-1]
    S = sum(W)
    M = 1 - q * (1 + S)
    D = [1 - Y[i] + sum(W[:i]) for i in range(r)]
    U = [1 - p[i] * Y[i] for i in range(r)]
    L = sum(W[i] / D[i] for i in range(r))
    G = sum(W[i] * U[i] / D[i] for i in range(r))
    A = 1 - (2 * K + 1) * q * S + (K + 1) * q * G + M * L
    B = M * (1 + L)
    C = K * q * M * L
    E = (K * q) ** 2 * G
    return W, D, U, q, M, S, L, G, A, B, C, E


def part_A(rng, trials=40):
    print('--- Part A: score-algebra identity (exact equality) ---')
    bad = 0
    for _ in range(trials):
        a, s, Y = coords(rng)
        W, D, U, q, M, S, L, G, A, B, C, E = suffix_quantities(a, Y)
        if M <= 0 or any(d <= 0 for d in D):
            continue
        # low parameters
        xi = Q(rng.randrange(1, 60), 100)
        t = [Q(rng.randrange(5, 100), 100) for _ in range(2)]
        sig = [Q(rng.randrange(1, 100), 100) for _ in range(2)]
        sig[1] = 1 - sig[0]
        if sig[0] <= 0 or sig[1] <= 0:
            continue
        h = xi / (M + xi)
        # low term at its C4 bound
        Lam = [xi * sum(2 * K * (1 - t[j]) * sig[j]
                        * (K * q * t[j] ** 2 * U[i] / (M + xi) - 1)
                        for j in range(2)) for i in range(5)]
        H = [K + ((K + 1) * (D[i] - U[i]) - (M + xi) / q + Lam[i]) / D[i]
             for i in range(5)]
        J_upper = q * sum(W[i] * H[i] for i in range(5)) / (1 + xi)
        lhs = (1 - h) * (1 + xi) * (1 - J_upper)
        rhs = ((1 - h) * A + h * B
               + 2 * h * sum((1 - t[j]) * sig[j] * (C - t[j] ** 2 * (1 - h) * E)
                             for j in range(2)))
        if lhs != rhs:
            bad += 1
            print('  MISMATCH:', lhs, rhs)
    print(f'  {trials} random exact tuples, mismatches: {bad}')
    assert bad == 0
    print('  identity holds exactly on all trials')
    print()


def part_B(rng, trials=40):
    print('--- Part B: low-term chain steps (exact) ---')
    bad = 0
    for _ in range(trials):
        # (i) a(U+xi) <= U whenever s <= U, a = s/(s+xi)
        s = Q(rng.randrange(1, 90), 100)
        xi = Q(rng.randrange(1, 60), 100)
        U = s + Q(rng.randrange(0, 50), 100)
        a = s / (s + xi)
        if not (a * (U + xi) <= U):
            bad += 1
        # (ii) U/(a(1+xi)c) = K q t^2 U/(M+xi) given t^2 = b/(a c),
        #      b = Mbar/(K q), Mbar = (M+xi)/(1+xi)
        M = Q(rng.randrange(1, 90), 100)
        q = Q(rng.randrange(1, 90), 100)
        c = Q(rng.randrange(1, 90), 100)
        Mbar = (M + xi) / (1 + xi)
        b = Mbar / (K * q)
        t2 = b / (a * c)          # t_j^2 (rational by construction)
        lhs = U / (a * (1 + xi) * c)
        rhs = K * q * t2 * U / (M + xi)
        if lhs != rhs:
            bad += 1
            print('  (ii) MISMATCH', lhs, rhs)
        # (iii) assembly identity: Lambda = xi sum beta_j sigma_j (Ubar-c_j)/c_j
        #       with f_j/q = sigma_j w/c_j, w = xi/(1+xi), Ubar = (U+xi)/(1+xi)
        w = xi / (1 + xi)
        Ubar = (U + xi) / (1 + xi)
        c1 = Q(rng.randrange(1, 50), 100)
        c2 = c1 + Q(rng.randrange(1, 40), 100)
        sg1 = Q(rng.randrange(1, 100), 100)
        sg2 = 1 - sg1
        if sg2 <= 0:
            continue
        beta = [2 * K * (1 - Q(rng.randrange(5, 100), 100)) for _ in range(2)]
        # direct: sum_j f_j (Ubar - c_j) beta_j / q * (1+xi), f_j/q = sg_j w / c_j
        direct = (1 + xi) * sum(sg * w / cj * (Ubar - cj) * bj
                                for sg, cj, bj in zip((sg1, sg2), (c1, c2), beta))
        assembled = xi * sum(bj * sg * (Ubar - cj) / cj
                             for bj, sg, cj in zip(beta, (sg1, sg2), (c1, c2)))
        if direct != assembled:
            bad += 1
            print('  (iii) MISMATCH', direct, assembled)
        # (iv) bracket positivity given Ubar > w + a*c_j
        for cj in (c1, c2):
            if Ubar > w + a * cj:
                t2j = b / (a * cj)
                bracket = K * q * t2j * U / (M + xi) - 1
                if not (bracket > 0):
                    bad += 1
                    print('  (iv) MISMATCH', bracket)
    print(f'  {trials} random exact tuples, mismatches: {bad}')
    assert bad == 0
    print('  all four chain steps hold exactly on all trials')
    print()


def part_C(rng, trials=20):
    print('--- Part C: general contribution == INACTIVE-ONE §3 j=1 terms ---')
    bad = 0
    for _ in range(trials):
        C = Q(rng.randrange(1, 100), 100)
        E = Q(rng.randrange(1, 100), 100)
        h = Q(rng.randrange(1, 100), 100)
        t = Q(rng.randrange(1, 100), 100)
        B_low = K * (1 - t)
        rho = t
        general = (h * B_low / K) * (C - rho * (1 - h) * E)
        note = h * C * (1 - t) - h * (1 - h) * E * t * (1 - t)
        if general != note:
            bad += 1
    print(f'  {trials} probes, mismatches: {bad}')
    assert bad == 0
    print()


def main():
    rng = random.Random(20261220)
    print('=== C4 l=2 derivation validation (exact rationals, zero floats) ===')
    print()
    part_A(rng)
    part_B(rng)
    part_C(rng)
    print('PASS c4_l2_bound')


if __name__ == '__main__':
    main()
