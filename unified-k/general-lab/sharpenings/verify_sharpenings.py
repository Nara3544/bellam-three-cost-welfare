#!/usr/bin/env python3
"""Short exact checks for general-lab/sharpenings/README.md.

Review target: ORDER_SPLIT.md lines 102-158 (the "Sharpenings on small
boxes" body) as used by general-lab/drop-uniform/verify_order_split_drop_uniform.cpp.

Stdlib only. All logic checks use exact rational arithmetic (Fraction);
no floats appear in any logic check. Logarithm inequalities are verified
through exact rational series bounds, never through floating point.

Part A checks the algebraic identities re-derived in the README.
Part B searches for direction violations of the interval tests under
only the interval facts verified in the README (free-atom search).
Part C parses the pinned drop-uniform source for the predicted sites.

Run:  python3 -B verify_sharpenings.py
"""
import random
import re
import sys
from fractions import Fraction as F
from pathlib import Path

FAIL = []


def check(name, ok):
    print(("PASS " if ok else "FAIL ") + name)
    if not ok:
        FAIL.append(name)


# ---------------------------------------------------------------- helpers
def exp_geq(z, terms=16):
    """Exact lower bound on exp(z) for rational z >= 0: partial series."""
    s = F(1)
    term = F(1)
    for k in range(1, terms + 1):
        term = term * z / k
        s += term
    return s


def log_leq(x, z):
    """Exact check: log(1+x) <= z for rational x >= 0, z >= 0 (1+x <= exp z)."""
    if x < 0 or z < 0:
        return False
    return 1 + x <= exp_geq(z)


def rnd_family(rng, m, first_drop_j=None):
    """Seeded rational first-drop family (same model as uniform-bounds)."""
    while True:
        a = [F(rng.randint(1, 9), rng.randint(10, 40)) for _ in range(m)]
        if all(0 < ai < 1 for ai in a):
            break
    P = [F(1)]
    for ai in a:
        P.append(P[-1] * (1 - ai))
    q = P[-1]
    x = F(rng.randint(1, 9), rng.randint(10, 25))
    r = 1 / x - 1
    if first_drop_j is None:
        y = sorted((F(rng.randint(5, 10), 10) for _ in range(m)), reverse=True)
        y[0] = F(1)
    else:
        j = first_drop_j
        y = [F(1)] * j + [F(rng.randint(5, 9), 10) for _ in range(m - j)]
        y[j:] = sorted(y[j:], reverse=True)
        if not (0 < y[j] < 1):
            y[j] = F(4, 5)
    f = [q] + [q * a[i] / P[i + 1] for i in range(m)]
    c = [F(0)] + [1 - x * P[i + 1] * y[i] for i in range(m)]
    return dict(a=a, y=y, x=x, r=r, q=q, f=f, P=P, c=c, m=m)


def b_of(fam, h):
    """b_v = 1 - h + sum_l a_l (y_l - h/P_l)_+."""
    a, y, P = fam["a"], fam["y"], fam["P"]
    s = 1 - h
    for l in range(fam["m"]):
        t = y[l] - h / P[l + 1]
        if t > 0:
            s += a[l] * t
    return s


# --------------------------------------------- A1. denominator identities
def check_denominators(rng):
    ok = True
    for _ in range(60):
        m = rng.randint(3, 7)
        j = rng.randint(1, m - 1)          # first drop at 0-based rank j
        fam = rnd_family(rng, m, first_drop_j=j)
        a, y, x, r, P = fam["a"], fam["y"], fam["x"], fam["r"], fam["P"]
        Ppre = sum(a[:j])                  # P = sum_{i<j} a_i
        Q = P[j]                           # P_{j-1}
        b = a[j]
        yj = y[j]
        hdecl = 1 - yj
        # root rank-1 child: denominator r exactly
        ok &= r + b_of(fam, F(1)) == r
        # plateau root children i=1..j-1 (0-based): denominator r+p_i
        for i in range(1, j):
            ok &= r + b_of(fam, P[i]) == r + sum(a[:i])
        # root rank-j child: denominator V = D+h exactly (b_v = P+h)
        ok &= b_of(fam, Q * yj) == Ppre + hdecl
        # root suffix child i>j: denominator r+1-y_i+z_i exactly
        for i in range(j + 1, m):
            zi = sum(a[l] * y[l] for l in range(i))
            ok &= r + b_of(fam, P[i] * y[i]) == r + 1 - y[i] + zi
        # first-drop U_j = 1-Q*Y_j: E/(qx) = V exactly
        hU = Q * yj
        ok &= r + b_of(fam, hU) == r + Ppre + hdecl
        # last-split style U at final decline g*: E/(qx) = r+p+g* exactly.
        # Emulate: prefix ranks 0..j-1 plateau, tail ranks j..m-1 all tied
        # at y_m (so the last strict split is the first drop itself and
        # p_last = P, g* = hdecl); then U = 1 - P_{m-1} y_m x.
        fam2 = rnd_family(rng, m, first_drop_j=j)
        for i in range(j, m):
            fam2["y"][i] = fam2["y"][m - 1]
        y2 = fam2["y"]
        gstar = 1 - y2[m - 1]
        plast = sum(fam2["a"][l] * y2[l] for l in range(m - 1))
        Qlast = fam2["P"][m - 1]
        hU2 = Qlast * y2[m - 1]
        ok &= r + b_of(fam2, hU2) == r + plast + gstar
        # rank-i child (plateau rank i<j) of a nonroot parent with
        # coefficient h_v <= P_j y_j: b_{v'} = p_{i-1} + rho_i h_v/P_{i-1}
        # and denominator <= r+p_i.
        for i in range(1, j):
            rho = a[i] / (1 - a[i])
            for _ in range(2):
                hv = F(rng.randint(0, 10), 10) * Q * yj
                if hv > P[i + 1]:
                    hv = P[i + 1]
                hp = P[i] * F(1) - rho * hv          # y_i = 1 plateau
                ok &= b_of(fam, hp) == sum(a[:i]) + rho * hv / P[i]
                ok &= r + b_of(fam, hp) <= r + sum(a[: i + 1])
        # rank-j child of a nonroot parent: denominator U - b*l exactly
        U = r + Ppre + hdecl + b * yj
        for _ in range(3):
            alpha = F(rng.randint(0, 10), 10) * yj
            if alpha > yj:
                alpha = yj
            hv = alpha * P[j + 1]                     # h_v = alpha*P_j
            l = yj - alpha
            hc = Q * yj - (b / (1 - b)) * hv
            ok &= r + b_of(fam, hc) == U - b * l
    check("A1: root/parent child denominator identities (r, r+p_i, V, r+1-y+z, U-bl)", ok)


# ------------------------------------- A2. S1 gap-loop algebra (lines 102-116)
def check_s1(rng):
    # (S): g + (D+g)B + (1-P-g)(1-dp/(D+g)) <= 1
    # displayed: 1-D*B-(1-P)(1-dp/D) >= g*(B + dp(1+r)/(D(D+g)))
    # Both clear to the same quadratic in g; verify on rational grids.
    ok = True
    for _ in range(300):
        r = F(rng.randint(1, 30), 10)
        P = F(rng.randint(1, 20), 100)
        D = r + P
        B = F(rng.randint(1, 30), 100)
        dp = F(rng.randint(0, 20), 100)
        g = F(rng.randint(0, 15), 100)
        if 1 - P - g < 0:
            continue
        lhsS = g + (D + g) * B + (1 - P - g) * (1 - dp / (D + g))
        rem = 1 - D * B - (1 - P) * (1 - dp / D)
        m = B + dp * (1 + r) / (D * (D + g))
        # (S) <=> rem >= g*m  (equivalence of the two displayed forms)
        ok &= (lhsS <= 1) == (rem >= g * m)
        # quadratic form identity: both sides clear to
        # B g^2 + (2BD+dp-P) g + (D^2 B - P D - (1-P) dp) <= 0
        quad = B * g * g + (2 * B * D + dp - P) * g + (D * D * B - P * D - (1 - P) * dp)
        ok &= (lhsS <= 1) == (quad <= 0)
        # key identity: (1-P)/D - g(1+r)/(D(D+g)) == (1-P-g)/(D+g)  (P+r=D)
        ok &= (1 - P) / D - g * (1 + r) / (D * (D + g)) == (1 - P - g) / (D + g)
    check("A2: S1 (S) <=> displayed inequality <=> quadratic; key identity", ok)

    # rem/m update validity: rem >= g* m(g*), m decreasing, gap >= g*
    # => rem/m(gap) >= g*.  Check on grids with exact rationals.
    ok = True
    for _ in range(300):
        r = F(rng.randint(1, 30), 10)
        P = F(rng.randint(1, 20), 100)
        D = r + P
        B = F(rng.randint(1, 30), 100)
        dp = F(rng.randint(0, 20), 100)
        gstar = F(rng.randint(0, 15), 100)
        gap = gstar + F(rng.randint(0, 10), 100)
        mstar = B + dp * (1 + r) / (D * (D + gstar))
        mgap = B + dp * (1 + r) / (D * (D + gap))
        ok &= mgap <= mstar                       # m decreasing
        rem = gstar * mstar + F(rng.randint(0, 10), 100)   # rem >= g* m(g*)
        if mgap > 0:
            ok &= rem / mgap >= gstar
    check("A2: rem/m(gap) >= g* update validity (m decreasing)", ok)

    # amin bound: a >= P+(1-gap)(A-P) = (1-gap)A+gap*P valid for any gap>=g*
    ok = True
    for _ in range(200):
        m = rng.randint(3, 7)
        j = rng.randint(1, m - 1)
        fam = rnd_family(rng, m, first_drop_j=j)
        a, y = fam["a"], fam["y"]
        A = sum(a)
        Ppre = sum(a[:j])
        atrue = sum(a[i] * y[i] for i in range(m))
        gstar = 1 - y[m - 1]
        gap = gstar + F(rng.randint(0, 10), 100)
        ok &= atrue >= Ppre + (1 - gap) * (A - Ppre)
        ok &= atrue >= (1 - gap) * A + gap * Ppre
    check("A2: a >= P+(1-gap)(A-P) for any upper bound gap >= g*", ok)


# ------------------------------------- A3. S2 root rectangles (lines 118-125)
def check_s2(rng):
    ok = True
    for _ in range(60):
        m = rng.randint(3, 7)
        j = rng.randint(1, m - 1)
        fam = rnd_family(rng, m, first_drop_j=j)
        a, y, x, r, P = fam["a"], fam["y"], fam["x"], fam["r"], fam["P"]
        Ppre = sum(a[:j])
        Q = P[j]
        b = a[j]
        yj = y[j]
        hdecl = 1 - yj
        D = r + Ppre
        R = r + a[0]
        gstar = 1 - y[m - 1]
        gap = gstar + F(rng.randint(0, 5), 100)
        # prefix root weight: u/r + sum_{i=1..j-1} a_i/(r+p_i) >= u/r+log(D/R)
        u = a[0]
        p = [F(0)]
        for ai in a:
            p.append(p[-1] + ai)
        pref = u / r + sum(a[i] / (r + p[i]) for i in range(1, j))
        # log(D/R) <= pref - u/r  via per-term log_leq
        ok &= log_leq((D - R) / R, pref - u / r)
        # suffix root rectangles: sum_{i>j} a_i y_i/(r+1-y_i+z_i) >=
        # integral_{by}^{t} dw/(D+gap+w)  (left rectangles, denom <= D+gap+w)
        t = sum(a[i] * y[i] for i in range(j + 1, m))
        by = b * yj
        s = F(0)
        z = Ppre + by
        for i in range(j + 1, m):
            denom = r + 1 - y[i] + z
            ok &= denom <= D + gap + (z - Ppre)      # denominator bound
            s += a[i] * y[i] / denom
            z += a[i] * y[i]
        # integral bound: log((D+gap+by+t)/(D+gap+by)) <= s  (left rectangles
        # over w in [by, by+t]); check via exp: ratio <= exp(s)
        ok &= (D + gap + by + t) / (D + gap + by) <= exp_geq(s)
        # code R2 form: log(1+(amin-P-b)/(D+b+gap)) = integral over
        # w in [b, amin-P] of dw/(D+gap+w); valid range is [by, by+t].
        # Subset argument: b >= by and amin-P <= by+t (amin <= a), so the
        # code range is contained in the valid range and the integrand is
        # positive; check the fraction forms directly.
        amin = Ppre + (1 - gap) * (sum(a) - Ppre)     # a lower bound
        ok &= amin <= Ppre + by + t                   # amin <= a
        ok &= b >= by
        if amin - Ppre - b >= 0 and D + b + gap > 0:
            code_frac = 1 + (amin - Ppre - b) / (D + b + gap)
            valid_frac = (D + gap + by + t) / (D + gap + by)
            ok &= code_frac <= valid_frac
        # j-term: b(1-gap)/(D+gap) <= by/V
        V = D + hdecl
        ok &= b * (1 - gap) / (D + gap) <= by / V
    check("A3: S2 prefix/suffix root rectangles, R2 fraction comparison, j-term", ok)


# ------------------------------------- A4. S3 children subtraction (127-137)
def check_s3(rng):
    ok = True
    for _ in range(60):
        m = rng.randint(3, 7)
        j = rng.randint(1, m - 1)
        fam = rnd_family(rng, m, first_drop_j=j)
        a, y, x, r, P = fam["a"], fam["y"], fam["x"], fam["r"], fam["P"]
        # gain-multiplier identity: g_i = a_i y_i (v-c_i)_+/(1-c_i)
        for _ in range(3):
            i = rng.randrange(m)
            v = F(rng.randint(0, 10), 10)
            ci = fam["c"][i + 1]
            hv = (1 - v) / x
            g = a[i] * max(F(0), y[i] - hv / P[i + 1])
            mult = max(F(0), v - ci) / (1 - ci)
            ok &= g == a[i] * y[i] * mult
        # multiplier estimate step: (v-c_i)_+/(1-c_i) >= (v/x - D_i)_+
        # given c_i/x <= D_i and 1-c_i <= x (plateau ranks)
        for i in range(j):
            ci = fam["c"][i + 1]
            Di = r + sum(a[: i + 1])
            ok &= ci / x <= Di
            ok &= 1 - ci <= x
            for _ in range(2):
                v = F(rng.randint(0, 10), 10)
                lhs = max(F(0), v - ci) / (1 - ci)
                rhs = max(F(0), v / x - Di)
                ok &= lhs >= rhs
        # L - l = h + b*alpha (ORDER_SPLIT lines 36-38, 156)
        Q = P[j]
        b = a[j]
        yj = y[j]
        hdecl = 1 - yj
        Pj = P[j + 1]
        cjm1 = 1 - x * Q          # c_{j-1} (plateau)
        cj = 1 - x * Pj * yj
        for _ in range(3):
            v = cj + F(rng.randint(0, 10), 10) * (1 - cj)
            L = (v - cjm1) / (1 - cjm1)
            l = (v - cj) / (x * Pj)
            alpha = (1 - v) / (x * Pj)
            ok &= L - l == hdecl + b * alpha
            ok &= L - l >= b * alpha
        # t bounds: t = a-P-by exact; (1-gap)(A-P-b) <= t <= A-P-b
        A = sum(a)
        atrue = sum(a[i] * y[i] for i in range(m))
        Ppre = sum(a[:j])
        t = sum(a[i] * y[i] for i in range(j + 1, m))
        ok &= t == atrue - Ppre - b * yj
        gstar = 1 - y[m - 1]
        gap = gstar + F(rng.randint(0, 5), 100)
        ok &= (1 - gap) * (A - Ppre - b) <= t <= A - Ppre - b
    check("A4: S3 gain=multiplier identity, multiplier step, L-l=h+b*alpha, t bounds", ok)


# ------------------------------------- A5. S4 identity + monotonicity (138-147)
def check_s4(rng):
    ok = True
    for _ in range(300):
        fN = F(rng.randint(0, 10), 10)
        bp = F(rng.randint(0, 10), 10)
        y = F(rng.randint(5, 10), 10)
        U = F(rng.randint(1, 20), 10)
        W = F(rng.randint(0, 20), 10)
        t = F(rng.randint(0, 20), 10)
        e = t - U * W
        if e < 0 or e > y * W:
            continue
        # identity: yW - fN(yW-e) + bp*e == (fN+bp)t + [y(1-fN)-U(fN+bp)]W
        lhs = y * W - fN * (y * W - e) + bp * e
        rhs = (fN + bp) * t + (y * (1 - fN) - U * (fN + bp)) * W
        ok &= lhs == rhs
        # zeta nondecreasing (fN <= 1)
        if fN <= 1:
            m = F(rng.randint(0, 20), 10)
            z1 = F(rng.randint(0, 20), 10)
            z2 = z1 + F(rng.randint(0, 10), 10)
            zq = lambda z: z - fN * max(F(0), z - m)
            ok &= zq(z1) <= zq(z2)
        # phi increasing in t, decreasing in U, increasing in eps
        eps = F(rng.randint(0, 15), 100)
        t1 = F(rng.randint(0, 20), 10)
        t2 = t1 + F(rng.randint(1, 10), 10)
        U1 = F(rng.randint(1, 20), 10)
        U2 = U1 + F(rng.randint(1, 10), 10)
        # phi(t2)-phi(t1) >= 0  <=>  log((U+e+t2)/(U+e+t1)) <= (t2-t1)/U
        ok &= log_leq((t2 - t1) / (U1 + eps + t1), (t2 - t1) / U1)
        # phi decreasing in U: phi(t,U2) <= phi(t,U1)
        # <=> U2 log(1+t/(U2+e)) >= U1 log(1+t/(U1+e)); check via
        # log(1+s) >= s/(1+s) chain on grids (exact sufficient condition)
        s1 = t1 / (U1 + eps)
        s2 = t1 / (U2 + eps)
        if s1 <= 1 and s2 <= 1:
            # U log(1+t/(U+e)) increasing in U suffices via
            # d/dU [U log(1+t/(U+e))] = log(1+s) - s/(1+s) * U/(U+e) >= 0
            ok &= (s1 - s1 * s1 / 2) * (1 + s1) >= s1      # log(1+s)>=s/(1+s)
    check("A5: S4 identity yW-fN(yW-e)+bpe, zeta monotone, phi monotone", ok)


# ------------------------------------- A6. S5 algebra (lines 149-158)
def check_s5(rng):
    ok = True
    for _ in range(200):
        # ADJACENT_MARGIN endpoint jump: scaled slope at c_i+ is
        # (1-a) p_old + a K/D; >= p_old iff p_old <= K/D (by (14)).
        a = F(rng.randint(1, 9), 10)
        pold = F(rng.randint(0, 20), 10)
        K = F(rng.randint(1, 20), 10)
        D = F(rng.randint(1, 20), 10)
        jump = (1 - a) * pold + a * K / D
        if pold <= K / D:
            ok &= jump >= pold
        # g(r,P) = r log(1+P/r): 0 <= dg/dP = r/(r+P) <= 1  (Lipschitz
        # used for the need-direction: g(r.l,P.h)-g(r_t,P_t) <= P.h-P_t)
        r = F(rng.randint(1, 20), 10)
        P = F(rng.randint(0, 20), 10)
        ok &= F(0) <= r / (r + P) <= 1
        # dg/dr = log(1+P/r) - P/(r+P) >= 0  (log(1+s) >= s/(1+s))
        s = P / r
        if s <= 1:
            ok &= (s - s * s / 2) * (1 + s) >= s
        # refined (1) shape: need + d0*P*(h+b*(yW-e))/D^2 <= (y+e)*b*P/D
        # code line 228 form: need + dl*P*(h+B*alpha)/D^2 - (y+M)*B*P/D
        # direction facts: dl<=d0, alpha<=(yW-e)+, M>=e, B interval, D.l<=D
        d0 = F(rng.randint(0, 20), 100)
        dl = d0 - F(rng.randint(0, 5), 100)
        P = F(rng.randint(1, 20), 100)
        D = F(rng.randint(1, 20), 10)
        Dl = D - F(rng.randint(0, 5), 100)
        Dh = D + F(rng.randint(0, 5), 100)
        h = F(rng.randint(0, 15), 100)
        b = F(rng.randint(1, 9), 10)
        Bl = b - F(rng.randint(0, 3), 100)
        Bh = b + F(rng.randint(0, 3), 100)
        yW_e = F(rng.randint(0, 10), 10)
        alpha = yW_e - F(rng.randint(0, 3), 100)
        e = F(rng.randint(0, 10), 10)
        M = e + F(rng.randint(0, 3), 100)
        y = F(rng.randint(5, 10), 10)
        yl = y - F(rng.randint(0, 3), 100)
        yh = y + F(rng.randint(0, 3), 100)
        Pl = P - F(rng.randint(0, 3), 100)
        Ph = P + F(rng.randint(0, 3), 100)
        # added-term lower endpoint <= true added term (code divides by
        # sq(D).h = Dh^2, the larger denominator)
        if dl >= 0 and Pl >= 0 and h + Bl * alpha >= 0:
            ok &= dl * Pl * (h + Bl * alpha) / (Dh * Dh) <= d0 * P * (h + b * yW_e) / (D * D)
        # RHS upper endpoint >= true RHS (code divides by D.l)
        ok &= (yh + M) * Bh * Ph / Dl >= (y + e) * b * P / D
    check("A6: S5 endpoint-jump saving, g(r,P) Lipschitz, line-228 directions", ok)


# --------------------- A7. zeta-grouping key step (README §6.4)
def check_zeta_step(rng):
    """sub.l <= f_t*N_t*((z).h - e_t)+ and zeta monotonicity give
    code-zeta.h >= zeta_t((z).h) >= zeta_t(y_t*W_t).  Check the key
    inequality on rational grids with free Wplus.l (can exceed W_t)."""
    ok = True
    for _ in range(4000):
        f_t = F(rng.randint(0, 10), 10)
        N_t = F(rng.randint(0, 10), 10)
        e_t = F(rng.randint(0, 20), 10)
        y_t = F(rng.randint(5, 10), 10)
        W_t = F(rng.randint(0, 20), 10)
        f_l = max(F(0), f_t - F(rng.randint(0, 3), 100))
        n_l = max(F(0), N_t - F(rng.randint(0, 3), 100))   # n.l <= N_t
        y_l = y_t - F(rng.randint(0, 3), 100)
        y_h = y_t + F(rng.randint(0, 3), 100)
        Wp_h = W_t + F(rng.randint(0, 5), 100)              # Wplus.h >= W_t
        Wp_l = Wp_h - F(rng.randint(0, 20), 100)            # free
        M_h = e_t + F(rng.randint(0, 5), 100)                # M.h >= e_t
        # (y*Wplus).l = min corner, (y*Wplus).h = y.h*Wp.h (Wp.h >= 0)
        z_l = min(y_l * Wp_l, y_l * Wp_h, y_h * Wp_l, y_h * Wp_h)
        z_h = y_h * Wp_h
        sub_l = f_l * n_l * max(F(0), z_l - M_h)
        ok &= sub_l <= f_t * N_t * max(F(0), z_h - e_t)
        # zeta_t nondecreasing and z_h >= y_t*W_t
        fN = f_t * N_t
        if fN <= 1:
            zt = lambda z: z - fN * max(F(0), z - e_t)
            ok &= z_h >= y_t * W_t
            ok &= zt(z_h) >= zt(y_t * W_t)
            # full chain: code-zeta.h = z_h - sub_l >= zeta_t(y_t*W_t)
            ok &= z_h - sub_l >= zt(y_t * W_t)
    check("A7: zeta key step sub.l <= f_t*N_t*(z.h-e_t)+ and full chain", ok)


# --------------------- B. direction-gap search under verified facts only
def check_direction_gaps(rng):
    """Free-atom search: do the interval tests' soundness directions follow
from the verified facts alone?  Atoms are drawn subject ONLY to the facts
verified in the README; a violation means the proof obligation is unmet.

Test 1 (maxsum, cpp lines 234-237): need maxsum.h >= G_t.
Test 2 (zeta grouping, cpp line 221): need E.l <= true-E.
"""
    viol1 = None
    viol2 = None
    for _ in range(40000):
        # ---- true values
        f_t = F(rng.randint(0, 10), 10)
        d_t = F(rng.randint(0, 20), 100)
        V_t = F(rng.randint(5, 30), 10)
        N_t = max(F(0), 1 - d_t / V_t)
        b_t = F(rng.randint(1, 9), 10)
        p_t = (1 - f_t * N_t) / V_t
        if p_t < 0:
            continue
        y_t = F(rng.randint(5, 10), 10)
        U_t = F(rng.randint(5, 40), 10)
        W_t = F(rng.randint(0, 20), 10)
        t_t = F(rng.randint(0, 30), 10)
        e_t = t_t - U_t * W_t
        if e_t < 0 or e_t > y_t * W_t:
            continue
        c_t = f_t * N_t + b_t * p_t
        wc_t = y_t * (1 - f_t * N_t) - U_t * c_t
        G_t = c_t * t_t + wc_t * W_t
        # ---- intervals satisfying ONLY the verified facts
        f_l = f_t - F(rng.randint(0, 3), 100)
        f_h = f_t + F(rng.randint(0, 3), 100)
        if f_l < 0:
            f_l = F(0)
        V_l = V_t - F(rng.randint(0, 3), 100)
        V_h = V_t + F(rng.randint(0, 3), 100)
        if V_l <= 0:
            continue
        du = d_t + F(rng.randint(0, 30), 100)      # du >= d_t, possibly loose
        n_l = max(F(0), 1 - du / V_l)
        n_h = max(F(0), 1 - du / V_h)              # can be < N_t (the crux)
        if n_l > N_t:
            continue                                # verified fact n.l <= N_t
        B_l = b_t - F(rng.randint(0, 3), 100)
        B_h = b_t + F(rng.randint(0, 3), 100)
        if B_l < 0:
            B_l = F(0)
        # sl as the code computes it: (1-f*n)/V, ideal interval arithmetic
        fn_l = f_l * n_l
        fn_h = f_h * n_h
        sl_l = (1 - fn_h) / V_h
        sl_h = (1 - fn_l) / V_l
        if sl_h < p_t:
            continue                                # verified fact sl.h >= p_t
        y_l = y_t - F(rng.randint(0, 3), 100)
        y_h = y_t + F(rng.randint(0, 3), 100)
        U1_l = U_t - F(rng.randint(0, 3), 100)
        U1_h = U_t + F(rng.randint(0, 3), 100)
        if U1_l <= 0:
            continue
        W_l = W_t - F(rng.randint(0, 5), 100)       # W.l <= W_t
        if W_l < 0:
            W_l = F(0)
        Wp_h = W_t + F(rng.randint(0, 5), 100)      # Wplus.h >= W_t
        Wp_l = Wp_h - F(rng.randint(0, 20), 100)    # Wplus.l FREE (can exceed W_t)
        M_h = e_t + F(rng.randint(0, 5), 100)       # M.h >= e_t
        M_l = M_h - F(rng.randint(0, 5), 100)
        X = t_t + F(rng.randint(0, 5), 100)         # X >= t_t
        # ---- Test 1: maxsum (ideal interval arithmetic, no rounding)
        mcoef_l = f_l * n_l + B_l * sl_l
        mcoef_h = f_h * n_h + B_h * sl_h
        # wc = y*(1-f*n) - U1*mcoef
        one_minus_fn_l = 1 - fn_h
        one_minus_fn_h = 1 - fn_l
        y1m_l = min(y_l * one_minus_fn_l, y_l * one_minus_fn_h,
                    y_h * one_minus_fn_l, y_h * one_minus_fn_h)
        y1m_h = max(y_l * one_minus_fn_l, y_l * one_minus_fn_h,
                    y_h * one_minus_fn_l, y_h * one_minus_fn_h)
        U1m_l = U1_l * mcoef_l
        U1m_h = U1_h * mcoef_h
        wc_l = y1m_l - U1m_h
        wc_h = y1m_h - U1m_l
        term1_h = mcoef_h * X if mcoef_h >= 0 else mcoef_l * X
        corners = [wc_l * W_l, wc_l * Wp_h, wc_h * W_l, wc_h * Wp_h]
        maxsum_h = term1_h + max(corners)
        if maxsum_h < G_t:
            viol1 = dict(f_t=f_t, N_t=N_t, n_h=n_h, n_l=n_l, du=du, V_t=V_t,
                         V_h=V_h, b_t=b_t, p_t=p_t, sl_l=sl_l, sl_h=sl_h,
                         t_t=t_t, X=X, W_t=W_t, W_l=W_l, Wp_h=Wp_h, Wp_l=Wp_l,
                         e_t=e_t, M_h=M_h, U_t=U_t, y_t=y_t, c_t=c_t,
                         wc_t=wc_t, G_t=G_t, mcoef_h=mcoef_h, maxsum_h=maxsum_h,
                         deficit=G_t - maxsum_h)
            break
        # ---- Test 2: zeta grouping line 221 (ideal arithmetic)
        req1_l = F(rng.randint(0, 50), 10)
        req1_t = req1_l + F(rng.randint(0, 5), 100)     # req1.l <= req1_t
        nmax_t = F(rng.randint(0, 30), 10)
        nmax_h = nmax_t + F(rng.randint(0, 3), 100)     # nmax.h >= nmax_t
        ynmax_h = y_h * nmax_h                          # >= y_t*nmax_t
        yWplus_h = y_h * Wp_h                           # >= y_t*W_t
        # sub = f*n*pos(y*Wplus - M); (y*Wplus).l = min corner
        yWp_l = min(y_l * Wp_l, y_l * Wp_h, y_h * Wp_l, y_h * Wp_h)
        pos_l = max(F(0), yWp_l - M_h)
        sub_l = f_l * n_l * pos_l
        BslM_h = B_h * sl_h * M_h                       # >= b_t*p_t*e_t
        E_l = req1_l - ynmax_h - yWplus_h + sub_l - BslM_h
        zeta_t = y_t * W_t - f_t * N_t * max(F(0), y_t * W_t - e_t)
        true_E = req1_t - y_t * nmax_t - zeta_t - b_t * p_t * e_t
        if true_E > 0:
            continue                                # infeasible; skip
        if E_l > true_E:
            viol2 = dict(req1_l=req1_l, req1_t=req1_t, sub_l=sub_l,
                         pos_l=pos_l, yWp_l=yWp_l, Wp_l=Wp_l, W_t=W_t,
                         M_h=M_h, e_t=e_t, E_l=E_l, true_E=true_E,
                         excess=E_l - true_E)
            break
    check("B1: maxsum direction holds under verified facts (no violation found)",
          viol1 is None)
    if viol1:
        print("  maxsum violation margin:", float(viol1["deficit"]))
        print("  n_h < N_t:", float(viol1["n_h"]), "<", float(viol1["N_t"]))
    check("B2: zeta-grouping direction holds under verified facts (no violation)",
          viol2 is None)
    if viol2:
        print("  zeta violation margin:", float(viol2["excess"]))


# ------------------------------------- C. C++ inventory (drop-uniform source)
def check_cpp():
    root = Path(__file__).resolve().parent.parent
    src = (root / "drop-uniform/verify_order_split_drop_uniform.cpp").read_text(encoding="utf-8")
    patterns = {
        "S1 gap loop": r"I B=\(H\+c/A\)/k;\s*\n\s*I rem=1-D\*B-\(1-P\)\*\(1-du/D\);",
        "S1 m update": r"I m=B\+du\*\(1\+r\)/D/\(D\+gap\);",
        "S1 gap min": r"gap=min\(gap\.h,\(rem/m\)\.h\);",
        "S1 amin": r"I amin=max\(al\.l,\(\(1-gap\)\*A\+gap\*P\)\.l\);",
        "S1 first-drop tail": r"V\*\(H\+cc/A\)/k\+\(y-P\)\*n\+h\)\.l>1",
        "S2 R1": r"u/r\+logR\(pos\(P-u\),R\)\+logR\(pos\(amin-P\),D\+gap\)\)\.l>H\.h",
        "S2 R2": r"b\*\(1-gap\)/\(D\+gap\)\+logR\(pos\(amin-P-b\),U\+gap\)\)\.l>H\.h",
        "S3 children": r"I children=u\*pos\(amin/R-H\)\+pos\(P-u\)\*pos\(amin/D-H\);",
        "S3 e-lower": r"Wplus=I\(Wplus\.h\)-B\*pos\(T1\*\(1-gap\)-U1\*Wplus\)/U1;",
        "S4 W lower": r"I W=logR\(T1\*\(1-gap\),U1\+gap-h\);",
        "S4 M improved": r"I M=min\(m\.h,\(I\(T1\.h\)-U1\.l\*logR\(T1\.h,I\(U1\.l\)\+pos\(gap-h\)\.h\)\)\.h\);",
        "S4 (2) restored": r"zz/\(1-I\(B\.l\)\)\+h\*n-y\*sl\+f\*n\*alpha-sl\*\(1\+B\*y\)\*M\)\.l>0",
        "S4 zeta hazard": r"req1-y\*nmax-y\*Wplus\+f\*n\*pos\(y\*Wplus-M\)-B\*sl\*M\)\.l>0",
        "S4 maxsum": r"I maxsum=mcoef\*min\(tail\.h,T1\.h\)\+wc\*I\(W\.l,Wplus\.h\);",
        "S5 line 228": r"need\+dl\*P\*\(h\+B\*alpha\)/sq\(D\)-\(y\+M\)\*B\*P/D\)\.l>0",
        "S5 line 233": r"need\+dl\*P\*\(h\+B\*pos\(y\*loW-stronger\)\)/sq\(D\)-\(y\+stronger\)\*B\*P/D\)\.l>0",
        "cap initializer": r"I k=\(I\(448146\)/100000\)\.h",
    }
    for name, pat in patterns.items():
        check("C: present: " + name, re.search(pat, src) is not None)
    # every rejection predicate in the sharpening range rejects via .l>0
    bad = []
    for line in src.splitlines():
        if "return true" in line and any(
                k in line for k in ("req1", "maxsum", "need+", "Wplus.h<W.l",
                                    "zz/", "required-", "req-")):
            if ".l>0" not in line and "Wplus.h<W.l" not in line:
                bad.append(line.strip())
    check("C: sharpening-range predicates reject via .l>0 (or W-interval)", not bad)


def main():
    rng = random.Random(20261221)
    check_denominators(rng)
    check_s1(rng)
    check_s2(rng)
    check_s3(rng)
    check_s4(rng)
    check_s5(rng)
    check_zeta_step(rng)
    check_direction_gaps(rng)
    check_cpp()
    if FAIL:
        print("FAILURES: %d" % len(FAIL))
        for f_ in FAIL:
            print("  - " + f_)
        sys.exit(1)
    print("ALL CHECKS PASS")


if __name__ == "__main__":
    main()
