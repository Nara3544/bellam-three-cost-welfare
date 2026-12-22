#!/usr/bin/env python3
"""Signed-charge low-prefix comparison indexed by the true low CDF: exact checks.

Run with assertions enabled and without bytecode:
    python3 -B verify_prefix_cdf.py

All proof assertions use Fraction or integer arithmetic. Floating point is
used only in diagnostic printouts. The canonical activity replay imports the
repository's read-only exact engine in unified-k/breaker/canonical_k.py.

Parts:
  A. Signed-charge identity on the pair-nine obstruction seller: exact
     low-numerator identity, the single inequality a(U+xi)<=U, the variance
     identity, and the sign pattern of the charge.
  B. Support-size independence: at fixed (Q,w), re-splits of the low prefix
     with j=1,2,3 atoms leave the single-parameter index tbar invariant while
     the variance credit moves; Cauchy-Schwarz form of the variance.
  C. Split-dependence of the exact low numerator enters only through the low
     inverse moment sum p/c, exactly matched by the variance credit; the old
     per-rank AM-GM worst case uv/(Q+u)<=(1-sqrt Q)^2 leaves quantified slack.
  D. The pair-nine obstruction against the relaxed necessary system:
     physical aligned domain, activation, scalar bounds all hold; the
     high-equality necessary condition B(T1,j)>=1 fails.
  E. Exact grid search over the equal-hazard/equal-profit family: filter by
     the relaxed necessary system with and without the high-equality
     necessary condition; report the sign of the averaged transfer bracket
     sum q W_i beta_i = B(T1,2)-B(T0,1). Survivors are actual sellers in the
     family but are NOT proved attaining: the filter imposes only necessary
     conditions, not the high-equality equality S_high(K)=1 or stationarity.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("run without -O")

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "unified-k" / "breaker"))
import canonical_k as ck  # noqa: E402

T0 = F(454362, 100000)
T1 = F(448146, 100000)
DELTA = T0 - T1
ETA = {1: F(1, 4), 2: F(8, 27)}
E1 = ETA[2] * T1 - ETA[1] * T0
E2 = ETA[2] * T1**2 - ETA[1] * T0**2
TOL = F(1, 10**12)


def diagnostic(x):
    """Display only; never used in a proof assertion."""
    return f"{float(x):.15g}"


def sqrt_bracket(x, scale=10**15):
    """Return rational lo,hi with lo <= sqrt(x) <= hi, exactly checked."""
    root = isqrt((x.numerator * scale * scale) // x.denominator)
    lo, hi = F(root, scale), F(root + 1, scale)
    assert lo * lo <= x <= hi * hi
    return lo, hi


def build_equal_family(Q0, u, v, c1, c2, a, Y, m=6):
    """Equal-hazard/equal-profit family generalizing the pair-nine seller.

    Low prefix: normalized masses Q0,u,v at costs 0,c1,c2 (Q0+u+v=1).
    Live: m ranks each with hazard a and high-buyer profit Y; s=1-Y.
    Returns exact aligned coordinates in the general-inactive-transfer
    notation of pair-nine/verify_pair_nine.py.
    """
    assert Q0 + u + v == 1 and u > 0 and v > 0
    s = 1 - Y
    P = [F(1)]
    for _ in range(m):
        P.append(P[-1] * (1 - a))
    q = P[-1]
    w = u * c1 + v * c2
    costs = [F(0), c1, c2] + [1 - P[i + 1] * Y for i in range(m)]
    masses = [Q0 * q, u * q, v * q] + [q * a / P[i + 1] for i in range(m)]
    assert sum(masses) == 1 and sum(masses[:3]) == q
    assert 0 < c1 < c2 < costs[3]  # low costs below the first live cost
    rows = []
    S = F(0)
    for i in range(m):
        W = a * Y
        U = 1 - P[i] * Y
        D = 1 - Y + S - w
        G = S - Y + P[i] * Y
        rows.append((W, D, U, G))
        S += W
    M = sum(f * c for f, c in zip(masses, costs))
    mp = M / q
    assert mp == 1 / q - 1 - S + w
    A = 1 - w / s
    return dict(Q0=Q0, u=u, v=v, c1=c1, c2=c2, a=a, Y=Y, s=s, q=q, w=w,
                costs=costs, masses=masses, rows=rows, M=M, mp=mp, A=A, m=m)


def majorant(fam, T, j):
    """B(T,j) = q sum_i W_i [T + ((T+1)G_i - m' + ell_i(T,j))/D_i]."""
    q, w, mp, A = fam["q"], fam["w"], fam["mp"], fam["A"]
    total = F(0)
    for W, D, U, G in fam["rows"]:
        ell = ETA[j] * T * w * (T * A * U / mp - 1)
        total += q * W * (T + ((T + 1) * G - mp + ell) / D)
    return total


def bracket_terms(fam):
    """Exact per-rank transfer brackets beta_i and the weighted sum."""
    q, w, mp, A = fam["q"], fam["w"], fam["mp"], fam["A"]
    betas = []
    weighted = F(0)
    for W, D, U, G in fam["rows"]:
        rho = w * A * U / (mp * D)
        beta = -DELTA * (1 + G / D) + E2 * rho - E1 * w / D
        betas.append(beta)
        weighted += q * W * beta
    return betas, weighted


def physical_ok(fam):
    """Relaxed necessary system: physical aligned domain + activation + scalars."""
    q, w, s, mp, A = fam["q"], fam["w"], fam["s"], fam["mp"], fam["A"]
    if not (mp > 0 and A > 0 and w < s):
        return False
    if not (fam["Q0"] > F(57, 100) and 1 - fam["Q0"] > F(1, 26)):
        return False
    for W, D, U, G in fam["rows"]:
        if not (D > 0 and G >= 0 and U >= s):
            return False
        if G != D - U + w:
            return False
        rho = w * A * U / (mp * D)
        if not (0 <= rho <= 1):
            return False
        if not (A * U / mp > 1 / T1):  # physical activation
            return False
    return True


def main():
    # ============ Part A: signed-charge identity on the pair-nine seller ====
    fam = build_equal_family(F(4, 5), F(1, 100), F(19, 100), F(1, 10), F(1, 5),
                             F(1, 16), F(3, 4))
    seller = ck.ExactSeller.from_cf(fam["costs"], fam["masses"])
    assert seller.M == fam["M"] == F(84070787, 536870912)
    q, w, M, s, A, mp = (fam["q"], fam["w"], fam["M"], fam["s"], fam["A"],
                         fam["mp"])
    Q0, u, v, c1, c2 = fam["Q0"], fam["u"], fam["v"], fam["c1"], fam["c2"]
    assert (q, w, mp) == (F(11390625, 16777216), F(39, 1000),
                          F(84070787, 364500000))
    low = [(u, c1), (v, c2)]  # (p_ell, c_ell) for ell=1..j; p_0=Q0 at cost 0

    xi = w / (1 - w)
    a_al = s / (s + xi)
    H_al = (M + xi) / (1 + xi)

    for T in (T0, T1):
        # Size-biased true low measure: lam_ell = p_ell c_ell / w = c dF_low/w.
        lam = [p * c / w for p, c in low]
        assert sum(lam) == 1
        # Charge index t(c) = H_aligned/(T q a c); strictly in (0,1) here.
        t = [H_al / (T * q * a_al * c) for p, c in low]
        assert all(F(0) < tt < 1 for tt in t)
        tbar = sum(l * tt for l, tt in zip(lam, t))
        # Support-size independence: tbar depends only on the scalars (Q,w).
        assert tbar == H_al * (1 - Q0) / (T * q * a_al * w)
        # Variance and its exact Cauchy-Schwarz form.
        var = sum(l * (tt - tbar) ** 2 for l, tt in zip(lam, t))
        inv_moment = sum(p / c for p, c in low)
        assert var == (H_al / (T * q * a_al * w)) ** 2 * (
            w * inv_moment - (1 - Q0) ** 2)
        assert var > 0  # two distinct low costs: strict Cauchy-Schwarz

        for i, (W, D, U, G) in enumerate(fam["rows"], 1):
            z_i = (U + xi) / (1 + xi)
            assert z_i > c2  # entire low prefix present at aligned cutoffs
            B_i = T * q * U / (M + xi)
            g = [T - H_al / (q * a_al * c) for p, c in low]
            assert all(gg == T * (1 - tt) for gg, tt in zip(g, t))
            # Exact identity: LowNum = xi*T*sum lam (1-t)(z_i/c - 1).
            LowNum = sum((1 + xi) * p * (z_i - c) * gg
                         for (p, c), gg in zip(low, g))
            exact = xi * T * sum(l * (1 - tt) * (z_i / c - 1)
                                 for l, tt, (p, c) in zip(lam, t, low))
            assert LowNum == exact
            # The single inequality: a_al*(U+xi) <= U  iff  U >= s.
            assert a_al * (U + xi) <= U
            assert (a_al * (U + xi) == U) == (U == s)
            for tt, (p, c) in zip(t, low):
                assert z_i / c - 1 <= B_i * tt - 1
                # Gap is exactly xi*(U-s)/(s*c*(1+xi)).
                assert B_i * tt - z_i / c == xi * (U - s) / (s * c * (1 + xi))
            # Signed-charge integral and the variance identity.
            charge = xi * T * sum(l * (1 - tt) * (B_i * tt - 1)
                                  for l, tt in zip(lam, t))
            single = xi * T * (1 - tbar) * (B_i * tbar - 1)
            assert charge == single - xi * T * B_i * var
            assert LowNum <= charge <= single
            # Sign pattern: chi(c) > 0 iff t(c) > 1/B_i iff c < c*_i.
            c_star = U / (a_al * (1 + xi))
            for (p, c), tt in zip(low, t):
                chi = xi * T * (1 - tt) * (B_i * tt - 1)
                assert (chi > 0) == (tt > 1 / B_i)
                assert (chi > 0) == (c < c_star)
    print("PASS Part A: signed-charge identity, variance identity, sign pattern")
    print("  xi =", xi, " a_al =", a_al, " H_al =", H_al)
    print("  tbar(T1) =", H_al * (1 - Q0) / (T1 * q * a_al * w),
          "diagnostic", diagnostic(H_al * (1 - Q0) / (T1 * q * a_al * w)))

    # ===== Part B: support-size independence under low-prefix re-splits =====
    # Fixed scalars Q=4/5, w=39/1000 (the obstruction's); vary j and the split.
    Q_fix, w_fix = F(4, 5), F(39, 1000)
    splits = [
        [(F(1, 5), F(39, 200))],                                   # j=1
        [(F(1, 100), F(1, 10)), (F(19, 100), F(1, 5))],            # j=2 (obstruction)
        [(F(1, 200), F(1, 10)), (F(1, 100), F(3, 20)),
         (F(37, 200), F(1, 5))],                                   # j=3
        [(F(1, 100), F(1, 10)), (F(1, 100), F(9, 50)),
         (F(16, 100), F(1, 5)), (F(2, 100), F(21, 100))],          # j=4
    ]
    for split in splits:
        assert all(c > 0 for p, c in split)
        assert sum(p for p, c in split) == 1 - Q_fix
        assert sum(p * c for p, c in split) == w_fix
        cs = [c for p, c in split]
        assert all(cs[k] < cs[k + 1] for k in range(len(cs) - 1))
    T = T1
    xi_f = w_fix / (1 - w_fix)
    a_al_f = s / (s + xi_f)
    H_al_f = (M + xi_f) / (1 + xi_f)
    tbars, vars_ = [], []
    for split in splits:
        lam = [p * c / w_fix for p, c in split]
        assert sum(lam) == 1
        t = [H_al_f / (T * q * a_al_f * c) for p, c in split]
        tbar = sum(l * tt for l, tt in zip(lam, t))
        tbars.append(tbar)
        var = sum(l * (tt - tbar) ** 2 for l, tt in zip(lam, t))
        vars_.append(var)
        inv_moment = sum(p / c for p, c in split)
        assert var == (H_al_f / (T * q * a_al_f * w_fix)) ** 2 * (
            w_fix * inv_moment - (1 - Q_fix) ** 2)
        assert var >= 0
    # tbar exactly invariant across j=1..4 at fixed (Q,w).
    assert all(tb == tbars[0] for tb in tbars)
    assert tbars[0] == H_al_f * (1 - Q_fix) / (T * q * a_al_f * w_fix)
    # Variance zero iff a single low atom; positive otherwise.
    assert vars_[0] == 0
    assert all(vv > 0 for vv in vars_[1:])
    print("PASS Part B: tbar invariant across j=1..4 re-splits at fixed (Q,w)")
    print("  tbar =", tbars[0], "diagnostic", diagnostic(tbars[0]))
    print("  variances:", [diagnostic(vv) for vv in vars_])

    # ===== Part C: split-dependence enters only through the inverse moment ==
    # At each aligned cutoff of the obstruction seller, the exact low numerator
    # LowNum(split) varies across re-splits; the single-parameter bound does
    # not; the charge integral differs from it exactly by xi*T*B_i*Var.
    U1 = fam["rows"][0][2]  # first live cutoff U_1 = s = 1/4
    z_1 = (U1 + xi_f) / (1 + xi_f)
    B_1 = T * q * U1 / (M + xi_f)
    lowNums, charges = [], []
    for split in splits:
        lam = [p * c / w_fix for p, c in split]
        t = [H_al_f / (T * q * a_al_f * c) for p, c in split]
        g = [T * (1 - tt) for tt in t]
        LowNum = sum((1 + xi_f) * p * (z_1 - c) * gg
                     for (p, c), gg in zip(split, g))
        lowNums.append(LowNum)
        charge = xi_f * T * sum(l * (1 - tt) * (B_1 * tt - 1)
                                for l, tt in zip(lam, t))
        charges.append(charge)
        tbar = tbars[0]
        var = sum(l * (tt - tbar) ** 2 for l, tt in zip(lam, t))
        single = xi_f * T * (1 - tbar) * (B_1 * tbar - 1)
        assert charge == single - xi_f * T * B_1 * var
        assert LowNum <= charge <= single
    single = xi_f * T * (1 - tbars[0]) * (B_1 * tbars[0] - 1)
    # The single-parameter bound is one exact rational for all splits.
    assert all(cc <= single for cc in charges)
    # LowNum varies across splits (split-dependence is real, not an artifact).
    assert len(set(lowNums)) > 1
    # LowNum depends on the split only through sum p/c: verify by the exact
    # formula LowNum = (xi*T/w)[z_i((1-Q)-(H_al/(Tqa))sum p/c) - w
    #                              + (H_al/(Tqa))(1-Q)].
    for split, LN in zip(splits, lowNums):
        inv_moment = sum(p / c for p, c in split)
        formula = (xi_f * T / w_fix) * (
            z_1 * ((1 - Q_fix) - (H_al_f / (T * q * a_al_f)) * inv_moment)
            - w_fix + (H_al_f / (T * q * a_al_f)) * (1 - Q_fix))
        assert LN == formula
    print("PASS Part C: LowNum split-dependence is exactly the inverse moment")
    print("  LowNum across splits:", [diagnostic(x) for x in lowNums])
    print("  single-parameter bound (invariant):", diagnostic(single))

    # Old per-rank AM-GM worst case uv/(Q+u) <= (1-sqrt Q)^2: exact slack.
    uv_over = u * v / (Q0 + u)
    lo, hi = sqrt_bracket(Q0)
    amgm_lo = (1 - hi) ** 2
    amgm_hi = (1 - lo) ** 2
    assert uv_over <= amgm_hi
    assert amgm_lo <= amgm_hi
    print("PASS Part C: per-rank AM-GM worst case leaves exact slack")
    print("  uv/(Q+u) =", uv_over, "diagnostic", diagnostic(uv_over))
    print("  (1-sqrt Q)^2 in [", diagnostic(amgm_lo), ",",
          diagnostic(amgm_hi), "]")
    print("  slack ratio >=", diagnostic(amgm_lo / uv_over))

    # ===== Part D: obstruction vs the relaxed necessary system ==============
    assert physical_ok(fam)
    env = ck.ExactCanonicalEnv(seller, T1)
    score_lo, score_hi, terms = env.score_interval(tol=TOL, max_splits=1000)
    assert score_lo == score_hi and 0 < score_lo < 1
    # Cross-check against pair-nine's pinned exact values.
    from hashlib import sha256
    digest = sha256(
        f"{score_lo.numerator}/{score_lo.denominator}".encode()
    ).hexdigest()
    assert digest == (
        "b7b6e898247f0615456362bdbeed3a7d806752bc7591010b9d1c2354c43ed894")
    Bnew = majorant(fam, T1, 2)
    Bold = majorant(fam, T0, 1)
    assert Bnew == F(110780878797543632682626432498830974720363,
                     125378821283927465321794999383890109399040)
    assert Bold == F(1372513805267443135298319705562600550036559,
                     1565706256033435664506318041086627707617280)
    betas, weighted = bracket_terms(fam)
    assert Bnew - Bold == weighted > 0
    assert all(b > 0 for b in betas)
    # High-equality necessary condition: attaining with K<=T1 forces
    # B(T1,j) >= 1 + (T1-K) q sum W_i >= 1.  The obstruction violates it.
    sumW = sum(W for W, D, U, G in fam["rows"])
    assert Bnew < 1
    assert score_lo <= Bnew  # majorant at T=K=T1 (debit vanishes)
    assert score_lo < 1
    print("PASS Part D: obstruction satisfies physical/activation/scalar")
    print("  but fails high equality: B(T1,2) =", diagnostic(Bnew), "< 1;",
          "S_high(T1) =", diagnostic(score_lo), "< 1")
    print("  B(T0,1) =", diagnostic(Bold),
          " score SHA-256 matches pair-nine pinned value")
    print("  all six brackets positive; averaged bracket =",
          diagnostic(weighted), "> 0")

    # ===== Part E: exact grid search over the equal family ==================
    # Filter by the relaxed necessary system, with and without the
    # high-equality necessary condition B(T1,2) >= 1.  Report the sign of the
    # averaged bracket.  Every grid point is an actual seller (costs/masses
    # built exactly); the filter imposes only necessary conditions, so
    # survivors are NOT proved attaining.
    a_vals = [F(1, 16), F(1, 12), F(1, 10), F(1, 8), F(1, 7), F(1, 6), F(1, 5)]
    Y_vals = [F(3, 4), F(4, 5), F(5, 6), F(9, 10), F(19, 20)]
    Q_vals = [F(3, 5), F(7, 10), F(4, 5), F(5, 6), F(9, 10)]
    u_vals = [F(1, 100), F(1, 20), F(1, 10), F(1, 5)]
    c1_vals = [F(1, 20), F(1, 10), F(1, 5)]
    c2_ratios = [F(3, 2), F(2), F(3)]

    n_total = n_phys = n_heq = 0
    n_phys_pos = n_heq_pos = n_heq_neg = 0
    heq_pos_examples = []
    phys_pos_heqfail = 0
    obstruction_seen = False
    max_B_phys = F(0)
    for a in a_vals:
        for Y in Y_vals:
            for Q0g in Q_vals:
                for ug in u_vals:
                    vg = 1 - Q0g - ug
                    if vg <= 0:
                        continue
                    for c1g in c1_vals:
                        for ratio in c2_ratios:
                            c2g = c1g * ratio
                            n_total += 1
                            try:
                                f2 = build_equal_family(Q0g, ug, vg, c1g, c2g,
                                                        a, Y)
                            except AssertionError:
                                continue
                            if not physical_ok(f2):
                                continue
                            n_phys += 1
                            Bn = majorant(f2, T1, 2)
                            Bo = majorant(f2, T0, 1)
                            _, wsum = bracket_terms(f2)
                            assert Bn - Bo == wsum
                            if Bn > max_B_phys:
                                max_B_phys = Bn
                            if (Q0g, ug, c1g, c2g, a, Y) == (
                                    F(4, 5), F(1, 100), F(1, 10), F(1, 5),
                                    F(1, 16), F(3, 4)):
                                obstruction_seen = True
                                assert wsum > 0 and Bn < 1
                            if wsum > 0:
                                n_phys_pos += 1
                                if Bn < 1:
                                    phys_pos_heqfail += 1
                            if Bn >= 1:
                                n_heq += 1
                                if wsum > 0:
                                    n_heq_pos += 1
                                    if len(heq_pos_examples) < 8:
                                        heq_pos_examples.append(
                                            (Q0g, ug, vg, c1g, c2g, a, Y,
                                             Bn, wsum))
                                else:
                                    n_heq_neg += 1
    assert obstruction_seen
    print("PASS Part E: exact grid search over the equal family")
    print("  grid points:", n_total, " physical+activation+scalar:", n_phys)
    print("  max B(T1,2) over physical points:", diagnostic(max_B_phys))
    print("  physical with positive averaged bracket:", n_phys_pos,
          " (of which B(T1,2)<1:", phys_pos_heqfail, ")")
    print("  physical with B(T1,2)>=1 (high-equality necessary):", n_heq)
    print("    of which averaged bracket > 0:", n_heq_pos,
          " <= 0:", n_heq_neg)
    for ex in heq_pos_examples:
        print("    heq+posbracket example: Q,u,v,c1,c2,a,Y =",
              [str(x) for x in ex[:7]])
        print("      B(T1,2) =", diagnostic(ex[7]),
              " avg bracket =", diagnostic(ex[8]))

    # ===== Part F: random exact search over general (unequal) families ======
    # Arbitrary live hazards a_i and decreasing profits Y_i.  Every sampled
    # point is an actual finite seller (exact costs/masses); the filter
    # imposes only the relaxed necessary conditions, so survivors are NOT
    # proved attaining.  Points with B(T1,2)>=1 and positive averaged bracket
    # would obstruct the averaged comparison under the high-equality
    # necessary condition alone.
    import random
    rng = random.Random(20261219)

    def rand_frac(lo, hi, max_den=64):
        """Exact rational in [lo,hi]; generation only, assertions exact."""
        while True:
            d = rng.randint(1, max_den)
            n_lo = -((-lo.numerator * d) // lo.denominator)  # ceil(lo*d)
            n_hi = (hi.numerator * d) // hi.denominator      # floor(hi*d)
            if n_lo > n_hi:
                continue
            f = F(rng.randint(n_lo, n_hi), d)
            if lo <= f <= hi:
                return f

    def build_general_family(Q0, u, v, c1, c2, a_list, Y_list):
        m = len(a_list)
        assert len(Y_list) == m and Q0 + u + v == 1 and u > 0 and v > 0
        s = 1 - Y_list[0]
        P = [F(1)]
        for a in a_list:
            P.append(P[-1] * (1 - a))
        q = P[-1]
        w = u * c1 + v * c2
        costs = ([F(0), c1, c2]
                 + [1 - P[i + 1] * Y_list[i] for i in range(m)])
        masses = ([Q0 * q, u * q, v * q]
                  + [q * a_list[i] / P[i + 1] for i in range(m)])
        assert sum(masses) == 1 and sum(masses[:3]) == q
        assert all(costs[i] < costs[i + 1] for i in range(len(costs) - 1))
        assert costs[-1] < 1
        rows = []
        S = F(0)
        for i in range(m):
            W = a_list[i] * Y_list[i]
            U = 1 - P[i] * Y_list[i]
            D = 1 - Y_list[i] + S - w
            G = S - Y_list[i] + P[i] * Y_list[i]
            rows.append((W, D, U, G))
            S += W
        M = sum(f * c for f, c in zip(masses, costs))
        mp = M / q
        assert mp == 1 / q - 1 - S + w
        A = 1 - w / s
        return dict(Q0=Q0, u=u, v=v, c1=c1, c2=c2, s=s, q=q, w=w,
                    costs=costs, masses=masses, rows=rows, M=M, mp=mp, A=A,
                    m=m)

    n_samples = 4000
    n_gen_phys = n_gen_heq = n_gen_heq_pos = 0
    max_B_gen = F(0)
    gen_heq_pos = []
    for _ in range(n_samples):
        a_list = [rand_frac(F(1, 100), F(1, 3)) for _ in range(6)]
        Y1 = rand_frac(F(1, 2), F(19, 20))
        Y_list = [Y1]
        for _ in range(5):
            Y_list.append(rand_frac(Y_list[-1] / 2, Y_list[-1]))
        # Decreasing Y_list gives live cost ordering automatically:
        # (1-a_{i+1}) Y_{i+1} <= (1-a_{i+1}) Y_i < Y_i.
        C1 = 1 - (1 - a_list[0]) * Y_list[0]
        if C1 <= F(1, 50):
            continue
        c1g = rand_frac(F(1, 200), C1 / 3)
        c2g = rand_frac(c1g * F(6, 5), C1 * F(2, 3))
        if c2g <= c1g:
            continue
        Q0g = rand_frac(F(3, 5), F(9, 10))
        ug = rand_frac(F(1, 1000), F(1, 5))
        vg = 1 - Q0g - ug
        if vg <= 0:
            continue
        try:
            fg = build_general_family(Q0g, ug, vg, c1g, c2g, a_list, Y_list)
        except AssertionError:
            continue
        if not physical_ok(fg):
            continue
        n_gen_phys += 1
        Bn = majorant(fg, T1, 2)
        Bo = majorant(fg, T0, 1)
        _, wsum = bracket_terms(fg)
        assert Bn - Bo == wsum
        if Bn > max_B_gen:
            max_B_gen = Bn
        if Bn >= 1:
            n_gen_heq += 1
            if wsum > 0:
                n_gen_heq_pos += 1
                if len(gen_heq_pos) < 6:
                    gen_heq_pos.append((fg, Bn, wsum))
    print("PASS Part F: random exact search over general families")
    print("  samples:", n_samples, " physical+activation+scalar:", n_gen_phys)
    print("  max B(T1,2) over physical points:", diagnostic(max_B_gen))
    print("  with B(T1,2)>=1 (high-equality necessary):", n_gen_heq)
    print("    of which averaged bracket > 0:", n_gen_heq_pos)
    # Engine-check up to three high-equality positive-bracket points: does
    # the actual canonical activity at K=T1 match two inactive / six live?
    for fg, Bn, wsum in gen_heq_pos[:3]:
        try:
            sg = ck.ExactSeller.from_cf(fg["costs"], fg["masses"])
            envg = ck.ExactCanonicalEnv(sg, T1)
            lo_g, hi_g, terms_g = envg.score_interval(tol=TOL, max_splits=1000)
            n_inactive = sum(1 for row in terms_g if row[1] == 0)
            print("    engine check: B(T1,2) =", diagnostic(Bn),
                  " avg bracket =", diagnostic(wsum),
                  " S_high(T1) =", diagnostic(lo_g),
                  " zero-score ranks at T1 =", n_inactive, "of", len(terms_g))
        except Exception as exc:  # noqa: BLE001 - diagnostic only
            print("    engine check failed:", type(exc).__name__, exc)
    print("ALL PREFIX-CDF CHECKS PASS")


if __name__ == "__main__":
    main()
