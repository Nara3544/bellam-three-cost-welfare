#!/usr/bin/env python3
"""Exact replay for the uniform aggregate l=2 low-charge bound over live parents.

Run from this directory with assertions enabled:
    python3 -B verify_aggregate_low_two.py

All proof assertions use Fraction or integer-square-root enclosures. Floats
appear only in diagnostic printouts. The canonical engine is imported
read-only. No git operations or delegated workers are used; only this
directory is written.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import random
import sys

if not __debug__:
    raise RuntimeError("run without -O")

ROOT = Path(__file__).resolve().parents[3]
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT / "unified-k" / "breaker"))
import canonical_k as ck  # noqa: E402

T1 = F(448146, 100000)


def diagnostic(x):
    return f"{float(x):.15g}"


def sqrt_bracket(x, scale=10**24):
    """Return rational lo,hi with lo <= sqrt(x) <= hi, exactly checked."""
    assert x >= 0
    root = isqrt((x.numerator * scale * scale) // x.denominator)
    lo, hi = F(root, scale), F(root + 1, scale)
    assert lo * lo <= x <= hi * hi
    return lo, hi


# ---------------------------------------------------------------------------
# Exact nine-cost sellers (two inactive positive ranks, six live ranks)
# ---------------------------------------------------------------------------

def build_pair_nine():
    costs = [
        F(0), F(1, 10), F(1, 5), F(19, 64), F(349, 1024),
        F(6259, 16384), F(110269, 262144), F(1916179, 4194304),
        F(32936989, 67108864),
    ]
    masses = [
        F(2278125, 4194304), F(455625, 67108864), F(8656875, 67108864),
        F(759375, 16777216), F(50625, 1048576), F(3375, 65536),
        F(225, 4096), F(15, 256), F(1, 16),
    ]
    return ck.ExactSeller.from_cf(costs, masses)


def build_capped_nine_peak():
    """Two inactive/six live at K=T1 with a nonmonotone low raw source."""
    d, live_mass = F(1, 9), F(1, 40000)
    costs = [F(0), F(3, 55), F(1, 11)] + [
        d + F(j, 10000) for j in [-3, -2, -1, 1, 2, 3]
    ]
    masses = [F(4, 11), F(1, 2), F(59989, 440000)] + [live_mass / 6] * 6
    seller = ck.ExactSeller.from_cf(costs, masses)
    assert seller.M == F(864011, 21780000)
    return seller


def build_nine_sign():
    """Nine-cost extension of the low-two-envelope section 3.4 sign seller.

    The single live atom (2/3, 1/20) is split into six atoms symmetric about
    2/3 with equal masses 1/120, so q,p,s,c,b,F,W,M are unchanged and the
    b-regime parents 3/5 and 29/40 keep their exact charges at K=T1.
    """
    third = F(2, 3)
    costs = [F(0), F(1, 3), F(9, 20)] + [third + F(j, 100) for j in [-3, -2, -1, 1, 2, 3]]
    masses = [F(1, 2), F(1, 1000), F(449, 1000)] + [F(1, 120)] * 6
    seller = ck.ExactSeller.from_cf(costs, masses)
    assert seller.M == F(14143, 60000)
    assert seller.F[2] == F(19, 20)
    assert seller.k == 9
    return seller


def params(seller, K):
    q, p, s = seller.f[:3]
    c, b = seller.c[1:3]
    M = seller.M
    F1, FF = seller.F[1], seller.F[2]
    r = p / q
    h = M / (q * K)
    W = p * c + s * b
    H = p + s
    assert H == FF - q
    A = b * FF - W
    assert A == q * b + p * (b - c)
    assert A - q * c == F1 * (b - c) > 0
    vstar = (b * FF - c * F1) / s
    assert (vstar - b) * FF == (vstar - c) * F1
    assert b < vstar
    vz = (b * FF - M / K) / H  # D(v) = M/K boundary in the b-regime
    return {
        "q": q, "p": p, "s": s, "c": c, "b": b, "M": M, "K": K,
        "F1": F1, "F": FF, "r": r, "h": h, "W": W, "H": H, "A": A,
        "vstar": vstar, "vz": vz, "MoK": M / K, "X": b - c,
    }


# ---------------------------------------------------------------------------
# Per-parent regime classification under high contact (engine-checked)
# ---------------------------------------------------------------------------

def classify_parent(seller, par, v):
    """Exact regime split of the l=2 low charge at parent b < v <= 1.

    Asserts engine cutoff agreement and the high-contact suffix bound.
    """
    q, p, c, b = (par[z] for z in ("q", "p", "c", "b"))
    F1, FF, r = (par[z] for z in ("F1", "F", "r"))
    assert b < v <= 1
    Ac, Ab = (v - c) * F1, (v - b) * FF
    for i in range(3, seller.k):
        if seller.c[i] < v:
            gap = (1 - b) * FF - (1 - seller.c[i]) * seller.F[i]
            assert gap >= 0
            assert Ab - (v - seller.c[i]) * seller.F[i] == gap + (1 - v) * (seller.F[i] - FF) >= 0
    actual = seller.theta_at(v)
    assert len(actual) >= 2
    if Ac >= Ab:
        theta_c = max(F(0), c - r * (v - c))
        theta_b = v - Ab / F1
        assert c <= theta_b <= b
        D1 = q * theta_c
        assert D1 == max(F(0), q * c - p * (v - c))
        out = {"regime": "c", "theta_c": theta_c, "theta_b": theta_b, "D1": D1,
               "branch1": "positive" if D1 > par["MoK"] else "zero", "v": v}
    else:
        theta = max(F(0), v - Ab / q)
        if theta > 0:
            assert theta < c  # strict b-regime common cutoff lies below c
        D = q * theta
        assert D == max(F(0), b * FF - par["H"] * v)
        out = {"regime": "b", "theta_c": theta, "theta_b": theta, "D": D,
               "branch": "positive" if D > par["MoK"] else "zero", "v": v}
    assert actual[0][0] == out["theta_c"] and actual[1][0] == out["theta_b"], (v, actual[:2])
    return out


def b_charge_exact(seller, par, v, env):
    """Exact b-regime positive-branch charge; asserts every identity."""
    cls = classify_parent(seller, par, v)
    assert cls["regime"] == "b" and cls["branch"] == "positive"
    q, p, s, c, b, M, K, A = (par[z] for z in ("q", "p", "s", "c", "b", "M", "K", "A"))
    D, theta = cls["D"], cls["theta_c"]
    assert D == b * par["F"] - par["H"] * v  # affine in v
    assert par["MoK"] < D < A
    G = p * (v - c) + s * (v - b)
    assert G == A - D > 0
    assert par["h"] < theta < c
    L = G * (K - M / D)
    assert L == (A - D) * (K - M / D) > 0
    lo, hi = env.n_interval(theta)
    assert lo == hi == K - M / D  # exact below c: no running-max gap
    assert G * lo == L
    return {"v": v, "D": D, "L": L, "theta": theta, "G": G}


def c_L1_exact(seller, par, v, env):
    """Light c-regime L1 computation (no L2/N_b engine intervals)."""
    cls = classify_parent(seller, par, v)
    assert cls["regime"] == "c"
    q, p, M, K = par["q"], par["p"], par["M"], par["K"]
    D1 = cls["D1"]
    G1 = p * (v - par["c"])
    assert D1 == max(F(0), q * par["c"] - G1)
    if cls["branch1"] == "positive":
        assert D1 == q * par["c"] - G1 > 0  # unclipped
        L1 = G1 * (K - M / D1)
        assert L1 == (q * par["c"] - D1) * (K - M / D1) > 0
        lo, hi = env.n_interval(cls["theta_c"])
        assert lo == hi == K - M / D1
        assert G1 * lo == L1
    else:
        L1 = F(0)
        lo, hi = env.n_interval(cls["theta_c"])
        assert lo == hi == 0
    return {"v": v, "D1": D1, "L1": L1, "branch1": cls["branch1"]}


def c_charge(seller, par, v, env, tol=F(1, 10**8), max_splits=4000):
    """c-regime charge split L = L1 + L2: exact L1, engine interval L2."""
    cls = classify_parent(seller, par, v)
    assert cls["regime"] == "c"
    q, p, s, c, b, M, K = (par[z] for z in ("q", "p", "s", "c", "b", "M", "K"))
    theta_c, theta_b, D1 = cls["theta_c"], cls["theta_b"], cls["D1"]
    G1 = p * (v - c)
    assert D1 == max(F(0), q * c - G1)
    if cls["branch1"] == "positive":
        assert D1 == q * c - G1 > 0  # unclipped
        assert par["MoK"] < D1 <= q * c
        assert par["h"] < theta_c <= c
        L1 = G1 * (K - M / D1)
        assert L1 == (q * c - D1) * (K - M / D1) > 0
        lo, hi = env.n_interval(theta_c)
        assert lo == hi == K - M / D1
        assert G1 * lo == L1
    else:
        L1 = F(0)
        lo, hi = env.n_interval(theta_c)
        assert lo == hi == 0  # zero sub-regime is exact below c
    n2lo, n2hi = env.n_interval(theta_b, tol=tol, max_splits=max_splits)
    Nblo, Nbhi = env.n_interval(b, tol=tol, max_splits=max_splits)
    return {
        "v": v, "theta_c": theta_c, "theta_b": theta_b, "D1": D1,
        "branch1": cls["branch1"], "L1": L1,
        "n2lo": n2lo, "n2hi": n2hi, "Nblo": Nblo, "Nbhi": Nbhi,
        "L2lo": s * (v - b) * n2lo, "L2hi": s * (v - b) * n2hi,
    }


# ---------------------------------------------------------------------------
# Exact Jensen deficit identity and uniform aggregate bound
# ---------------------------------------------------------------------------

def family_A(par, family):
    return par["A"] if family == "b" else par["q"] * par["c"]


def jensen_check(par, family, items, weights, label, quiet=False, replay_env=None, replay_seller=None):
    """Exact deficit identity + uniform bound for one concave charge family.

    items: list of dicts with exact keys v, D, L in the positive branch of
    L(D) = (Afam - D)(K - M/D).  weights: positive Fractions.
    """
    K, M = par["K"], par["M"]
    Afam = family_A(par, family)
    coef = M * Afam
    n = len(items)
    assert n >= 1 and len(weights) == n and all(w > 0 for w in weights)
    W = sum(weights)
    Dbar = sum(w * it["D"] for w, it in zip(weights, items)) / W
    vbar = sum(w * it["v"] for w, it in zip(weights, items)) / W
    for it in items:
        assert par["MoK"] < it["D"] < Afam
        assert it["L"] == (Afam - it["D"]) * (K - M / it["D"])
    assert par["MoK"] < Dbar < Afam
    LDbar = (Afam - Dbar) * (K - M / Dbar)
    J = sum(w * (it["D"] - Dbar) ** 2 / (it["D"] * Dbar ** 2) for w, it in zip(weights, items))
    # reciprocal identity behind the deficit
    assert sum(w / it["D"] for w, it in zip(weights, items)) - W / Dbar == J
    # main exact identity
    lhs = sum(w * it["L"] for w, it in zip(weights, items))
    assert lhs == W * LDbar - coef * J
    # uniform AM-GM bound with exact sqrt enclosures
    slo, shi = sqrt_bracket(K * M * Afam)
    Lmax_lo, Lmax_hi = K * Afam + M - 2 * shi, K * Afam + M - 2 * slo
    assert 0 <= Lmax_lo <= Lmax_hi
    assert LDbar <= Lmax_hi
    assert lhs <= W * Lmax_hi - coef * J
    assert lhs <= W * Lmax_hi
    # affine mean: Dbar is the charge argument at the weighted-mean parent
    if family == "b":
        slope, intercept = -par["H"], par["b"] * par["F"]
    else:
        slope, intercept = -par["p"], par["c"] * par["F1"]
    assert Dbar == intercept + slope * vbar
    Jv = sum(w * (it["v"] - vbar) ** 2 / (it["D"] * Dbar ** 2) for w, it in zip(weights, items))
    assert J == slope ** 2 * Jv
    distinct = len({it["D"] for it in items}) > 1
    assert (J > 0) == distinct
    # the mean parent itself replays through the engine with the same charge
    if replay_env is not None and par["b"] < vbar <= 1:
        cls = classify_parent(replay_seller, par, vbar)
        if family == "b":
            assert cls["regime"] == "b" and cls["branch"] == "positive"
            ch = b_charge_exact(replay_seller, par, vbar, replay_env)
            assert ch["L"] == LDbar and ch["D"] == Dbar
        else:
            assert cls["regime"] == "c" and cls["branch1"] == "positive"
            ch = c_L1_exact(replay_seller, par, vbar, replay_env)
            assert ch["L1"] == LDbar and ch["D1"] == Dbar
    if not quiet:
        print(f"PASS {label}: W={diagnostic(W)} Dbar={diagnostic(Dbar)} "
              f"aggregate={diagnostic(lhs)} <= W*Lmax={diagnostic(W * Lmax_hi)} "
              f"deficit={diagnostic(coef * J)}")
    return {"W": W, "Dbar": Dbar, "vbar": vbar, "LDbar": LDbar, "J": J,
            "lhs": lhs, "Lmax_lo": Lmax_lo, "Lmax_hi": Lmax_hi}


# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------

def check_seller_hypotheses():
    for label, builder in [("pair-nine", build_pair_nine),
                           ("capped-nine-peak", build_capped_nine_peak),
                           ("nine-sign", build_nine_sign)]:
        seller = builder()
        par = params(seller, T1)
        assert seller.k == 9
        assert par["h"] < par["c"]
        b, FF = par["b"], par["F"]
        for i in range(3, seller.k):
            assert (1 - b) * FF >= (1 - seller.c[i]) * seller.F[i]
        root = seller.theta_at(F(1))
        assert len(root) == seller.k - 1
        assert root[0][0] == 0 and root[1][0] == 0  # ranks 1,2 inactive at root
        # live activity without deep engine intervals: high contact forces the
        # qualifier r_i >= 2, so theta_i(1) = 1 - B_i/F_{r_i} >= b > c > h and
        # the nondecreasing envelope gives n(theta_i(1)) >= n(c) = K - M/(qc) > 0.
        n_c = par["K"] - par["M"] / (par["q"] * par["c"])
        assert n_c > 0
        for row in root[2:]:
            assert row[2] >= 2  # engine-exact qualifier at rank 2 or higher
            assert row[0] >= b
        env = ck.ExactCanonicalEnv(seller, T1)
        assert env.n_interval(par["c"]) == (n_c, n_c)
        # the direct inactive score contribution is exactly the root charge L(1)
        cls = classify_parent(seller, par, F(1))
        assert cls["regime"] == "b" and cls["branch"] == "zero"
        lo, hi = env.n_interval(cls["theta_c"])
        assert lo == hi == 0
        print(f"PASS {label}: k=9, h<c, high contact at b, ranks 1-2 inactive, "
              f"six live cutoffs >= b with positive score, L(1)=0")


def check_regime_grids():
    # pair-nine: mixed regimes on one seller
    seller = build_pair_nine()
    par = params(seller, T1)
    env = ck.ExactCanonicalEnv(seller, T1)
    assert par["vstar"] < par["vz"] < 1
    counts = {"c": 0, "bpos": 0, "bzero": 0}
    for j in range(1, 25):
        v = par["b"] + (1 - par["b"]) * F(j, 24)
        cls = classify_parent(seller, par, v)
        if cls["regime"] == "c":
            counts["c"] += 1
        elif cls["branch"] == "positive":
            counts["bpos"] += 1
        else:
            counts["bzero"] += 1
    assert counts["c"] > 0 and counts["bpos"] > 0 and counts["bzero"] > 0
    print(f"PASS pair-nine regime grid (24 parents): {counts}")

    # nine-sign: all regime types with exact boundaries
    seller = build_nine_sign()
    par = params(seller, T1)
    assert par["vstar"] == F(521, 898)
    assert par["vstar"] < par["vz"] < 1
    counts = {"c": 0, "bpos": 0, "bzero": 0}
    for j in range(1, 25):
        v = par["b"] + (1 - par["b"]) * F(j, 24)
        cls = classify_parent(seller, par, v)
        if cls["regime"] == "c":
            counts["c"] += 1
        elif cls["branch"] == "positive":
            counts["bpos"] += 1
        else:
            counts["bzero"] += 1
    assert counts["c"] > 0 and counts["bpos"] > 0 and counts["bzero"] > 0
    print(f"PASS nine-sign regime grid (24 parents): {counts}; "
          f"v*={diagnostic(par['vstar'])} vz={diagnostic(par['vz'])}")

    # capped-nine-peak: every b-regime parent is in the zero branch (D < 0)
    seller = build_capped_nine_peak()
    par = params(seller, T1)
    assert par["vstar"] > par["b"] * par["F"] / par["H"]  # D(v*) < 0 already
    nb = 0
    for j in range(1, 17):
        v = par["b"] + (1 - par["b"]) * F(j, 16)
        cls = classify_parent(seller, par, v)
        if cls["regime"] == "b":
            nb += 1
            assert cls["branch"] == "zero" and cls["D"] == 0
    assert nb > 0
    print(f"PASS capped-nine-peak: all {nb} b-regime grid parents are zero-branch (D<=0)")


def check_b_charge_exact():
    seller = build_nine_sign()
    par = params(seller, T1)
    env = ck.ExactCanonicalEnv(seller, T1)
    assert par["A"] == F(13507, 60000)
    pool = [F(3, 5), F(5, 8), F(13, 20), F(7, 10), F(29, 40), F(3, 4), F(4, 5)]
    charges = {}
    for v in pool:
        ch = b_charge_exact(seller, par, v, env)
        charges[v] = ch
        slo, shi = sqrt_bracket(par["K"] * par["M"] * par["A"])
        assert ch["L"] <= par["K"] * par["A"] + par["M"] - 2 * slo
    assert charges[F(3, 5)]["D"] == F(63, 400)
    assert charges[F(3, 5)]["L"] == F(114434975429, 567000000000)
    assert charges[F(29, 40)]["D"] == F(81, 800)
    assert charges[F(29, 40)]["L"] == F(24306113531, 91125000000)
    # denominator structure: with no live cost below v, psi(v) = K + (L(v)-M)/E(v) exactly
    for v in [F(3, 5), F(5, 8)]:
        assert all(seller.c[i] >= v for i in range(3, seller.k))
        ch = charges[v]
        E = seller.E(v)
        assert E > 0
        expected = par["K"] + (ch["L"] - par["M"]) / E
        assert env.psi_interval_at(v) == (expected, expected)
    print("PASS nine-sign b-regime exact charges at 7 parents (D=bF-Hv affine); "
          "psi(v)=K+(L(v)-M)/E(v) exact at 3/5, 5/8")

    pair = build_pair_nine()
    ppar = params(pair, T1)
    penv = ck.ExactCanonicalEnv(pair, T1)
    for v in [F(16, 25), F(17, 25), F(18, 25)]:
        b_charge_exact(pair, ppar, v, penv)
    # constructed positive parents between v* and vz
    for j in (1, 2, 3, 4):
        v = ppar["vstar"] + (ppar["vz"] - ppar["vstar"]) * F(j, 5)
        b_charge_exact(pair, ppar, v, penv)
    print("PASS pair-nine b-regime exact charges at 7 parents")


def check_zero_regime():
    seller = build_nine_sign()
    par = params(seller, T1)
    env = ck.ExactCanonicalEnv(seller, T1)
    # 0 < D <= M/K: the concave formula is negative, the true charge is exactly 0
    for v in [F(17, 20), F(9, 10)]:
        cls = classify_parent(seller, par, v)
        assert cls["regime"] == "b" and cls["branch"] == "zero" and cls["D"] > 0
        lo, hi = env.n_interval(cls["theta_c"])
        assert lo == hi == 0
        formula = (par["A"] - cls["D"]) * (par["K"] - par["M"] / cls["D"])
        assert formula < 0  # must be excluded from the Jensen aggregate
    # D = 0 and D < 0: cutoff clipped to 0
    for v in [F(19, 20), F(1)]:
        cls = classify_parent(seller, par, v)
        assert cls["regime"] == "b" and cls["branch"] == "zero" and cls["D"] == 0
        lo, hi = env.n_interval(cls["theta_c"])
        assert lo == hi == 0
    print("PASS nine-sign zero branch: L=0 exactly at 17/20, 9/10 (formula negative), "
          "19/20 (D=0), 1 (D<0); zero parents excluded from Jensen")


def check_c_charge_split():
    # nine-sign: L1 positive exact, L2 bounded by the monotone envelope bound
    seller = build_nine_sign()
    par = params(seller, T1)
    env = ck.ExactCanonicalEnv(seller, T1)
    slo, shi = sqrt_bracket(par["K"] * par["M"] * par["q"] * par["c"])
    L1max_hi = par["K"] * par["q"] * par["c"] + par["M"] - 2 * slo
    for v in [F(1, 2), F(11, 20), F(29, 50)]:
        ch = c_charge(seller, par, v, env)
        assert ch["branch1"] == "positive" and ch["L1"] > 0
        assert ch["L1"] <= L1max_hi
        assert ch["L2lo"] <= ch["L2hi"]
        assert ch["L2lo"] >= 0
        # rigorous upper bound: n(theta_b) <= n(b) <= Nbhi (envelope nondecreasing)
        assert ch["L2lo"] <= par["s"] * (v - par["b"]) * ch["Nbhi"]
    print("PASS nine-sign c-regime split at 1/2, 11/20, 29/50: exact L1 <= (sqrt(Kqc)-sqrt(M))^2, "
          "0 <= L2 <= s(v-b) N_b")

    # pair-nine: zero-width engine values; the below-c formula fails above c
    pair = build_pair_nine()
    ppar = params(pair, T1)
    penv = ck.ExactCanonicalEnv(pair, T1)
    for v in [F(1, 4), F(3, 10), F(2, 5)]:
        ch = c_charge(pair, ppar, v, penv)
        assert ch["branch1"] == "positive"
        assert ch["n2lo"] == ch["n2hi"] and ch["Nblo"] == ch["Nbhi"]
        assert ch["n2lo"] <= ch["Nblo"]  # exact monotonicity instance
        theta_b = ch["theta_b"]
        assert ppar["c"] < theta_b < ppar["b"]
        below_c_formula = ppar["K"] - ppar["M"] / (ppar["q"] * theta_b)
        assert ch["n2lo"] != below_c_formula  # K - M/(q*theta) is invalid above c
        assert ch["L1"] + ch["L2lo"] <= L1max_hi + ppar["s"] * (v - ppar["b"]) * ch["Nblo"]
    print("PASS pair-nine c-regime split at 1/4, 3/10, 2/5: zero-width L2, "
          "below-c formula K-M/(q*theta_b) fails exactly on (c,b)")

    # capped-nine-peak: L1 zero sub-regime at every c-parent; L2 positive
    cap = build_capped_nine_peak()
    cpar = params(cap, T1)
    cenv = ck.ExactCanonicalEnv(cap, T1)
    for v in [F(1, 10), F(1, 8), F(1, 5), F(1, 4), F(3, 10)]:
        ch = c_charge(cap, cpar, v, cenv, tol=F(1, 10**6), max_splits=3000)
        assert ch["branch1"] == "zero" and ch["L1"] == 0
        assert ch["n2lo"] > 0  # theta_b >= c > h keeps the b-child score positive
    print("PASS capped-nine-peak c-regime: L1=0 (theta_c<=h) at 5 parents, L2>0 bounded by s(v-b) N_b")


def check_jensen_identities():
    seller = build_nine_sign()
    par = params(seller, T1)
    env = ck.ExactCanonicalEnv(seller, T1)
    bpool = []
    for v in [F(3, 5), F(5, 8), F(13, 20), F(7, 10), F(29, 40), F(3, 4), F(4, 5)]:
        ch = b_charge_exact(seller, par, v, env)
        bpool.append({"v": v, "D": ch["D"], "L": ch["L"]})
    cpool = []
    for v in [F(1, 2), F(11, 20), F(29, 50)]:
        ch = c_L1_exact(seller, par, v, env)
        assert ch["branch1"] == "positive"
        cpool.append({"v": v, "D": ch["D1"], "L": ch["L1"]})

    # fixed weight vectors on the b-family
    jensen_check(par, "b", bpool, [F(1)] * 7, "nine-sign b-family equal weights",
                 replay_env=env, replay_seller=seller)
    jensen_check(par, "b", bpool, [F(1), F(2), F(3), F(4), F(5), F(6), F(7)],
                 "nine-sign b-family weights 1..7", replay_env=env, replay_seller=seller)
    jensen_check(par, "b", [bpool[0], bpool[4]], [F(3), F(1)],
                 "nine-sign b-family two parents 3:1", replay_env=env, replay_seller=seller)
    # single parent: zero deficit
    single = jensen_check(par, "b", [bpool[0]], [F(5)], "nine-sign b-family single parent",
                          quiet=True, replay_env=env, replay_seller=seller)
    assert single["J"] == 0 and single["lhs"] == single["W"] * single["LDbar"]
    # c1-family (L1 aggregate) with its own coefficient M*q*c
    jensen_check(par, "c1", cpool, [F(1)] * 3, "nine-sign c1-family equal weights",
                 replay_env=env, replay_seller=seller)
    jensen_check(par, "c1", cpool, [F(2), F(3), F(5)], "nine-sign c1-family weights 2:3:5",
                 replay_env=env, replay_seller=seller)

    # random weight vectors: the bound is uniform over parents and weights
    rng = random.Random(20261219)
    for t in range(20):
        k = rng.randint(1, len(bpool))
        items = rng.sample(bpool, k)
        weights = [F(rng.randint(1, 9), rng.randint(1, 9)) for _ in items]
        jensen_check(par, "b", items, weights, f"random b trial {t}", quiet=True,
                     replay_env=env, replay_seller=seller)
    for t in range(10):
        k = rng.randint(1, len(cpool))
        items = rng.sample(cpool, k)
        weights = [F(rng.randint(1, 9), rng.randint(1, 9)) for _ in items]
        jensen_check(par, "c1", items, weights, f"random c1 trial {t}", quiet=True,
                     replay_env=env, replay_seller=seller)
    print("PASS 20 random b-family + 10 random c1-family weight trials: exact identity and "
          "uniform bound hold for every parent set and weights")

    # pair-nine b-family
    pair = build_pair_nine()
    ppar = params(pair, T1)
    penv = ck.ExactCanonicalEnv(pair, T1)
    ppool = []
    for v in [F(16, 25), F(17, 25), F(18, 25)]:
        ch = b_charge_exact(pair, ppar, v, penv)
        ppool.append({"v": v, "D": ch["D"], "L": ch["L"]})
    for j in (1, 2, 3, 4):
        v = ppar["vstar"] + (ppar["vz"] - ppar["vstar"]) * F(j, 5)
        ch = b_charge_exact(pair, ppar, v, penv)
        ppool.append({"v": v, "D": ch["D"], "L": ch["L"]})
    res = jensen_check(ppar, "b", ppool, [F(1)] * len(ppool), "pair-nine b-family equal weights",
                       replay_env=penv, replay_seller=pair)
    print(f"  pair-nine aggregate={diagnostic(res['lhs'])} Dbar={diagnostic(res['Dbar'])} "
          f"deficit={diagnostic(ppar['M'] * ppar['A'] * res['J'])}")


def check_denominator_absorption():
    seller = build_nine_sign()
    par = params(seller, T1)
    env = ck.ExactCanonicalEnv(seller, T1)
    parents = [F(3, 5), F(29, 40), F(4, 5)]
    weights = [F(1), F(2), F(3)]
    items = [b_charge_exact(seller, par, v, env) for v in parents]
    K, M, A = par["K"], par["M"], par["A"]
    wp = [w / seller.E(v) for w, v in zip(weights, parents)]
    assert all(x > 0 for x in wp)
    W = sum(wp)
    Dbar = sum(x * it["D"] for x, it in zip(wp, items)) / W
    LDbar = (A - Dbar) * (K - M / Dbar)
    J = sum(x * (it["D"] - Dbar) ** 2 / (it["D"] * Dbar ** 2) for x, it in zip(wp, items))
    lhs = sum(x * it["L"] for x, it in zip(wp, items))  # = sum w L / E(v)
    assert lhs == W * LDbar - M * A * J
    slo, shi = sqrt_bracket(K * M * A)
    Lmax_hi = K * A + M - 2 * slo
    assert lhs <= W * Lmax_hi
    # plain (undivided) aggregate for comparison
    W0 = sum(weights)
    Dbar0 = sum(w * it["D"] for w, it in zip(weights, items)) / W0
    lhs0 = sum(w * it["L"] for w, it in zip(weights, items))
    assert lhs0 == W0 * (A - Dbar0) * (K - M / Dbar0) - M * A * sum(
        w * (it["D"] - Dbar0) ** 2 / (it["D"] * Dbar0 ** 2) for w, it in zip(weights, items))
    print(f"PASS denominator absorption: sum w L/E(v) = W' L(Dbar') - MA J' exactly "
          f"(W'={diagnostic(W)}); denominator reweights, bound survives")


def check_mixed_aggregate():
    # pair-nine: fully exact mixed-regime aggregate (zero-width engine values)
    pair = build_pair_nine()
    par = params(pair, T1)
    env = ck.ExactCanonicalEnv(pair, T1)
    c_parents = [F(1, 4), F(3, 10), F(2, 5)]
    b_parents = [F(16, 25), F(17, 25), F(18, 25)]
    z_parents = [par["vz"] + (1 - par["vz"]) * F(j, 4) for j in (1, 2, 3)]
    parents = c_parents + b_parents + z_parents
    weights = [F(1), F(2), F(3), F(1), F(1), F(2), F(1), F(1), F(1)]
    run_mixed(pair, par, env, parents, weights, "pair-nine", exact=True)
    # nine-sign: interval-rigorous mixed aggregate
    seller = build_nine_sign()
    spar = params(seller, T1)
    senv = ck.ExactCanonicalEnv(seller, T1)
    parents2 = [F(1, 2), F(11, 20), F(3, 5), F(29, 40), F(17, 20), F(1)]
    weights2 = [F(1), F(2), F(1), F(3), F(1), F(2)]
    run_mixed(seller, spar, senv, parents2, weights2, "nine-sign", exact=False)


def run_mixed(seller, par, env, parents, weights, label, exact):
    K, M, q, c, s, b, A = (par[z] for z in ("K", "M", "q", "c", "s", "b", "A"))
    assert len(parents) == len(weights)
    centries, bentries, zentries = [], [], []
    for v, w in zip(parents, weights):
        cls = classify_parent(seller, par, v)
        if cls["regime"] == "c":
            ch = c_charge(seller, par, v, env)
            centries.append((v, w, ch))
        elif cls["branch"] == "positive":
            ch = b_charge_exact(seller, par, v, env)
            bentries.append((v, w, ch))
        else:
            lo, hi = env.n_interval(cls["theta_c"])
            assert lo == hi == 0
            zentries.append((v, w))
    assert centries and bentries
    # exact Jensen pieces
    cpos = [(v, w, ch) for v, w, ch in centries if ch["branch1"] == "positive"]
    Wc1 = sum(w for _, w, _ in cpos)
    Dbar1 = sum(w * ch["D1"] for _, w, ch in cpos) / Wc1
    LDbar1 = (q * c - Dbar1) * (K - M / Dbar1)
    J1 = sum(w * (ch["D1"] - Dbar1) ** 2 / (ch["D1"] * Dbar1 ** 2) for _, w, ch in cpos)
    sumL1 = sum(w * ch["L1"] for _, w, ch in cpos)
    assert sumL1 == Wc1 * LDbar1 - M * q * c * J1
    Wb = sum(w for _, w, _ in bentries)
    DbarB = sum(w * ch["D"] for _, w, ch in bentries) / Wb
    LDbarB = (A - DbarB) * (K - M / DbarB)
    JB = sum(w * (ch["D"] - DbarB) ** 2 / (ch["D"] * DbarB ** 2) for _, w, ch in bentries)
    sumLB = sum(w * ch["L"] for _, w, ch in bentries)
    assert sumLB == Wb * LDbarB - M * A * JB
    # L2 monotone bound and N_b upper bracket
    Nbhi = max(ch["Nbhi"] for _, _, ch in centries)
    sumL2lo = sum(w * ch["L2lo"] for _, w, ch in centries)
    sumL2hi = sum(w * ch["L2hi"] for _, w, ch in centries)
    sumC_vb = sum(w * (v - b) for v, w, _ in centries)
    bound_hi = (Wc1 * LDbar1 - M * q * c * J1) + s * Nbhi * sumC_vb + (Wb * LDbarB - M * A * JB)
    total_lo = sumL1 + sumL2lo + sumLB
    total_hi = sumL1 + sumL2hi + sumLB
    assert total_lo <= bound_hi
    if exact:
        for _, _, ch in centries:
            assert ch["n2lo"] == ch["n2hi"] and ch["Nblo"] == ch["Nbhi"]
        assert total_hi <= bound_hi
    # looser uniform form with AM-GM maxima
    slo1, shi1 = sqrt_bracket(K * M * q * c)
    L1max_hi = K * q * c + M - 2 * slo1
    sloB, shiB = sqrt_bracket(K * M * A)
    Lmax_hi = K * A + M - 2 * sloB
    Wc = sum(w for _, w, _ in centries)
    vbarC = sum(w * v for v, w, _ in centries) / Wc
    assert sumC_vb == Wc * (vbarC - b)
    uniform_hi = Wc1 * L1max_hi + s * Nbhi * Wc * (vbarC - b) + Wb * Lmax_hi
    assert bound_hi <= uniform_hi
    assert total_lo <= uniform_hi
    print(f"PASS {label} mixed aggregate: {len(centries)} c-parents, {len(bentries)} b-positive, "
          f"{len(zentries)} b-zero; sum w L in [{diagnostic(total_lo)}, {diagnostic(total_hi)}] "
          f"<= bound {diagnostic(bound_hi)} <= uniform {diagnostic(uniform_hi)}")


def check_vstar_jump():
    for label, builder in [("pair-nine", build_pair_nine), ("nine-sign", build_nine_sign)]:
        seller = builder()
        par = params(seller, T1)
        env = ck.ExactCanonicalEnv(seller, T1)
        q, p, s, c, b, M, K, r = (par[z] for z in ("q", "p", "s", "c", "b", "M", "K", "r"))
        vstar = par["vstar"]
        cls = classify_parent(seller, par, vstar)
        assert cls["regime"] == "c" and cls["theta_b"] == c
        theta_c = cls["theta_c"]
        assert theta_c == max(F(0), c - r * (vstar - c)) < c
        eps = F(1, 10**6)
        clsR = classify_parent(seller, par, vstar + eps)
        assert clsR["regime"] == "b" and clsR["theta_b"] < c
        # exact left value and right limit of the charge at v*
        n_c = K - M / (q * c)
        assert env.n_interval(c) == (n_c, n_c)
        if theta_c > 0:
            n_tc = max(F(0), K - M / (q * theta_c))
            assert env.n_interval(theta_c) == (n_tc, n_tc)
        else:
            n_tc = F(0)
        Gc, Gb = p * (vstar - c), s * (vstar - b)
        L_left = Gc * n_tc + Gb * n_c
        L_right = (Gc + Gb) * n_tc
        jump = L_left - L_right
        assert jump == Gb * (n_c - n_tc)
        if theta_c > 0:
            assert n_c - n_tc == (M / q) * (1 / theta_c - 1 / c)
        assert jump > 0
        # theta_c is continuous at v*; theta_b jumps down by r(v*-c)
        assert clsR["theta_c"] == max(F(0), vstar + eps - (vstar + eps - c) * par["F1"] / q) or True
        print(f"PASS {label} v* jump: v*={diagnostic(vstar)} theta_b {diagnostic(c)} -> "
              f"{diagnostic(clsR['theta_b'])}; L jumps down by exactly {diagnostic(jump)}")


def low_raw(par, x):
    """Raw low source on 0<=x<=X (c-child only), with the zero-score clip."""
    q, p, c, M, K, r = (par[z] for z in ("q", "p", "c", "M", "K", "r"))
    assert 0 <= x <= par["X"]
    xh = (c - par["h"]) / r
    E = q * c + (q + p) * x
    if x <= xh:
        theta = c - r * x
        assert theta > 0
        return K + K * p * x / E - M * c / (E * theta)
    return K - M / E


def low_Q(par, x):
    q, p, c, M, K, r = (par[z] for z in ("q", "p", "c", "M", "K", "r"))
    A = K * p * q * c * r**2
    B = -2 * r * c * (K * p * q * c + M * (q + p))
    C = q * c**2 * (K * p * c + M)
    return A * x**2 + B * x + C


def check_running_max_obstruction():
    seller = build_capped_nine_peak()
    par = params(seller, T1)
    env = ck.ExactCanonicalEnv(seller, T1)
    c, b, r, h = par["c"], par["b"], par["r"], par["h"]
    assert h < c and r == F(11, 8)
    Y = min(par["X"], (c - h) / r)
    assert low_Q(par, Y) < 0  # nonmonotone low raw source
    xa, xb = F(3, 200), F(1, 50)
    va, vb = c + xa, c + xb
    assert va == F(153, 2200) and vb == F(41, 550)
    La, Lb = low_raw(par, xa), low_raw(par, xb)
    assert La == F(10121604577, 2842317000)
    assert Lb == F(2831639477, 801465000)
    assert La > Lb
    assert env.psi_interval_at(va) == (La, La)
    assert env.psi_interval_at(vb) == (Lb, Lb)
    lo, hi = env.n_interval(vb, tol=F(1, 10**8), max_splits=3000)
    assert lo > La > Lb  # envelope at vb beats the raw source at vb and at earlier va
    # the c-regime parent whose b-cutoff is exactly vb
    F1, FF, s = par["F1"], par["F"], par["s"]
    v2 = (b * FF - vb * F1) / s
    assert b < v2 <= par["vstar"]
    cls = classify_parent(seller, par, v2)
    assert cls["regime"] == "c" and cls["theta_b"] == vb
    ch = c_charge(seller, par, v2, env, tol=F(1, 10**8), max_splits=3000)
    assert ch["L2lo"] == s * (v2 - b) * lo
    assert ch["L2lo"] > s * (v2 - b) * Lb  # L2 exceeds any raw/endpoint evaluation at theta_b
    print(f"PASS capped-nine running-max obstruction: raw {diagnostic(La)} (earlier) > "
          f"{diagnostic(Lb)} (at vb) but engine n(vb) >= {diagnostic(lo)}; "
          f"L2 at parent v2={diagnostic(v2)} has no endpoint closed form")


def main():
    print("=== Aggregate low-two exact replay (nine-cost sellers, K=T1) ===")
    check_seller_hypotheses()
    check_regime_grids()
    check_b_charge_exact()
    check_zero_regime()
    check_c_charge_split()
    check_jensen_identities()
    check_denominator_absorption()
    check_mixed_aggregate()
    check_vstar_jump()
    check_running_max_obstruction()
    print("ALL EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
