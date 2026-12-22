#!/usr/bin/env python3
"""Exact replay for the two-inactive-cost low-prefix envelope.

Run from this directory with assertions enabled:
    python3 -B verify_low_two_envelope.py

All proof assertions use Fraction or integer-square-root enclosures. Floats
are used only in diagnostic printouts. The canonical engine is imported
read-only. No git operations or delegated workers are used.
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


def build_simple_peak():
    """Rational interior peak at K=60; not claimed to be attaining."""
    return ck.ExactSeller.from_cf(
        [F(0), F(1, 4), F(1, 2), F(3, 4)],
        [F(1, 8), F(1, 8), F(1, 2), F(1, 4)],
    )


def build_capped_nine_peak():
    """Two inactive/six live at K=T1, with a nonmonotone low raw source."""
    d, live_mass = F(1, 9), F(1, 40000)
    costs = [F(0), F(3, 55), F(1, 11)] + [
        d + F(j, 10000) for j in [-3, -2, -1, 1, 2, 3]
    ]
    masses = [F(4, 11), F(1, 2), F(59989, 440000)] + [live_mass / 6] * 6
    seller = ck.ExactSeller.from_cf(costs, masses)
    assert seller.M == F(864011, 21780000)
    return seller


def build_sign_seller():
    """One seller with opposite tangent signs at two strict-regime parents."""
    return ck.ExactSeller.from_cf(
        [F(0), F(1, 3), F(9, 20), F(2, 3)],
        [F(1, 2), F(1, 1000), F(449, 1000), F(1, 20)],
    )


def params(seller, K):
    q, p, s = seller.f[:3]
    c, b = seller.c[1:3]
    M = seller.M
    F1, FF = seller.F[1], seller.F[2]
    r = p / q
    h = M / (q * K)
    W = p * c + s * b
    Hmass = FF - q
    return {
        "q": q, "p": p, "s": s, "c": c, "b": b, "M": M, "K": K,
        "F1": F1, "F": FF, "r": r, "h": h, "W": W, "Hmass": Hmass,
        "X": b - c, "A": b * FF - W,
    }


def quadratic(par):
    q, p, c, M, K, r = (par[z] for z in ("q", "p", "c", "M", "K", "r"))
    A = K * p * q * c * r**2
    B = -2 * r * c * (K * p * q * c + M * (q + p))
    C = q * c**2 * (K * p * c + M)
    return A, B, C


def Q(par, x):
    A, B, C = quadratic(par)
    return A * x**2 + B * x + C


def E_low(par, x):
    return par["q"] * par["c"] + (par["q"] + par["p"]) * x


def psi(par, x):
    """Algebraic positive-child source; requires theta=c-r*x>0."""
    q, p, c, M, K, r = (par[z] for z in ("q", "p", "c", "M", "K", "r"))
    theta = c - r * x
    assert theta > 0
    E = E_low(par, x)
    return K + K * p * x / E - M * c / (E * theta)


def raw_low(par, x):
    """Actual raw source on 0<=x<=b-c, including the zero-score child clip."""
    assert 0 <= x <= par["X"]
    xh = (par["c"] - par["h"]) / par["r"]
    if x <= xh:
        return psi(par, x)
    return par["K"] - par["M"] / E_low(par, x)


def root_brackets(par):
    """Exact rational enclosures for the two roots and their ordering."""
    q, p, c, M, K, r = (par[z] for z in ("q", "p", "c", "M", "K", "r"))
    A, B, C = quadratic(par)
    H = K * p * c
    discriminant_identity = 4 * q**2 * r**2 * c**2 * M * (
        H * (1 + 2 * r) + M * (1 + r) ** 2
    )
    assert B * B - 4 * A * C == discriminant_identity > 0
    rho = M / H
    delta = rho * (1 + 2 * r) + rho**2 * (1 + r) ** 2
    base = 1 + rho * (1 + r)
    assert base * base - delta == 1 + rho
    assert delta - rho**2 * (1 + r) ** 2 == rho * (1 + 2 * r)
    lo, hi = sqrt_bracket(delta)
    factor = c / r
    xmin_lo, xmin_hi = factor * (base - hi), factor * (base - lo)
    xmax_lo, xmax_hi = factor * (base + lo), factor * (base + hi)
    x0 = c / r
    assert 0 < xmin_lo <= xmin_hi < x0 < xmax_lo <= xmax_hi
    # Sign checks independently pin each root to its enclosure.
    assert Q(par, xmin_lo) >= 0 and Q(par, xmin_hi) <= 0
    assert Q(par, xmax_lo) <= 0 and Q(par, xmax_hi) >= 0
    return (xmin_lo, xmin_hi), (xmax_lo, xmax_hi), delta


def dual_add(z, w):
    return z[0] + w[0], z[1] + w[1]


def dual_mul(z, w):
    return z[0] * w[0], z[1] * w[0] + z[0] * w[1]


def dual_div(z, w):
    return z[0] / w[0], (z[1] * w[0] - z[0] * w[1]) / w[0] ** 2


def dual_psi(par, x):
    q, p, c, M, K, r = (par[z] for z in ("q", "p", "c", "M", "K", "r"))
    xd = (x, F(1))
    theta = dual_add((c, F(0)), dual_mul((-r, F(0)), xd))
    E = dual_add((q * c, F(0)), dual_mul((q + p, F(0)), xd))
    term1 = dual_div(dual_mul((K * p, F(0)), xd), E)
    term2 = dual_div((M * c, F(0)), dual_mul(E, theta))
    return dual_add((K, F(0)), dual_add(term1, (-term2[0], -term2[1])))


def check_derivative_algebra():
    rng = random.Random(20261219)
    checked = 0
    for _ in range(60):
        q = F(rng.randint(1, 20), 20)
        p = F(rng.randint(1, 20), 20)
        c = F(rng.randint(1, 12), 20)
        K = F(rng.randint(1, 16), 2)
        # h=c/4 gives a nonempty positive-child interval in every case.
        M = q * K * c / 4
        par = {"q": q, "p": p, "c": c, "M": M, "K": K, "r": p / q,
               "h": M / (q * K), "X": c, "b": 2 * c}
        xh = (c - par["h"]) / par["r"]
        x = xh * F(rng.randint(1, 9), 10)
        value, derivative = dual_psi(par, x)
        theta = c - par["r"] * x
        E = E_low(par, x)
        assert value == psi(par, x)
        assert derivative == Q(par, x) / (E**2 * theta**2)
        assert psi(par, xh) == K - M / E_low(par, xh)
        root_brackets(par)
        checked += 1
    print(f"PASS derivative, discriminant, root ordering, and kink continuity: {checked} exact cases")


def check_simple_peak():
    seller = build_simple_peak()
    K = F(60)
    par = params(seller, K)
    assert par["h"] == F(1, 16) < par["c"]
    assert par["r"] == 1 and par["M"] / (K * par["p"] * par["c"]) == F(1, 4)
    (xmin_lo, xmin_hi), _, delta = root_brackets(par)
    assert delta == 1 and xmin_lo <= F(1, 8) <= xmin_hi
    xs = [F(0), F(1, 8), F(3, 16), F(1, 4)]
    expected = [F(45), F(60), F(54), F(55)]
    assert [raw_low(par, x) for x in xs] == expected
    assert Q(par, F(3, 16)) < 0
    env = ck.ExactCanonicalEnv(seller, K)
    for x, value in zip(xs, expected):
        lo, hi = env.psi_interval_at(par["c"] + x)
        assert lo == hi == value
    for x in xs[1:]:
        lo, hi = env.n_interval(par["c"] + x, tol=F(1, 10**10), max_splits=5000)
        assert lo <= 60 <= hi and hi - lo < F(1, 10**5)
    lo, hi = env.n_interval(par["b"], tol=F(1, 10**10), max_splits=5000)
    assert lo == 60 and hi >= 60 and raw_low(par, par["X"]) == 55 < lo
    root_theta = seller.theta_at(F(1))
    assert [row[0] for row in root_theta[:2]] == [F(0), F(0)]
    live_lo, _ = env.n_interval(root_theta[2][0])
    assert live_lo > 0
    assert (1 - par["b"]) * par["F"] >= (1 - seller.c[3]) * seller.F[3]
    print("PASS simple exact interior peak: raw 45,60,54,55 but n(b)=60 at K=60")


def check_capped_nine_peak():
    seller = build_capped_nine_peak()
    par = params(seller, T1)
    assert seller.k == 9 and par["h"] < par["c"]
    assert par["r"] == F(11, 8)
    assert par["h"] == F(4320055, 177465816)
    Y = min(par["X"], (par["c"] - par["h"]) / par["r"])
    assert Y == F(26799493, 1220077485) and Q(par, Y) < 0
    xa, xb = F(3, 200), F(1, 50)
    assert Q(par, xa) > 0 and Q(par, xb) < 0 and xb < Y
    (root_lo, root_hi), _, _ = root_brackets(par)
    assert xa < root_lo <= root_hi < xb
    va, vb = par["c"] + xa, par["c"] + xb
    assert va == F(153, 2200) and vb == F(41, 550)
    La, Lb = raw_low(par, xa), raw_low(par, xb)
    assert La == F(10121604577, 2842317000)
    assert Lb == F(2831639477, 801465000)
    assert La > Lb  # an earlier feasible argument beats the later raw source
    env = ck.ExactCanonicalEnv(seller, T1)
    assert env.psi_interval_at(va) == (La, La)
    assert env.psi_interval_at(vb) == (Lb, Lb)
    lo, hi = env.n_interval(vb, tol=F(1, 10**8), max_splits=3000)
    assert lo > La > Lb and hi >= lo and hi - lo < F(1, 10**6)
    # At b the zero-child branch, not the algebraic psi branch, applies.
    theta_b = par["c"] - par["r"] * par["X"]
    assert 0 < theta_b < par["h"]
    raw_b = raw_low(par, par["X"])
    assert raw_b == F(103432459, 27900000)
    assert env.psi_interval_at(par["b"]) == (raw_b, raw_b)
    # Exact activity and high contact for all six live ranks.
    root_theta = seller.theta_at(F(1))
    assert [row[0] for row in root_theta[:2]] == [F(0), F(0)]
    Ab = (1 - par["b"]) * par["F"]
    assert Ab == F(39999, 44000)
    for i in range(3, 9):
        assert Ab >= (1 - seller.c[i]) * seller.F[i]
    for row in root_theta[2:]:
        nlo, nhi = env.n_interval(row[0], tol=F(1, 10**7), max_splits=1000)
        assert nlo == nhi > 0
    print("PASS capped k=9 two-inactive/six-live nonmonotone raw source at K=T1")
    print("  earlier raw", diagnostic(La), "> later raw", diagnostic(Lb),
          "; engine n(lower) at later point", diagnostic(lo))


def check_pair_nine_monotone():
    seller = build_pair_nine()
    par = params(seller, T1)
    Y = min(par["X"], (par["c"] - par["h"]) / par["r"])
    assert Y == par["X"] == F(1, 10) and Q(par, Y) > 0
    env = ck.ExactCanonicalEnv(seller, T1)
    previous = None
    for j in range(11):
        x = F(j, 100)
        value = raw_low(par, x)
        if previous is not None:
            assert value >= previous
        previous = value
        lo, hi = env.n_interval(par["c"] + x, tol=F(1, 10**10), max_splits=2000)
        assert lo == hi == value
    print("PASS pair-nine low raw source is monotone on [c,b]; Q(Y)>0")


def low_cutoffs(seller, v, K):
    """Independent two-low-rank cutoffs under the high-contact hypothesis."""
    par = params(seller, K)
    q, p, c, b, F1, FF, r = (par[z] for z in ("q", "p", "c", "b", "F1", "F", "r"))
    assert b < v <= 1
    Ac, Ab = (v - c) * F1, (v - b) * FF
    for i in range(3, seller.k):
        if seller.c[i] < v:
            root_gap = (1 - b) * FF - (1 - seller.c[i]) * seller.F[i]
            assert root_gap >= 0
            assert Ab - (v - seller.c[i]) * seller.F[i] == root_gap + (1 - v) * (seller.F[i] - FF) >= 0
    if Ac >= Ab:
        regime = "c"
        theta1 = max(F(0), c - r * (v - c))
        theta2 = v - Ab / F1
        assert c <= theta2 <= b
    else:
        regime = "b"
        theta1 = theta2 = max(F(0), v - Ab / q)
    actual = seller.theta_at(v)
    assert len(actual) >= 2
    assert actual[0][0] == theta1 and actual[1][0] == theta2, (v, actual[:2], theta1, theta2)
    return regime, theta1, theta2, Ac, Ab


def check_cutoff_regimes():
    seller = build_pair_nine()
    par = params(seller, T1)
    b, c, F1, FF, s = (par[z] for z in ("b", "c", "F1", "F", "s"))
    vstar = (b * FF - c * F1) / s
    assert (vstar - b) * FF == (vstar - c) * F1
    for j in range(1, 21):
        v = b + (1 - b) * F(j, 20)
        low_cutoffs(seller, v, T1)
    regime, theta1, theta2, _, _ = low_cutoffs(seller, vstar, T1)
    assert regime == "c" and theta2 == c
    regime_right, theta1_right, theta2_right, _, _ = low_cutoffs(
        seller, vstar + F(1, 10**6), T1
    )
    assert regime_right == "b" and theta2_right < c == theta2
    # theta1 is continuous at the crossing; theta2 can jump down.
    at_tie_theta1 = vstar - (vstar - c) * F1 / par["q"]
    assert theta1 == max(F(0), at_tie_theta1)
    print("PASS low cutoffs on 21 pair-nine parents and the qualifier-tie jump at v*="
          + diagnostic(vstar))


def assert_charge_bound(L, K, M, A, D):
    """Prove L=(A-D)(K-M/D)<=(sqrt(KA)-sqrt(M))^2 exactly."""
    assert A > D > 0 and L == (A - D) * (K - M / D)
    T = K * D + M * A / D
    assert T > 0 and T**2 >= 4 * K * M * A
    assert L == K * A + M - T
    lo, hi = sqrt_bracket(K * M * A)
    bound_lo, bound_hi = K * A + M - 2 * hi, K * A + M - 2 * lo
    assert 0 <= bound_lo <= bound_hi and L <= bound_hi
    return bound_lo, bound_hi


def b_regime_charge(seller, v, K):
    par = params(seller, K)
    regime, theta1, theta2, Ac, Ab = low_cutoffs(seller, v, K)
    assert regime == "b" and Ab > Ac and theta1 == theta2
    theta = theta1
    q, p, s, c, b, M, FF = (par[z] for z in ("q", "p", "s", "c", "b", "M", "F"))
    h = par["h"]
    assert h < theta < c
    D = q * theta
    G = p * (v - c) + s * (v - b)
    A = par["A"]
    assert D == b * FF - par["Hmass"] * v
    assert G == A - D > 0 and D > M / K
    L = G * (K - M / D)
    env = ck.ExactCanonicalEnv(seller, K)
    nlo, nhi = env.n_interval(theta)
    assert nlo == nhi == K - M / D
    assert G * nlo == L
    bound = assert_charge_bound(L, K, M, A, D)
    return L, D, A, theta, bound


def c_regime_charge_bound(seller, v, K):
    par = params(seller, K)
    regime, theta1, theta2, Ac, Ab = low_cutoffs(seller, v, K)
    assert regime == "c" and Ac >= Ab and par["h"] < theta1 <= par["c"]
    q, p, s, c, b, M = (par[z] for z in ("q", "p", "s", "c", "b", "M"))
    D1 = q * theta1
    G1 = p * (v - c)
    assert D1 == q * c - G1 and G1 == q * c - D1 > 0
    L1 = G1 * (K - M / D1)
    assert_charge_bound(L1, K, M, q * c, D1)
    env = ck.ExactCanonicalEnv(seller, K)
    n1lo, n1hi = env.n_interval(theta1)
    n2lo, n2hi = env.n_interval(theta2)
    Nblo, Nbhi = env.n_interval(b)
    assert n1lo == n1hi == K - M / D1
    assert n2lo == n2hi and Nblo == Nbhi
    L2 = s * (v - b) * n2lo
    assert L2 <= s * (v - b) * Nblo
    actual = G1 * n1lo + L2
    assert actual == L1 + L2
    return actual, L1, L2, Nblo


def check_charge_identities_and_bounds():
    pair = build_pair_nine()
    for v in [F(16, 25), F(17, 25), F(18, 25)]:
        L, D, A, theta, _ = b_regime_charge(pair, v, T1)
        assert D**2 < pair.M * A / T1 and L > 0
    v = F(2, 5)
    actual, L1, L2, Nb = c_regime_charge_bound(pair, v, T1)
    assert actual > 0 and L1 > 0 and L2 > 0 and Nb > 0
    print("PASS pair-nine b-regime charge identities/AM-GM and c-regime low-only bound")

    seller = build_sign_seller()
    # Root activity and high contact are exact at the cap.
    par = params(seller, T1)
    root_theta = seller.theta_at(F(1))
    assert [row[0] for row in root_theta[:2]] == [F(0), F(0)]
    assert (1 - par["b"]) * par["F"] == F(209, 400) >= F(1, 3)
    env = ck.ExactCanonicalEnv(seller, T1)
    live_lo, _ = env.n_interval(root_theta[2][0], tol=F(1, 10**8), max_splits=2000)
    assert live_lo > 0
    results = {}
    for v in [F(3, 5), F(29, 40)]:
        results[v] = b_regime_charge(seller, v, T1)
    Lneg, Dneg, A, _, _ = results[F(3, 5)]
    Lpos, Dpos, A2, _, _ = results[F(29, 40)]
    assert A == A2 == F(13507, 60000)
    assert Lneg == F(114434975429, 567000000000)
    assert Lpos == F(24306113531, 91125000000)
    assert Dneg**2 - seller.M * A / T1 == F(4183521613, 322665120000) > 0
    assert Dpos**2 - seller.M * A / T1 == F(-2051073503, 1290660480000) < 0
    print("PASS same capped seller has positive L and opposite tangent-sign thresholds at two parents")


def perturb_addendum(seller, eps):
    """(dq,dp,ds)=(b-c,-b,c), live suffix fixed; exact mass/mean preservation."""
    c = list(seller.c)
    f = list(seller.f)
    bminus_c = c[2] - c[1]
    fp = f[:]
    fp[0] += bminus_c * eps
    fp[1] -= c[2] * eps
    fp[2] += c[1] * eps
    perturbed = ck.ExactSeller.from_cf(c, fp)
    assert perturbed.M == seller.M
    assert perturbed.F[2] == seller.F[2]
    assert sum(fp[3:]) == sum(f[3:])
    return perturbed


def check_tangent_finite_differences():
    seller = build_sign_seller()
    par = params(seller, T1)
    X = par["X"]
    assert X == F(7, 60)
    expected_derivatives = {
        F(3, 5): F(-4183521613, 25515000000),
        F(29, 40): F(416367921109, 7085880000000),
    }
    for v in [F(3, 5), F(29, 40)]:
        L0, D, A, theta, _ = b_regime_charge(seller, v, T1)
        derivative = X * v * (-T1 + seller.M * A / D**2)
        assert derivative == expected_derivatives[v]
        assert (derivative < 0) == (v == F(3, 5))
        for eps in [F(1, 10**4), F(-1, 10**4), F(1, 10**6), F(-1, 10**6)]:
            perturbed = perturb_addendum(seller, eps)
            L1, D1, A1, theta1, _ = b_regime_charge(perturbed, v, T1)
            assert A1 == A and D1 == D + X * v * eps
            finite_difference = (L1 - L0) / eps
            expected = X * v * (-T1 + seller.M * A / (D * (D + X * v * eps)))
            assert finite_difference == expected
        print("  tangent v=" + str(v) + " derivative=" + diagnostic(derivative)
              + "; four exact two-sided finite replays passed")
    print("PASS exact signed mean-preserving tangent finite differences; no universal sign")


def main():
    print("=== Low two-envelope exact replay ===")
    check_derivative_algebra()
    check_simple_peak()
    check_capped_nine_peak()
    check_pair_nine_monotone()
    check_cutoff_regimes()
    check_charge_identities_and_bounds()
    check_tangent_finite_differences()
    print("ALL EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
