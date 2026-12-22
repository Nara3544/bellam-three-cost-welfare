#!/usr/bin/env python3
"""Exact k=9, two-inactive/six-live transfer checks.

Run with assertions enabled and without bytecode:
    python3 -B verify_pair_nine.py

All proof assertions use Fraction or integer square roots. Floating point is
used only in diagnostic printouts. The canonical activity replay imports the
repository's read-only exact engine in unified-k/breaker/canonical_k.py.
"""
from fractions import Fraction as F
from hashlib import sha256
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
G8 = F(204903, 250000)
U9 = F(817566823906909671, 10**18)
ETA = {1: F(1, 4), 2: F(8, 27)}
DELTA = T0 - T1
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


def uniform_slack_bounds(q):
    """Enclose Delta-T1*(1-sqrt(q))^2 using its increasing sqrt form."""
    lo, hi = sqrt_bracket(q)
    base = DELTA - T1 * (1 + q)
    return base + 2 * T1 * lo, base + 2 * T1 * hi


def main():
    # Pinned cap chain and the failed k=9, j1=2, j0=1 scalar tests.
    assert U9 < T1 / (1 + T1) < G8
    assert DELTA == F(777, 12500)
    assert E1 == F(38387, 200000) and E1 > 0
    assert E2 == F(7895411703, 10000000000) and E2 > DELTA
    assert not (E1 >= 0 and E2 <= DELTA) and not (E1 < 0)
    print("PASS cap chain and failed m=6 scalar tests")
    print("  Delta =", DELTA, "e1 =", E1, "e2 =", E2)

    # Exact rearrangement of each new-minus-old bracket.  Since e2>0,
    # bracket<=0 iff rho<=Lambda.  The simpler rho<=Delta/e2 test is sufficient.
    uniform_rho_cap = DELTA / E2
    assert uniform_rho_cap == F(207200000, 2631803901)
    print("PASS restricted sign criterion; uniform rho cap =", uniform_rho_cap,
          "diagnostic", diagnostic(uniform_rho_cap))

    # Uniform PAIR_TRANSFER slack at the hypothetical k=9 caps.  With
    # x=Q+u, uv/(Q+u)=1+Q-x-Q/x <= (1-sqrt(Q))^2.  Thus the uniform lower
    # bound is Delta-T1*(1-sqrt(Q))^2.  Q_star is where that bound vanishes.
    r = DELTA / T1
    assert r == F(1036, 74691)
    rlo, rhi = sqrt_bracket(r)
    assert 0 < rlo <= rhi < 1
    qstar_lo, qstar_hi = (1 - rhi) ** 2, (1 - rlo) ** 2
    assert F(49, 64) < qstar_lo <= qstar_hi < F(4, 5)
    slack34_lo, slack34_hi = uniform_slack_bounds(F(3, 4))
    slack45_lo, slack45_hi = uniform_slack_bounds(F(4, 5))
    assert slack34_hi < 0 < slack45_lo <= slack45_hi
    print("PASS uniform pair-slack threshold")
    print("  Q_star in [", qstar_lo, ",", qstar_hi, "]")
    print("  Q_star diagnostic", diagnostic((qstar_lo + qstar_hi) / 2))
    print("  slack lower/upper at Q=3/4:", slack34_lo, slack34_hi)
    print("  slack lower/upper at Q=4/5:", slack45_lo, slack45_hi)

    # A fully explicit finite seller.  q is the cumulative mass through c2;
    # Q,u,v are the zero/first/second low masses divided by q.
    Q0, u, v = F(4, 5), F(1, 100), F(19, 100)
    c1, c2 = F(1, 10), F(1, 5)
    assert Q0 + u + v == 1
    assert F(57, 100) < Q0 < F(23, 24)
    assert 1 - Q0 > F(1, 24)
    a = [F(1, 16)] * 6
    s, Y = F(1, 4), F(3, 4)
    assert s == 1 - Y
    P = [F(1)]
    for ai in a:
        P.append(P[-1] * (1 - ai))
    q = P[-1]
    assert q == F(11390625, 16777216)
    w = u * c1 + v * c2
    h = w / s
    A = 1 - h
    assert w == F(39, 1000) and h == F(39, 250) and A == F(211, 250)

    costs = [F(0), c1, c2] + [1 - P[i + 1] * Y for i in range(6)]
    masses = [Q0 * q, u * q, v * q] + [q * a[i] / P[i + 1] for i in range(6)]
    assert costs == [
        F(0), F(1, 10), F(1, 5), F(19, 64), F(349, 1024),
        F(6259, 16384), F(110269, 262144), F(1916179, 4194304),
        F(32936989, 67108864),
    ]
    assert masses == [
        F(2278125, 4194304), F(455625, 67108864), F(8656875, 67108864),
        F(759375, 16777216), F(50625, 1048576), F(3375, 65536),
        F(225, 4096), F(15, 256), F(1, 16),
    ]
    assert sum(masses) == 1 and sum(masses[:3]) == q
    seller = ck.ExactSeller.from_cf(costs, masses)
    assert seller.F[2] == q

    # Raw high profits in units of q.  The first record block is exactly
    # {1,2}; equal live profits then give six singleton live blocks.
    raw1 = (Q0 + u) * (1 - c1)
    raw2 = 1 - c2
    assert raw1 == F(729, 1000)
    assert raw2 == F(4, 5) and Y == F(3, 4)
    assert raw1 < Y < raw2
    expected_theta = [F(0), F(0)] + [1 - P[i] * Y for i in range(6)]
    actual_theta = [row[0] for row in seller.theta_at(F(1))]
    assert actual_theta == expected_theta
    assert 1 - raw2 / Q0 == 0
    print("PASS finite seller, record blocks, and adverse high thresholds")
    print("  costs =", costs)
    print("  masses =", masses)
    print("  theta(1) =", actual_theta)

    # Exact canonical activity and high-score replay at K=T1.
    env = ck.ExactCanonicalEnv(seller, T1)
    score_lo, score_hi, terms = env.score_interval(tol=TOL, max_splits=1000)
    assert score_lo == score_hi and 0 < score_lo < 1
    assert [row[0] for row in terms] == expected_theta
    assert all(lo == hi for _, lo, hi in terms)
    assert terms[0][1] == terms[1][1] == 0
    assert all(terms[i][1] > 0 for i in range(2, 8))
    for i, theta in enumerate(expected_theta):
        nlo, nhi = env.n_interval(theta, tol=TOL, max_splits=1000)
        assert nlo == nhi
        if i < 2:
            assert nlo == 0
        else:
            assert nlo > 0
    score_digest = sha256(
        f"{score_lo.numerator}/{score_lo.denominator}".encode()
    ).hexdigest()
    print("PASS canonical activity: two inactive, six live at K=T1")
    print("  exact high score is in (0,1); diagnostic", diagnostic(score_lo))
    print("  exact score SHA-256", score_digest)

    # Rebuild the general-transfer aligned coordinates independently.
    rows = []
    S = F(0)
    for i, ai in enumerate(a):
        W = ai * Y
        U = 1 - P[i] * Y
        D = 1 - Y + S - w
        G = S - Y + P[i] * Y
        rows.append((W, D, U, G))
        S += W
    assert S == F(9, 32)
    mp = 1 / q - 1 - S + w
    assert mp == F(84070787, 364500000) == seller.M / q
    assert seller.M == F(84070787, 536870912)

    def ell(T, j, U):
        return ETA[j] * T * w * (T * A * U / mp - 1)

    def majorant(T, j):
        return sum(
            q * W * (T + ((T + 1) * G - mp + ell(T, j, U)) / D)
            for W, D, U, G in rows
        )

    brackets = []
    weighted_difference = F(0)
    for i, (W, D, U, G) in enumerate(rows, 1):
        assert D > 0 and G >= 0 and U >= s and mp > 0
        assert seller.E(U) == q * D
        assert G == D - U + w
        assert A * U / mp > 1 / T1
        rho = w * A * U / (mp * D)
        Lambda = (DELTA * (1 + G / D) + E1 * w / D) / E2
        bracket = -DELTA * (1 + G / D) + E2 * rho - E1 * w / D
        assert 0 <= rho <= 1
        assert (bracket <= 0) == (rho <= Lambda)
        assert rho > uniform_rho_cap and rho > Lambda and bracket > 0
        brackets.append(bracket)
        weighted_difference += q * W * bracket
        print(f"  rank {i}: D={D}, U={U}, G={G}")
        print(f"    rho={rho} ({diagnostic(rho)})")
        print(f"    Lambda={Lambda} ({diagnostic(Lambda)})")
        print(f"    bracket={bracket} ({diagnostic(bracket)}) > 0")

    Bnew, Bold = majorant(T1, 2), majorant(T0, 1)
    assert Bnew - Bold == weighted_difference > 0
    assert 0 < Bold < Bnew < 1
    assert score_lo <= Bnew
    print("PASS exact physical-domain obstruction")
    print("  B(T0,1) =", Bold, "diagnostic", diagnostic(Bold))
    print("  B(T1,2) =", Bnew, "diagnostic", diagnostic(Bnew))
    print("  difference =", Bnew - Bold, "diagnostic", diagnostic(Bnew - Bold))
    print("  all six brackets positive; both majorants and canonical score < 1")
    print("ALL PAIR-NINE CHECKS PASS")


if __name__ == "__main__":
    main()
