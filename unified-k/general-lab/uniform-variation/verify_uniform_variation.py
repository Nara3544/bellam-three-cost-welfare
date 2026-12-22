#!/usr/bin/env python3
"""Exact checks for uniform whole-prefix variation.

Run with assertions enabled and without bytecode:
    python3 -B verify_uniform_variation.py

The finite-tree checks are exact algebra regressions, not physical domain
coverage.  The canonical examples are exact rational score enclosures.  The
only repository import is the read-only canonical engine.
"""
from fractions import Fraction as F
from hashlib import sha256
from math import isqrt
from pathlib import Path
from random import Random
import sys

if not __debug__:
    raise RuntimeError("run without -O")

ROOT = Path(__file__).resolve().parents[3]
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT / "unified-k" / "breaker"))
import canonical_k as ck  # noqa: E402


# ---------------------------------------------------------------------------
# Exact dual numbers and finite-tree adjoint identities
# ---------------------------------------------------------------------------

class Dual:
    def __init__(self, value, derivative=F(0)):
        self.v = F(value)
        self.d = F(derivative)

    def __add__(self, other):
        other = as_dual(other)
        return Dual(self.v + other.v, self.d + other.d)

    __radd__ = __add__

    def __neg__(self):
        return Dual(-self.v, -self.d)

    def __sub__(self, other):
        return self + (-as_dual(other))

    def __rsub__(self, other):
        return as_dual(other) + (-self)

    def __mul__(self, other):
        other = as_dual(other)
        return Dual(self.v * other.v, self.d * other.v + self.v * other.d)

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = as_dual(other)
        return Dual(
            self.v / other.v,
            (self.d * other.v - self.v * other.d) / (other.v * other.v),
        )

    def __rtruediv__(self, other):
        return as_dual(other) / self


def as_dual(x):
    return x if isinstance(x, Dual) else Dual(x)


def positive(x):
    """Positive part with the branch fixed at the original point."""
    x = as_dual(x)
    return Dual(max(F(0), x.v), x.d if x.v > 0 else F(0))


def evaluate_tree(c, f, tree, K, rates):
    """Evaluate a fixed tree and its exact mass-transfer derivative.

    rates[j-1] is the rate at which mass moves from positive rank j to zero.
    The returned adjoint derivative includes the root direct term.  All
    arithmetic, including the derivative, uses Fraction.
    """
    m = len(c) - 1
    n_nodes = len(tree)
    assert len(rates) == m
    masses = [Dual(f[i]) for i in range(m + 1)]
    masses[0] = Dual(f[0], sum(rates, F(0)))
    for r in range(1, m + 1):
        masses[r] = Dual(f[r], -rates[r - 1])

    def E(v):
        return sum((masses[i] * positive(v - c[i]) for i in range(m + 1)), Dual(0))

    mean = sum((masses[i] * c[i] for i in range(m + 1)), Dual(0))
    values = [Dual(row["v"]) for row in tree]
    children = [[] for _ in range(n_nodes)]
    for i in range(1, n_nodes):
        children[tree[i]["p"]].append(i)

    gains = [None] * n_nodes
    weights = [None] * n_nodes
    scores = [None] * n_nodes
    for i in range(1, n_nodes):
        parent = tree[i]["p"]
        rank = tree[i]["r"]
        gains[i] = masses[rank] * positive(values[parent] - c[rank])
    weights[0] = Dual(1)
    for i in range(1, n_nodes):
        weights[i] = weights[tree[i]["p"]] * gains[i] / E(values[i])
    for i in range(n_nodes - 1, 0, -1):
        scores[i] = (
            K * E(values[i])
            - mean
            + sum((gains[j] * scores[j] for j in children[i]), Dual(0))
        ) / E(values[i])
    root_score = sum((gains[j] * scores[j] for j in children[0]), Dual(0))

    # Evaluate the adjoint formula at the original (value) coordinates.
    adjoint = F(0)
    for j in children[0]:
        rank = tree[j]["r"]
        adjoint -= rates[rank - 1] * positive(values[0] - c[rank]).v * scores[j].v
    for i in range(1, n_nodes):
        v = values[i]
        for rank in range(1, m + 1):
            rate = rates[rank - 1]
            if rate == 0:
                continue
            # E'(v)=v-(v-c_rank)_+=min(v,c_rank), M'=-c_rank.
            e_prime = positive(v).v - positive(v - c[rank]).v
            source = (K - scores[i].v) * e_prime + c[rank]
            for j in children[i]:
                if tree[j]["r"] == rank:
                    source -= positive(v - c[rank]).v * scores[j].v
            adjoint += weights[i].v * rate * source

    return {
        "root_derivative": root_score.d,
        "adjoint_derivative": adjoint,
        "c": c,
        "f": f,
        "tree": tree,
        "K": K,
        "children": children,
        "values": values,
        "weights": weights,
        "scores": scores,
    }


def random_tree(rng, c):
    m = len(c) - 1
    n_nodes = rng.randint(2, 10)
    tree = [{"v": F(1)}]
    for i in range(1, n_nodes):
        parent = rng.randrange(i)
        parent_value = tree[parent]["v"]
        eligible = [r for r in range(1, m + 1) if c[r] < parent_value]
        if not eligible:
            parent = 0
            parent_value = tree[parent]["v"]
            eligible = [r for r in range(1, m + 1) if c[r] < parent_value]
        rank = rng.choice(eligible)
        while True:
            value = parent_value * F(rng.randint(1, 9), 10)
            if value > 0 and value not in c:
                break
        tree.append({"p": parent, "r": rank, "v": value})
    return tree


def proportional_expected(result, ell):
    """Return D_prop/F, including the synthetic root direct term."""
    c, f, tree = result["c"], result["f"], result["tree"]
    K = result["K"]
    children = result["children"]
    values = result["values"]
    weights = result["weights"]
    scores = result["scores"]
    cumulative = sum(f[: ell + 1], F(0))
    mu = sum((f[r] * c[r] for r in range(1, ell + 1)), F(0)) / cumulative

    def delta(v):
        return sum((f[r] * min(v, c[r]) for r in range(1, ell + 1)), F(0)) / cumulative

    U = F(0)
    J_all = F(0)
    for i in range(1, len(tree)):
        v = values[i].v
        U += weights[i].v * (mu + (K - scores[i].v) * delta(v))
        for j in children[i]:
            rank = tree[j]["r"]
            if rank <= ell:
                J_all += (
                    weights[i].v
                    * (f[rank] / cumulative)
                    * positive(values[i] - c[rank]).v
                    * scores[j].v
                )
    root_term = F(0)
    for j in children[0]:
        rank = tree[j]["r"]
        if rank <= ell:
            root_term += (
                (f[rank] / cumulative)
                * positive(values[0] - c[rank]).v
                * scores[j].v
            )
    return U - J_all - root_term


def check_tree_identities():
    rng = Random(1234)
    identity_count = 0
    linearity_count = 0
    proportional_count = 0
    for _ in range(500):
        m = rng.randint(2, 5)
        costs = sorted(rng.sample(range(1, 30), m))
        c = [F(0)] + [F(x, 30) for x in costs]
        mass = [rng.randint(1, 10) for _ in range(m + 1)]
        total = sum(mass)
        f = [F(x, total) for x in mass]
        tree = random_tree(rng, c)
        K = F(9, 2)
        rates = [F(rng.randint(0, 3), 7) for _ in range(m)]
        result = evaluate_tree(c, f, tree, K, rates)
        assert result["root_derivative"] == result["adjoint_derivative"]
        identity_count += 1

        basis_sum = F(0)
        for j in range(m):
            basis = [F(0)] * m
            basis[j] = F(1)
            basis_result = evaluate_tree(c, f, tree, K, basis)
            assert basis_result["root_derivative"] == basis_result["adjoint_derivative"]
            basis_sum += rates[j] * basis_result["root_derivative"]
        assert result["root_derivative"] == basis_sum
        linearity_count += 1

        ell = rng.randint(1, m - 1)
        proportional_rates = [f[j] if j <= ell else F(0) for j in range(1, m + 1)]
        proportional = evaluate_tree(c, f, tree, K, proportional_rates)
        assert proportional["root_derivative"] == proportional["adjoint_derivative"]
        cumulative = sum(f[: ell + 1], F(0))
        assert proportional["root_derivative"] / cumulative == proportional_expected(proportional, ell)
        proportional_count += 1
    print("PASS exact dual tree identities", identity_count)
    print("PASS exact rate linearity", linearity_count)
    print("PASS exact proportional-prefix identities", proportional_count)


# ---------------------------------------------------------------------------
# Exact quadratic-surd reentry optimization
# ---------------------------------------------------------------------------

SURDSquare = F(2, 5)


class Surd:
    """a+b*sqrt(2/5), with exact Fraction coordinates."""

    def __init__(self, a, b=F(0)):
        self.a = F(a)
        self.b = F(b)

    def __add__(self, other):
        other = as_surd(other)
        return Surd(self.a + other.a, self.b + other.b)

    __radd__ = __add__

    def __neg__(self):
        return Surd(-self.a, -self.b)

    def __sub__(self, other):
        return self + (-as_surd(other))

    def __rsub__(self, other):
        return as_surd(other) + (-self)

    def __mul__(self, other):
        other = as_surd(other)
        return Surd(
            self.a * other.a + SURDSquare * self.b * other.b,
            self.a * other.b + self.b * other.a,
        )

    __rmul__ = __mul__

    def inverse(self):
        denominator = self.a * self.a - SURDSquare * self.b * self.b
        return Surd(self.a / denominator, -self.b / denominator)

    def __truediv__(self, other):
        return self * as_surd(other).inverse()

    def __eq__(self, other):
        other = as_surd(other)
        return self.a == other.a and self.b == other.b

    def diagnostic(self):
        return float(self.a) + float(self.b) * (0.4 ** 0.5)


def as_surd(x):
    return x if isinstance(x, Surd) else Surd(x)


def step_function(x):
    return x - F(2, 3) * x * x / (F(1) - x)


def old_coefficient(t):
    return min(F(9, 40), F(3, 5) * t)


def check_reentry_algebra():
    assert step_function(F(3, 8)) == F(9, 40)
    x_star = Surd(1, -1)
    c_star = Surd(F(7, 3), F(-10, 3))
    assert step_function(x_star) == c_star
    derivative_numerator = (F(1) - x_star) * (F(1) - x_star) - F(2, 3) * (2 * x_star - x_star * x_star)
    assert derivative_numerator == Surd(0)

    scale = 10**12
    root = isqrt(2 * scale * scale // 5)
    lo, hi = F(root, scale), F(root + 1, scale)
    assert lo * lo <= SURDSquare <= hi * hi
    x_lo, x_hi = F(1) - hi, F(1) - lo
    c_lo = (F(7) - 10 * hi) / 3
    assert c_lo > F(9, 40)
    assert F(2, 5) < F(253, 400) ** 2

    # Exact rational test points on both sides of the optimizer.  The
    # analytic all-t proof is in README.md; these are regression checks.
    for t in (F(1, 100), F(1, 10), F(1, 4), F(3, 8), F(2, 5), F(1, 2), F(1)):
        old = old_coefficient(t)
        if t < x_lo:
            new = t - 2 * t * t / (3 * (1 - t))
            assert new > old
        elif t > x_hi:
            assert c_lo > old

    # The strict gain-ratio rearrangement used in Theorem 3.
    for t in (F(1, 100), F(1, 5), F(3, 8), F(4, 5), F(1)):
        coefficient = old_coefficient(t)
        P, G, eta = F(7), F(3), F(2, 3)
        assert (G * coefficient < eta * P) == (G / P < eta / coefficient)
    print("PASS exact reentry step and quadratic-surd optimizer")
    print("  x_* diagnostic", x_star.diagnostic(), "c_* diagnostic", c_star.diagnostic())
    print("  c_* lower bound exceeds 9/40; exact gain-ratio checks pass")


# ---------------------------------------------------------------------------
# Exact canonical collapse obstruction and negative control
# ---------------------------------------------------------------------------

A = [
    F(1, 25), F(13, 250), F(29, 500), F(17, 250),
    F(69, 1000), F(7, 100), F(37, 500), F(83, 1000),
]
Y = [
    F(231, 250), F(193, 200), F(23, 25), F(929, 1000),
    F(93, 100), F(181, 200), F(231, 250), F(93, 100),
]
K_EXAMPLE = F(26, 5)
K_CAP = F(448146, 100000)
BASE = ck.ExactSeller.from_aY(A, Y)


def split_seller(ell, delta=F(1, 1000)):
    if ell == 2:
        return BASE
    n = ell - 1
    new_costs = [
        BASE.c[1] + F(2 * j - ell, 2 * n) * delta
        for j in range(1, n + 1)
    ]
    new_masses = [BASE.f[1] / n] * n
    costs = [F(0)] + new_costs + [BASE.c[2]] + list(BASE.c[3:])
    masses = [BASE.f[0]] + new_masses + [BASE.f[2]] + list(BASE.f[3:])
    return ck.ExactSeller.from_cf(costs, masses)


def collapsed_seller(seller, ell):
    return ck.ExactSeller.from_cf(
        [F(0)] + list(seller.c[ell + 1 :]),
        [sum(seller.f[: ell + 1], F(0))] + list(seller.f[ell + 1 :]),
    )


def canonical_score(seller, K):
    env = ck.ExactCanonicalEnv(seller, K)
    return env.score_interval(tol=F(1, 10**5), max_splits=500)


def raw_branch_margins(seller, K):
    """Exact derivative-certificate margins on every constant-branch segment."""
    env = ck.ExactCanonicalEnv(seller, K)
    margins = []
    for j in range(2, seller.k):
        for u_lo, u_hi, mr in seller.subintervals(j):
            e_hi = seller.e(u_hi)
            penalty = F(0)
            for index, (m_i, r_i) in enumerate(mr):
                if r_i < 0:
                    continue
                ratio = seller._Fbar[m_i] / seller._Fbar[r_i]
                t_hi = u_lo - (u_lo - seller.c[m_i]) * ratio
                if t_hi <= 0 or seller.e(t_hi) <= env.v_act:
                    continue
                t_lo = u_hi - (u_hi - seller.c[m_i]) * ratio
                assert t_lo > 0
                e_t = seller.e(t_lo)
                i = index + 1
                penalty += (
                    seller._w[i]
                    * (u_hi - seller.c[i])
                    * (seller._Fbar[m_i] - seller._Fbar[r_i])
                    * K
                    / e_t
                )
            margins.append(seller._Fbar[j - 1] * seller.d - e_hi * penalty)
    return margins


def root_activity_margins(seller, K, ell, terms):
    """Strict root-threshold and live-term margins for the split lemma."""
    env = ck.ExactCanonicalEnv(seller, K)
    thresholds = seller.theta_at(F(1))
    assert len(thresholds) == len(terms) == seller.m
    margins = []
    for index in range(ell):
        margins.append(env.v_act - thresholds[index][0])
    for index in range(ell, seller.m):
        margins.append(thresholds[index][0] - env.v_act)
        margins.append(terms[index][1])
    return margins


def initial_inactive(terms):
    count = 0
    for _, lo, hi in terms:
        if lo == 0 and hi == 0:
            count += 1
        else:
            break
    return count


def score_digest(x):
    return sha256(f"{x.numerator}/{x.denominator}".encode()).hexdigest()


def check_canonical_obstruction():
    base_collapsed = collapsed_seller(BASE, 2)
    base_c_lo, base_c_hi, _ = canonical_score(base_collapsed, K_EXAMPLE)
    assert base_c_lo == base_c_hi and base_c_hi < 1
    margins = raw_branch_margins(BASE, K_EXAMPLE)
    assert margins and min(margins) > 0
    print(
        "PASS strict raw-branch derivative margins",
        "count=", len(margins),
        "min=", float(min(margins)),
    )
    base_thresholds = BASE.theta_at(F(1))
    for ell in (2, 3, 4, 5, 8):
        seller = split_seller(ell)
        assert seller.q == BASE.q
        assert seller.M == BASE.M
        assert seller.d == BASE.d
        thresholds = seller.theta_at(F(1))
        assert all(row[0] == base_thresholds[0][0] for row in thresholds[:ell])
        assert [row[0] for row in thresholds[ell:]] == [
            row[0] for row in base_thresholds[2:]
        ]
        lo, hi, terms = canonical_score(seller, K_EXAMPLE)
        assert lo == hi and lo > 1
        assert initial_inactive(terms) == ell
        assert all(term[1] > 0 for term in terms[ell:])
        branch_margins = raw_branch_margins(seller, K_EXAMPLE)
        activity_margins = root_activity_margins(seller, K_EXAMPLE, ell, terms)
        assert branch_margins and min(branch_margins) > 0
        assert activity_margins and min(activity_margins) > 0
        if ell == 2:
            print(
                "PASS strict root activity margins",
                "count=", len(activity_margins),
                "min=", float(min(activity_margins)),
            )
        assert seller.k == ell + 7
        collapsed = collapsed_seller(seller, ell)
        assert collapsed.c == base_collapsed.c
        assert collapsed.f == base_collapsed.f
        c_lo, c_hi, _ = canonical_score(collapsed, K_EXAMPLE)
        assert c_lo == c_hi == base_c_lo
        assert c_hi < 1
        print(
            "PASS canonical obstruction",
            "ell=", ell,
            "k=", seller.k,
            "S=", float(lo),
            "S_coll=", float(c_lo),
            "S_sha256=", score_digest(lo),
            "S_coll_sha256=", score_digest(c_lo),
        )

    print("PASS exact split mass, root-threshold, and collapsed-seller invariants")

    # Negative control at the cited cap; witness/decrease premises are external.
    lo, hi, _ = canonical_score(BASE, K_CAP)
    assert lo == hi and hi < 1
    c_lo, c_hi, _ = canonical_score(base_collapsed, K_CAP)
    assert c_lo == c_hi and c_hi < 1
    U9_old = F(817566823906909671, 10**18)
    assert U9_old / (1 - U9_old) < K_CAP
    assert K_EXAMPLE > K_CAP
    assert K_CAP < F(91, 20)
    print("PASS exact negative control at cited target cap")
    print("  original", float(lo), "collapsed", float(c_lo), "cap", K_CAP)
    print("  cap premises are cited, not reproved; no target-range counterexample claimed")


if __name__ == "__main__":
    check_tree_identities()
    check_reentry_algebra()
    check_canonical_obstruction()
    print("ALL UNIFORM-VARIATION CHECKS PASS")
