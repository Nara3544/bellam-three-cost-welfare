#!/usr/bin/env python3
"""Exact first-cutoff slack checks for the eight-cost diagonal family.

All verdicts use fractions.Fraction and assertions.  Floats are used only in
printouts.  This is a pointwise checker, not a whole-cube Bernstein proof.
Run with python3 -B slack_check.py (assertions must remain enabled).
"""
from fractions import Fraction as Q
from functools import lru_cache

from a2_hessian import CENTER, ratio

if not __debug__:
    raise RuntimeError("enable assertions; never run this checker with -O")


class Profile:
    """Diagonal seller data, with f normalized by q (f[0] = 1)."""

    def __init__(self, a, x):
        self.a = tuple(Q(v) for v in a)
        self.x = Q(x)
        self.s = 1 - self.x
        self.m = len(self.a)
        assert self.m == 7
        assert all(0 < v < 1 for v in self.a)
        assert 0 < self.x < 1

        self.P = [Q(1)]
        for u in self.a:
            self.P.append(self.P[-1] * (1 - u))
        self.q = self.P[-1]
        self.c = [Q(0)] + [1 - self.P[i] * self.x
                           for i in range(1, self.m + 1)]
        self.U = [1 - self.P[i - 1] * self.x
                  for i in range(1, self.m + 1)]
        self.W = [u * self.x for u in self.a]
        self.D = [self.s + sum(self.W[:i]) for i in range(self.m)]
        self.Z = [self.D[i] + self.W[i] for i in range(self.m)]
        self.M = 1 - self.q * (1 + sum(self.W))
        self.d = self.M / self.q
        self.f = [Q(1)] + [self.a[i - 1] / self.P[i]
                           for i in range(1, self.m + 1)]
        self.rho = [Q(0)] + [self.a[i - 1] / (1 - self.a[i - 1])
                             for i in range(1, self.m + 1)]
        assert self.d > 0
        assert all(v > 0 for v in self.D + self.Z)
        for i in range(self.m):
            assert self.e(self.U[i]) == self.D[i]
            assert self.e(self.c[i + 1]) == self.Z[i]

    def e(self, v):
        """E(v)/q, including the zero-cost seller."""
        v = Q(v)
        return sum(self.f[j] * max(v - self.c[j], Q(0))
                   for j in range(self.m + 1))

    def cutoff(self, j, v):
        """The actual missed-cost child cutoff t_j(v), 1-based j."""
        return self.c[j] - self.rho[j] * (v - self.c[j])


def rounded_center():
    """The exact rational point used by forced_limit.py."""
    return Profile([Q(round(v * 10000), 10000) for v in CENTER[:7]],
                   Q(round(CENTER[7] * 10000), 10000))


def full_center():
    return Profile(CENTER[:7], CENTER[7])


def first_generation(p, L, exact=False):
    """The closed-form depth-one slack sum.

    If exact is false, use the right-derivative lower bound.  If exact is
    true, retain the exact h(c_j)-h(t_j(U_i)) drop, using e(t)=Z_j-B_ij.
    """
    total = Q(0)
    for i in range(3, p.m + 1):
        for j in range(1, i - 1):
            # H_ij=P_{i-1}/P_j=prod_{l=j+1}^{i-1}(1-a_l).
            H = Q(1)
            for ell in range(j, i - 1):
                H *= 1 - p.a[ell]
            B = p.a[j - 1] * p.x * (1 - H)
            assert B == p.f[j] * (p.U[i - 1] - p.c[j])
            u = p.cutoff(j, p.U[i - 1])
            E = p.e(u)
            assert E == p.Z[j - 1] - B
            denominator = p.D[i - 1] * p.Z[j - 1]
            if exact:
                denominator *= E
            else:
                denominator *= p.Z[j - 1]
            total += (p.q * p.W[i - 1] * B * B * L[j - 1]
                      / denominator)
    return total


class Evaluation:
    """Raw and forced recursions plus a truncated recursive slack bound.

    depth=0 denotes a root child U_i.  At depths < exact_depth the exact
    h-drop is retained; at later depths the concave right-derivative lower
    bound is used.  max_depth=2, exact_depth=1 is the main certificate.
    """

    def __init__(self, p, K, max_depth=2, exact_depth=1):
        self.p = p
        self.K = Q(K)
        assert 0 <= exact_depth <= max_depth
        K = self.K
        m = p.m

        # L[j] is L_j in the forced h recursion; L[0]=d.
        self.L = [Q(0)] * m
        self.L[0] = p.d
        self.A = [Q(0)] * m
        for j in range(1, m):
            self.A[j] = (self.A[j - 1] + p.a[j - 1]
                         * (K - self.L[j - 1] / p.Z[j - 1]))
            self.L[j] = ((1 - p.a[j - 1]) * self.L[j - 1]
                         + p.a[j - 1] * K * p.Z[j - 1])
        assert all(v > 0 for v in self.L)

        @lru_cache(None)
        def h(v):
            v = Q(v)
            assert v >= p.s
            numerator = -p.d
            for j in range(1, m + 1):
                if p.c[j] < v:
                    numerator += (p.f[j] * (v - p.c[j]) * h(p.c[j]))
            return K + numerator / p.e(v)

        @lru_cache(None)
        def n(v):
            v = Q(v)
            assert v >= p.s
            numerator = -p.d
            for j in range(1, m + 1):
                if p.c[j] < v:
                    numerator += (p.f[j] * (v - p.c[j])
                                  * n(p.cutoff(j, v)))
            return K + numerator / p.e(v)

        @lru_cache(None)
        def slack_lb(v, depth):
            v = Q(v)
            assert v >= p.s
            if depth >= max_depth:
                return Q(0)
            answer = Q(0)
            for j in range(1, m + 1):
                if p.c[j] < v:
                    B = p.f[j] * (v - p.c[j])
                    u = p.cutoff(j, v)
                    if depth < exact_depth:
                        # Exact drop: h(c_j)-h(u)=L_{j-1}B/(e(u)Z_j).
                        direct = (self.L[j - 1] * B
                                  / (p.e(u) * p.Z[j - 1]))
                    else:
                        # Concavity: h(c_j)-h(u)>=L_{j-1}B/Z_j^2.
                        direct = self.L[j - 1] * B / p.Z[j - 1] ** 2
                    answer += B / p.e(v) * (direct + slack_lb(u, depth + 1))
            return answer

        self.h = h
        self.n = n
        self.slack_lb = slack_lb
        self.forced = p.q * sum(p.W[i] * h(p.U[i]) for i in range(m))
        self.raw = p.q * sum(p.W[i] * n(p.U[i]) for i in range(m))
        self.slack = p.q * sum(p.W[i] * slack_lb(p.U[i], 0)
                               for i in range(m))
        self.actual_slack = self.forced - self.raw
        self.margin = self.slack - (self.forced - 1)
        self.der1 = first_generation(p, self.L, exact=False)
        self.cut1 = first_generation(p, self.L, exact=True)

        # Closed-form h at the root children and cost points.
        for i in range(m):
            expected = K + self.A[i] - self.L[i] / p.D[i]
            assert h(p.U[i]) == expected
        for j in range(1, m + 1):
            expected = K + self.A[j - 1] - self.L[j - 1] / p.Z[j - 1]
            assert h(p.c[j]) == expected
        assert self.der1 <= self.cut1 <= self.actual_slack
        assert self.slack <= self.actual_slack
        assert self.slack >= 0

    def improved_residual(self):
        """A lower bound on 1-S_raw, namely 1-F+slack_lb."""
        return 1 - self.forced + self.slack


def tree_stats(p):
    """Independently build the 65-node tree and return B and L."""
    # Entries are word -> (buyer value, unnormalized tree weight).
    nodes = {(): (Q(1), Q(1))}
    frontier = [()]
    for _ in range(p.m):
        following = []
        for word in frontier:
            v, weight = nodes[word]
            for j in range(1, p.m + 1):
                if p.c[j] < v:
                    u = p.cutoff(j, v)
                    child = word + (j,)
                    assert child not in nodes
                    # f_j(v-c_j)/E(u), with E=q*e and f_j=q*f_normalized.
                    child_weight = weight * p.f[j] * (v - p.c[j]) / p.e(u)
                    nodes[child] = (u, child_weight)
                    following.append(child)
        frontier = following
    assert len(nodes) == 65
    assert not frontier
    lost = sum(weight * p.q * p.e(v)
               for word, (v, weight) in nodes.items() if word)
    retained = 1 + p.M * sum(weight
                             for word, (v, weight) in nodes.items() if word)
    assert retained / (retained + lost) == ratio(p.a, p.x)
    return retained, lost, nodes


def check_tree_identities(p, ev):
    retained, lost, nodes = tree_stats(p)
    assert 1 - ev.raw == retained - ev.K * lost
    # Check the majorant, every edge identity, and the truncated slack at
    # every actual nonroot tree node.  The root value 1 is outside n_raw's
    # stated domain and is not needed for these edge checks.
    for v, _weight in nodes.values():
        if v == 1:
            continue
        assert ev.h(v) >= ev.n(v)
        assert ev.slack_lb(v, 0) <= ev.h(v) - ev.n(v)
        for j in range(1, p.m + 1):
            if p.c[j] < v:
                u = p.cutoff(j, v)
                B = p.f[j] * (v - p.c[j])
                exact_drop = ev.L[j - 1] * B / (p.e(u) * p.Z[j - 1])
                derivative_drop = ev.L[j - 1] * B / p.Z[j - 1] ** 2
                assert p.e(u) == p.Z[j - 1] - B
                assert ev.h(p.c[j]) - ev.h(u) == exact_drop
                assert exact_drop >= derivative_drop
                assert ev.h(p.c[j]) - ev.n(u) >= derivative_drop
    return retained, lost


def affine_root(p, kind):
    """Root of an affine residual/margin, computed from K=0 and K=8."""
    if kind == "forced":
        def value(K):
            return 1 - Evaluation(p, K, max_depth=1, exact_depth=0).forced
    elif kind == "der1":
        def value(K):
            ev = Evaluation(p, K, max_depth=1, exact_depth=0)
            return 1 - ev.forced + ev.der1
    elif kind == "cut1":
        def value(K):
            ev = Evaluation(p, K, max_depth=1, exact_depth=1)
            return 1 - ev.forced + ev.cut1
    elif kind == "cut2":
        def value(K):
            ev = Evaluation(p, K, max_depth=2, exact_depth=1)
            return ev.improved_residual()
    else:
        raise ValueError(kind)
    v0, v1 = value(Q(0)), value(Q(8))
    assert v0 > 0 > v1, (kind, float(v0), float(v1))
    # value(K) is affine, so this is exact even though the bracket is wide.
    return 8 * v0 / (v0 - v1)


def interval_at_scale(v, scale):
    lo = v.numerator * scale // v.denominator
    hi = -((-v.numerator * scale) // v.denominator)
    return lo, hi


def print_root(name, root, scale=10**12):
    lo, hi = interval_at_scale(root, scale)
    print(f"{name}: root in [{lo}/{scale}, {hi}/{scale}] "
          f"(approximately {float(root):.15f})")


def main():
    p = rounded_center()
    print("Rounded CENTER profile; all decisions below are exact Fraction assertions.")

    forced_root = affine_root(p, "forced")
    assert Q(4538525597, 10**9) < forced_root < Q(4538525598, 10**9)
    print_root("original forced residual", forced_root, 10**9)

    roots = {name: affine_root(p, name) for name in ("der1", "cut1", "cut2")}
    for name, root in roots.items():
        print_root(name, root)
    assert roots["der1"] > Q(4543, 1000)
    assert roots["cut1"] > Q(45435, 10000)
    assert roots["cut2"] > Q(204903, 45097)
    assert roots["cut2"] > Q(454361, 100000)

    for K in (Q(227, 50), Q(4543, 1000), Q(45435, 10000),
              Q(204903, 45097), Q(454361, 100000)):
        ev = Evaluation(p, K, max_depth=2, exact_depth=1)
        retained, lost = check_tree_identities(p, ev)
        assert ev.improved_residual() <= 1 - ev.raw
        print(f"K={float(K):.12f} forced-1={float(ev.forced - 1):.12e} "
              f"raw-1={float(ev.raw - 1):.12e} "
              f"der1-margin={float(ev.der1 - (ev.forced - 1)):.12e} "
              f"cut1-margin={float(ev.cut1 - (ev.forced - 1)):.12e} "
              f"cut2-margin={float(ev.margin):.12e}")
        if K in (Q(204903, 45097), Q(454361, 100000)):
            assert ev.forced > 1
            assert ev.margin > 0
            assert ev.improved_residual() > 0
            assert 1 - ev.raw > 0
            assert retained - K * lost > 0

    # The original forced majorant fails at 4.54, while the new bound passes.
    ev = Evaluation(p, Q(227, 50), max_depth=2, exact_depth=1)
    assert ev.forced > 1 and ev.der1 > ev.forced - 1 and ev.margin > 0

    # Full-precision A2 CENTER is a separate pointwise cross-check, not a
    # global localization.  The same depth-two inequality remains positive.
    full = full_center()
    full_ev = Evaluation(full, Q(454361, 100000), max_depth=2, exact_depth=1)
    check_tree_identities(full, full_ev)
    assert full_ev.margin > 0
    print(f"full CENTER cut2 margin at K=4.54361: {float(full_ev.margin):.12e}")
    print_root("full CENTER cut2", affine_root(full, "cut2"))

    # Off-center exact rational sanity probes for the inequality directions.
    probes = [
        ([Q(v, 100) for v in (2, 3, 4, 5, 6, 7, 8)], Q(4, 5)),
        ([Q(v, 100) for v in (8, 7, 6, 5, 4, 3, 2)], Q(9, 10)),
        ([Q(v, 1000) for v in (20, 35, 50, 65, 80, 95, 110)], Q(17, 20)),
    ]
    for a, x in probes:
        probe = Profile(a, x)
        ev = Evaluation(probe, Q(454, 100), max_depth=2, exact_depth=1)
        check_tree_identities(probe, ev)
        one = Evaluation(probe, Q(454, 100), max_depth=1, exact_depth=0)
        assert one.slack == ev.der1
        exact_one = Evaluation(probe, Q(454, 100), max_depth=1, exact_depth=1)
        assert exact_one.slack == ev.cut1
        assert 0 <= ev.slack <= ev.actual_slack
    print(f"PASS: {len(probes)} off-center exact rational profiles")
    print("PASS: exact raw/forced/tree identities and all requested pointwise inequalities")
    print("SCOPE: no whole-cube nonnegativity, global diagonal minimum, or off-diagonal claim is proved here")


if __name__ == "__main__":
    main()
