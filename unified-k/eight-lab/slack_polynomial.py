#!/usr/bin/env python3
"""Factored polynomial identity checks for the first-cutoff slack bound.

No polynomial expansion, tensor, network, or subdivision is used.  Poly is a
small expression DAG whose leaves are variables/constants and whose internal
nodes are only addition and multiplication; eval therefore evaluates a
polynomial, while the independent rational path uses slack_check.Evaluation.
"""
from fractions import Fraction as Q

from slack_check import Evaluation, Profile, rounded_center

if not __debug__:
    raise RuntimeError("enable assertions; never run this checker with -O")


class Poly:
    """A polynomial expression DAG over Q, with no division node."""

    __slots__ = ("op", "args", "value")

    def __init__(self, op, args=(), value=None):
        self.op = op
        self.args = tuple(args)
        self.value = value

    @classmethod
    def const(cls, value):
        return cls("const", value=Q(value))

    @classmethod
    def var(cls, index):
        return cls("var", value=index)

    def __add__(self, other):
        other = Poly.const(other) if not isinstance(other, Poly) else other
        return Poly("add", (self, other))

    __radd__ = __add__

    def __neg__(self):
        return Poly("neg", (self,))

    def __sub__(self, other):
        return self + -Poly.const(other) if not isinstance(other, Poly) else self + -other

    def __rsub__(self, other):
        return Poly.const(other) - self

    def __mul__(self, other):
        other = Poly.const(other) if not isinstance(other, Poly) else other
        return Poly("mul", (self, other))

    __rmul__ = __mul__

    def eval(self, values, memo=None):
        if memo is None:
            memo = {}
        key = id(self)
        if key in memo:
            return memo[key]
        if self.op == "const":
            answer = self.value
        elif self.op == "var":
            answer = values[self.value]
        elif self.op == "add":
            answer = (self.args[0].eval(values, memo)
                      + self.args[1].eval(values, memo))
        elif self.op == "neg":
            answer = -self.args[0].eval(values, memo)
        elif self.op == "mul":
            answer = (self.args[0].eval(values, memo)
                      * self.args[1].eval(values, memo))
        else:
            raise ValueError(self.op)
        memo[key] = answer
        return answer


def product(items):
    answer = Poly.const(1)
    for item in items:
        answer = answer * item
    return answer


def build_factored(m=7, k_prime=454, t=100):
    """Return H, S, H*Pi_Z+S and their denominator products.

    H = Pi_D*t*(1-F), and S = Pi_D*Pi_Z*t*underline{S}_der1.
    Thus H*Pi_Z+S = Pi_D*Pi_Z*t*(1-F+underline{S}_der1).
    Every displayed factor is polynomial in (a_1,...,a_m,s).
    """
    a = [Poly.var(i) for i in range(m)]
    s = Poly.var(m)
    x = 1 - s
    q = product(1 - u for u in a)
    W, D, Z = [], [], []
    running = Poly.const(0)
    for j in range(m):
        D.append(1 - x + running)  # s + sum_{l<j} W_l
        W.append(a[j] * x)
        running = running + W[-1]
        Z.append(1 - x + running)  # s + sum_{l<=j} W_l
    M = 1 - q * (1 + running)

    # Lambda_j=t*q*L_j, so Lambda is polynomial without a division node.
    Lambda = [t * M]
    for j in range(1, m):
        Lambda.append(Lambda[-1] * (1 - a[j - 1])
                      + q * k_prime * a[j - 1] * Z[j - 1])

    pi_d = product(D)
    pi_z2 = product(z * z for z in Z)
    slack = Poly.const(0)
    term_count = 0
    for i in range(3, m + 1):
        for j in range(1, i - 1):
            # H_ij=P_{i-1}/P_j, written directly as a polynomial product.
            H_ij = product(1 - a[ell] for ell in range(j, i - 1))
            B = a[j - 1] * x * (1 - H_ij)
            factor = product(D[ell] for ell in range(m) if ell != i - 1)
            factor = factor * product(Z[ell] * Z[ell]
                                      for ell in range(m) if ell != j - 1)
            slack = slack + W[i - 1] * B * B * Lambda[j - 1] * factor
            term_count += 1

    # A1's forced polynomial, kept in factored/DAG form.  This is the same
    # recurrence as build_diagonal in a1_diagonal_lower.py, without expansion.
    L = t * M
    R = [W[0] * L]
    forced = Poly.const(t)
    for j in range(m):
        forced = forced - q * k_prime * W[j] * (1 + sum(a[:j]))
        if j < m - 1:
            U = L * a[j] * sum(W[j + 1:])
            L = L * (1 - a[j]) + q * k_prime * a[j] * Z[j]
            R.append(U + W[j + 1] * L)
    H = forced
    E = Poly.const(1)
    for j in range(m):
        H = H * D[j] + E * R[j]
        E = E * D[j]
    return H, slack, H * pi_z2 + slack, pi_d, pi_z2, term_count


def values_for(p):
    return tuple(p.a) + (p.s,)


def check_at(p, k_prime, t):
    K = Q(k_prime, t)
    ev = Evaluation(p, K, max_depth=1, exact_depth=0)
    H, S, improved, pi_d, pi_z2, term_count = build_factored(
        p.m, k_prime, t)
    values = values_for(p)
    pd = pi_d.eval(values)
    pz = pi_z2.eval(values)
    # Independent rational values from the recursive forced/raw checker.
    assert H.eval(values) == t * (1 - ev.forced) * pd
    assert S.eval(values) == t * ev.der1 * pd * pz
    assert improved.eval(values) == t * (1 - ev.forced + ev.der1) * pd * pz
    assert term_count == 15
    return ev, improved.eval(values), pd, pz


def main():
    p = rounded_center()
    for k_prime, t in ((454, 100), (4543, 1000), (454361, 100000)):
        ev, polynomial_value, pd, pz = check_at(p, k_prime, t)
        assert pd > 0 and pz > 0
        print(f"K={k_prime}/{t}: der1 factored polynomial identity PASS; "
              f"cleared value sign={'+' if polynomial_value > 0 else '-'} "
              f"(display {float(polynomial_value):.12e})")
        if (k_prime, t) in ((454, 100), (4543, 1000)):
            assert polynomial_value > 0
        if (k_prime, t) == (454361, 100000):
            # The stronger cut2 bound, not der1, is what passes at this K.
            assert polynomial_value < 0

    # Two off-center probes guard against a center-specific algebraic accident.
    probes = [
        Profile([Q(v, 100) for v in (2, 3, 4, 5, 6, 7, 8)], Q(4, 5)),
        Profile([Q(v, 100) for v in (8, 7, 6, 5, 4, 3, 2)], Q(9, 10)),
    ]
    for probe in probes:
        check_at(probe, 454, 100)
    print("PASS: 15-term factored polynomial equals the independent rational expression")
    print("PASS: forced H and improved H*Pi_Z+S identities at center and off-center probes")
    print("SCOPE: factored evaluation is not a global nonnegativity certificate")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions; never run with -O")
    main()
