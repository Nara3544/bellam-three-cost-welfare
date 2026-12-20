"""Exact centered Taylor bounds on the cleared tangent polynomial."""

import argparse
from fractions import Fraction as Q
from math import comb, prod

from diag_tangent_cut2 import KSTAR, build_model, center_e_map
from slack_check import rounded_center

N = 8
ZERO = (0,) * N


def add_powers(a, b):
    return tuple(x + y for x, y in zip(a, b))


class Taylor:
    """A truncated power polynomial on [-1,1]^8 and a uniform error."""

    def __init__(self, coefficients, error, order):
        self.c = {key: value for key, value in coefficients.items() if value}
        self.error = error
        self.order = order
        groups = [Q(0)] * (order + 1)
        for power, value in self.c.items():
            groups[sum(power)] += abs(value)
        self.groups = groups
        self.norm = sum(groups)

    def negated(self):
        return Taylor({e: -v for e, v in self.c.items()}, self.error, self.order)

    def add(self, other):
        coefficients = self.c.copy()
        for e, value in other.c.items():
            coefficients[e] = coefficients.get(e, 0) + value
        return Taylor(coefficients, self.error + other.error, self.order)

    def multiply(self, other):
        coefficients = {}
        by_degree = [[] for _ in range(self.order + 1)]
        for power, value in other.c.items():
            by_degree[sum(power)].append((power, value))
        for power, value in self.c.items():
            for group in by_degree[:self.order - sum(power) + 1]:
                for e, w in group:
                    term = add_powers(e, power)
                    coefficients[term] = coefficients.get(term, 0) + value*w
        tail = sum(left * right
                   for i, left in enumerate(self.groups)
                   for j, right in enumerate(other.groups) if i+j > self.order)
        error = tail + self.error * other.norm + self.norm * other.error
        error += self.error * other.error
        return Taylor(coefficients, error, self.order)

    def at(self, values):
        return sum(value * prod(x**n for x, n in zip(values, power))
                   for power, value in self.c.items())


def unit(i):
    return tuple(int(j == i) for j in range(N))


def evaluate_dag(poly, center, radii, order, memo=None):
    if memo is None:
        memo = {}
    key = id(poly)
    if key not in memo:
        args = [evaluate_dag(child, center, radii, order, memo) for child in poly.args]
        if poly.op == "const":
            model = Taylor({ZERO: poly.value}, Q(0), order)
        elif poly.op == "var":
            i = poly.value
            model = Taylor({ZERO: center[i], unit(i): radii[i]}, Q(0), order)
        elif poly.op == "neg":
            model = args[0].negated()
        elif poly.op == "add":
            model = args[0].add(args[1])
        elif poly.op == "mul":
            model = args[0].multiply(args[1])
        else:
            raise ValueError(poly.op)
        memo[key] = model
    return memo[key]


def completed_square(h, g, c):
    """Minimize a quadratic over all real displacements, checking definiteness."""
    for i in range(N):
        pivot = h[i][i]
        if pivot <= 0:
            raise ArithmeticError("debited quadratic is not positive definite")
        c -= g[i]**2 / (2 * pivot)
        for j in range(i + 1, N):
            factor = h[j][i] / pivot
            g[j] -= factor * g[i]
            for k in range(i + 1, N):
                h[j][k] -= factor * h[i][k]
    return c


def quadratic_floor(model):
    """Keep the sign of every higher-order term on each orthant."""
    hessian = [[(1 + (i == j)) * model.c.get(add_powers(unit(i), unit(j)), Q(0))
                for j in range(N)] for i in range(N)]
    gradient = [model.c.get(unit(i), Q(0)) for i in range(N)]
    constant = model.c.get(ZERO, Q(0))
    debits = {}
    for powers, coefficient in model.c.items():
        degree = sum(powers)
        if degree <= 2:
            continue
        odd_powers = sum(1 << i for i, exponent in enumerate(powers) if exponent % 2)
        amounts = debits.setdefault((odd_powers, coefficient < 0), {})
        coefficient_per_pair = abs(coefficient) / comb(degree, 2)
        for i, exponent in enumerate(powers):
            if exponent > 1:
                amounts[i, i] = amounts.get((i, i), Q(0)) + 2 * comb(exponent, 2) * coefficient_per_pair
            if exponent:
                for j in range(i + 1, N):
                    if powers[j]:
                        amounts[i, j] = (amounts.get((i, j), Q(0))
                                         + exponent * powers[j] * coefficient_per_pair)
    floors = []
    for negative_coordinates in range(1 << N):
        h = [row.copy() for row in hessian]
        signs = [(-1 if (negative_coordinates >> i) & 1 else 1) for i in range(N)]
        for (mask, negative), amounts in debits.items():
            odd = bin(mask & negative_coordinates).count("1") % 2
            if bool(odd) != negative:
                for (i, j), value in amounts.items():
                    term = signs[i] * signs[j] * value
                    h[i][j] -= term
                    if i != j:
                        h[j][i] -= term
        floors.append(completed_square(h, gradient.copy(), constant))
    return min(floors) - model.error


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("radius", nargs="+", type=Q)
    parser.add_argument("--order", type=int, choices=(2, 3, 4, 5), default=3)
    args = parser.parse_args()
    p = rounded_center()
    center = tuple(p.a) + (p.s,)
    anchors = {pair: e.limit_denominator(20) for pair, e in center_e_map(p).items()}
    model = build_model(KSTAR.numerator, KSTAR.denominator, anchors)
    poly = model["N"]
    unresolved = False
    for radius in args.radius:
        assert 0 < radius < min(min(x, 1-x) for x in center)
        radii = (radius,) * N
        expansion = evaluate_dag(poly, center, radii, args.order)
        assert expansion.c[ZERO] == poly.eval(center)
        for pattern in (unit(0), (Q(1, 3),) * N, (Q(-1), Q(1)) * 4):
            physical = tuple(x + radius * t for x, t in zip(center, pattern))
            assert abs(poly.eval(physical) - expansion.at(pattern)) <= expansion.error
        try:
            floor = quadratic_floor(expansion)
        except ArithmeticError as error:
            print("UNRESOLVED radius", radius, "order", args.order, error, flush=True)
            unresolved = True
            continue
        if floor <= 0:
            unresolved = True
        print("PASS" if floor > 0 else "UNRESOLVED", "radius", radius,
              "order", args.order, "floor", float(floor),
              "floor (units of 1e-18)", floor * 10**18 // 1,
              "error", float(expansion.error), flush=True)
    if unresolved:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
