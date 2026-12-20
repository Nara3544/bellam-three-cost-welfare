"""Verify coordinate restrictions of the cleared tangent polynomial."""

from fractions import Fraction as Q
from math import factorial

import numpy as np

from a1_diagonal_lower import proof
from bernstein_axis import maximum_absolute, power_to_bernstein_lower_inplace
from diag_tangent_cut2 import KSTAR, build_model, center_e_map, dag_degree
from slack_check import rounded_center


def power_from_samples(samples):
    """Interpolate a univariate polynomial at j/d in exact rational arithmetic."""
    degree = len(samples) - 1
    differences = list(samples)
    result = [Q(0)] * (degree + 1)
    factor = [1]
    for order in range(degree + 1):
        coefficient = differences[0] / factorial(order)
        for i, value in enumerate(factor):
            result[i] += coefficient * value
        differences = [b - a for a, b in zip(differences, differences[1:])]
        if order < degree:
            new_factor = [0] * (len(factor) + 1)
            for i, value in enumerate(factor):
                new_factor[i] -= order * value
                new_factor[i + 1] += degree * value
            factor = new_factor
    return result


def interpolate_slice(polynomial, degrees, fixed, axes, bounds):
    """Return power coefficients in normalized box coordinates."""
    shape = tuple(degrees[i] + 1 for i in axes)
    assert min(shape) > 1
    coordinates = [
        [lo + Q(j, size - 1) * (hi - lo) for j in range(size)]
        for size, (lo, hi) in zip(shape, bounds)
    ]
    values = np.empty(shape, dtype=object)
    p = list(fixed)
    for node in np.ndindex(shape):
        for axis, j, grid in zip(axes, node, coordinates):
            p[axis] = grid[j]
        values[node] = polynomial.eval(p)
    for axis in range(len(shape)):
        lines = np.moveaxis(values, axis, -1)
        for head in np.ndindex(lines.shape[:-1]):
            lines[head] = power_from_samples(lines[head])

    for offset in (1, 3):
        check_point = tuple(Q(offset + j, 2*len(axes) + 10) for j in range(len(axes)))
        for axis, u, (lo, hi) in zip(axes, check_point, bounds):
            p[axis] = lo + u * (hi - lo)
        check_value = Q(0)
        for node in np.ndindex(shape):
            term = values[node]
            for u, exponent in zip(check_point, node):
                term *= u**exponent
            check_value += term
        assert polynomial.eval(p) == check_value
    return values


def certify(coefficients):
    largest = max(abs(value) for value in coefficients.flat)
    assert largest > 0
    bits = 53 - (largest.numerator.bit_length() - largest.denominator.bit_length())
    scale = Q(2)**bits
    grid = np.fromiter((int(value * scale // 1) for value in coefficients.flat),
                       dtype=np.int64, count=coefficients.size).reshape(coefficients.shape)
    bits = power_to_bernstein_lower_inplace(grid, bits)
    while maximum_absolute(grid) >= 1 << 62:
        np.floor_divide(grid, 2, out=grid)
        bits -= 1
    return proof(grid, max_depth=55), bits


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--dimensions", type=int, choices=(2, 3, 4, 5), default=2)
    domain = parser.add_mutually_exclusive_group()
    domain.add_argument("--radius", type=Q, help="restrict free axes to this radius about rounded CENTER")
    domain.add_argument("--stationary-domain", action="store_true",
                        help="use the sharpened scalar coordinate bounds")
    args = parser.parse_args()
    center = rounded_center()
    fixed = tuple(center.a) + (center.s,)
    anchors = {key: value.limit_denominator(20)
               for key, value in center_e_map(center).items()}
    model = build_model(KSTAR.numerator, KSTAR.denominator, anchors)
    polynomial = model["N"]
    axes = (4, 5, 0, 6, 7)[-args.dimensions:]
    bounds = tuple((Q(9, 1033), Q(73, 137)) if axis == 7 else (Q(0), Q(9, 10))
                   for axis in axes)
    if args.stationary_domain:
        bounds = tuple((Q(31, 2031), Q(2, 7)) if i == 7 else (Q(0), Q(37, 100))
                       for i in axes)
    if args.radius is not None:
        assert args.radius > 0
        bounds = tuple((fixed[i] - args.radius, fixed[i] + args.radius) for i in axes)
        assert all(0 < lo < hi < 1 for lo, hi in bounds)
    coefficients = interpolate_slice(polynomial, dag_degree(polynomial), fixed, axes, bounds)
    (leaves, depth), bits = certify(coefficients)
    print("PASS tangent slice", axes, bounds, "leaves", leaves, "depth", depth,
          "grid exponent", bits)


if __name__ == "__main__":
    main()
