"""In-place power-to-Bernstein lower bounds with a dyadic grid per axis."""

from fractions import Fraction
from math import comb, lcm
from operator import index

import numpy as np

INT64_MAX = (1 << 63) - 1


def axis_weights(degree):
    """Nonnegative integer weights for one axis and their common denominator."""
    denominators = [comb(degree, j) for j in range(degree + 1)]
    denominator = lcm(*denominators)
    rows = [
        [comb(k, j) * (denominator // denominators[j]) if j <= k else 0
         for j in range(degree + 1)]
        for k in range(degree + 1)
    ]
    row_sum = max(map(sum, rows))
    if row_sum > INT64_MAX or row_sum * (denominator - 1) > INT64_MAX:
        raise OverflowError("one-axis remainder dot product exceeds int64")
    return np.array(rows, dtype=np.int64), denominator, row_sum


def maximum_absolute(data):
    return max(-int(data.min()), int(data.max()))


def power_to_bernstein_lower_inplace(data, bits=0, chunk_cells=1 << 17):
    """Convert a C-contiguous int64 tensor, preserving lower bounds.

    On entry data / 2**bits bounds power coefficients from below.
    On exit data / 2**returned_bits bounds Bernstein coefficients
    from below. Both exponents can be negative. Additional arrays
    are limited to blocks of chunk_cells, or one axis line if larger.
    """
    bits = index(bits)
    chunk_cells = index(chunk_cells)
    if chunk_cells <= 0:
        raise ValueError("positive chunk size required")
    if (not isinstance(data, np.ndarray) or not data.ndim or not data.size
            or data.dtype != np.int64 or not data.flags.c_contiguous
            or not data.flags.writeable):
        raise ValueError("a nonempty, writable C-contiguous int64 tensor is required")

    before, after = 1, data.size
    for length in data.shape:
        after //= length
        weights, denominator, row_sum = axis_weights(length - 1)
        max_abs = maximum_absolute(data)
        quotient_safe_bound = INT64_MAX // row_sum - 1
        while (max_abs + denominator - 1) // denominator > quotient_safe_bound:
            np.floor_divide(data, 2, out=data)
            bits -= 1
            max_abs = maximum_absolute(data)

        if length > 1:
            blocks = data.reshape(before, length, after)
            lines = max(1, chunk_cells // length)
            inner_size = min(after, lines)
            outer_size = max(1, lines // inner_size)
            for front in range(0, before, outer_size):
                for back in range(0, after, inner_size):
                    block = blocks[front:front + outer_size, :, back:back + inner_size]
                    quotients, remainders = np.divmod(block, denominator)
                    integral = np.einsum("ij,kjl->kil", weights, quotients)
                    remainder = np.einsum("ij,kjl->kil", weights, remainders)
                    np.floor_divide(remainder, denominator, out=remainder)
                    np.add(integral, remainder, out=block)
        before *= length
    return bits


def reference_coefficient(power, target):
    """Slow independent exact formula, for regression tests."""
    from itertools import product

    value = Fraction(0)
    for monomial in product(*(range(k + 1) for k in target)):
        weight = Fraction(1)
        for size, k, j in zip(power.shape, target, monomial):
            weight *= Fraction(comb(k, j), comb(size - 1, j))
        value += int(power[monomial]) * weight
    return value


def self_test():
    from itertools import product
    from random import Random

    rng = Random(20261220)
    for shape, mag, cells in [((7,), 17, 5), ((3, 4, 5), 89, 13),
                              ((4, 5, 3), 1 << 62, 14), ((4, 3, 1, 5), 33, 7)]:
        power = np.array([rng.randrange(-mag, mag)
                          for _ in range(int(np.prod(shape)))], dtype=np.int64).reshape(shape)
        lower = power.copy()
        bits = power_to_bernstein_lower_inplace(lower, chunk_cells=cells)
        assert bits <= 0
        for k in product(*(range(n) for n in shape)):
            assert int(lower[k]) * (1 << -bits) <= reference_coefficient(power, k)
        print("PASS exact reference", shape, "grid exponent", bits)

    # The old product guard exceeds int64 on these eight axes, while
    # each one-axis remainder dot stays within the checked integer range.
    degrees = (14, 14, 13, 11, 9, 7, 3, 15)
    for degree in degrees:
        _, denominator, row_sum = axis_weights(degree)
        assert denominator * (degree + 1) == row_sum
    print("PASS per-axis range check for tangent degrees", degrees)


def check_a1_tensor():
    """Replay selected exact Bernstein coefficients of the real A1 polynomial."""
    from a1_diagonal_lower import build_diagonal

    poly = build_diagonal(7, 907, 200)
    degrees = tuple(max(values) for values in zip(*poly.d))
    data = np.zeros(tuple(d + 1 for d in degrees), dtype=np.int64)
    initial_bits = 24
    for exponents, value in poly.d.items():
        scaled = value << initial_bits
        if abs(scaled) > INT64_MAX:
            raise OverflowError("A1 power input exceeds the selected grid")
        data[exponents] = scaled
    bits = power_to_bernstein_lower_inplace(data, bits=initial_bits)
    probe_indices = [(0,) * 8, degrees]
    probe_indices.extend(tuple(d // q for d in degrees) for q in (2, 3, 4))
    probe_indices.extend(tuple((d * (i + offset + 1)) % (d + 1)
                               for i, d in enumerate(degrees))
                         for offset in range(8))
    gap = Fraction(0)
    for target in probe_indices:
        numerators = [
            [comb(d - j, k - j) if j <= k else 0 for j in range(d + 1)]
            for d, k in zip(degrees, target)
        ]
        num = 0
        for exponents, coef in poly.d.items():
            term = coef
            for weights, j in zip(numerators, exponents):
                term *= weights[j]
                if not term:
                    break
            num += term
        den = 1
        for d, k in zip(degrees, target):
            den *= comb(d, k)
        exact = Fraction(num, den)
        lower = Fraction(int(data[target])) / Fraction(2)**bits
        assert lower <= exact
        gap = max(gap, exact - lower)
    print("PASS A1 coefficient checks", data.size, len(probe_indices),
          "grid exponent", bits, "largest probe gap", float(gap))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--a1", action="store_true", help="include the full A1 tensor")
    args = parser.parse_args()
    self_test()
    if args.a1:
        check_a1_tensor()
