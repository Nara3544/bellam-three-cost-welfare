#!/usr/bin/env python3
"""Independent outward Decimal replay of the S < 54 extremal-domain certificate."""
import hashlib
import json
import sys
from decimal import Decimal as D, Context, ROUND_FLOOR, ROUND_CEILING
from pathlib import Path


LOW = Context(prec=46, rounding=ROUND_FLOOR)
HIGH = Context(prec=46, rounding=ROUND_CEILING)
ZERO, ONE = D(0), D(1)
SCALE = 10**12
EXPECTED_SHA = "3f3f7edd4d60df6f3401a20407627e49a1484af4d741352d8cb00478d2cbca3b"


def point(x):
    return D(x), D(x)


def add(x, y):
    return LOW.add(x[0], y[0]), HIGH.add(x[1], y[1])


def sub(x, y):
    return LOW.subtract(x[0], y[1]), HIGH.subtract(x[1], y[0])


def mul(x, y):
    return (
        min(LOW.multiply(u, v) for u in x for v in y),
        max(HIGH.multiply(u, v) for u in x for v in y),
    )


def div(x, y):
    assert y[0] > 0
    return mul(x, (LOW.divide(ONE, y[1]), HIGH.divide(ONE, y[0])))


def total(terms):
    out = point(0)
    for term in terms:
        out = add(out, term)
    return out


def log(x):
    assert x[0] > 0
    # Decimal.ln is correctly rounded with ROUND_HALF_EVEN, regardless of the
    # context rounding mode. Adjacent representable values enclose the result.
    return (
        x[0].ln(context=LOW).next_minus(context=LOW),
        x[1].ln(context=HIGH).next_plus(context=HIGH),
    )


def exp(x):
    # Decimal.exp is likewise correctly rounded with ROUND_HALF_EVEN.
    return (
        x[0].exp(context=LOW).next_minus(context=LOW),
        x[1].exp(context=HIGH).next_plus(context=HIGH),
    )


def value(i):
    # Exact here: the stored integer has far fewer than 28 digits.
    return point(D(i).scaleb(-12))


def verify(data):
    a = div(point(124), point(501))
    A = div(point(501), point(124))
    left = 54 * SCALE
    min_margin = None
    count = 0
    for U, mu, rows in data:
        assert type(U) is int and type(mu) is int and mu >= 0
        assert left < U <= 1200 * SCALE and rows
        upper, multiplier = value(U), value(mu)
        starts = [SCALE] + [row[0] for row in rows[:-1]]
        assert rows[-1][0] == U
        weight_sum = 0
        cells = []
        for ts, (te, x, r, wt) in zip(starts, rows):
            assert all(type(t) is int for t in (te, x, r, wt))
            assert SCALE <= x and wt >= 0
            assert ts < te <= U and 0 <= r <= U - ts
            weight_sum += wt
            assert weight_sum * te <= SCALE * (te - SCALE)
            p, st, en, h, X, W = map(value, (r, ts, te, te - ts, x, wt))
            if r:
                exponent = div(sub(sub(upper, st), p), p)
                assert mul(add(st, p), exp(exponent))[0] >= add(upper, A)[1]
            C = div(sub(sub(upper, st), p), mul(st, st))
            assert C[0] >= 0
            cells.append((st, en, h, X, W, C))

        area = total(
            mul(mul(h, C), sub(div(add(st, en), point(2)), point(1)))
            for st, en, h, X, W, C in cells
        )
        suffix_X = [point(0)] * (len(cells) + 1)
        suffix_CX = [point(0)] * (len(cells) + 1)
        for i in range(len(cells) - 1, -1, -1):
            _, _, h, X, _, C = cells[i]
            suffix_X[i] = add(suffix_X[i + 1], mul(h, X))
            suffix_CX[i] = add(suffix_CX[i + 1], mul(mul(h, X), C))

        # Independently evaluate each signed term using interval arithmetic.
        mixed = references = sum_W_over_X = sum_h_over_X = point(0)
        point_X = cells[0][3]
        M = point_X
        G = mul(point(-1), mul(multiplier, point_X))
        max_primitive = max(ZERO, G[1])
        for i, (_, _, h, X, W, C) in enumerate(cells):
            P = mul(h, add(W, mul(h, C)))
            cross = div(
                add(mul(W, suffix_X[i + 1]), mul(h, suffix_CX[i + 1])), X
            )
            mixed = add(mixed, add(cross, div(P, point(2))))
            sum_W_over_X = add(sum_W_over_X, div(W, X))
            sum_h_over_X = add(sum_h_over_X, div(h, X))
            M = add(M, mul(h, X))
            new_G = sub(
                add(mul(suffix_X[i + 1], sum_W_over_X),
                    mul(suffix_CX[i + 1], sum_h_over_X)),
                mul(multiplier, M),
            )
            max_primitive = max(
                max_primitive, HIGH.add(max(G[1], new_G[1]), div(P, point(4))[1])
            )
            next_X = cells[i + 1][3] if i + 1 < len(cells) else point(1)
            references = sub(references, mul(new_G, log(div(X, next_X))))
            G = new_G

        result = add(
            sub(add(sub(sub(upper, point(1)), log(upper)), area), mixed),
            mul(multiplier, sub(add(upper, A), M)),
        )
        result = add(result, references)
        val = HIGH.add(result[1], HIGH.multiply(log(add(point(1), A))[1], max_primitive))
        target = add(point(1), mul(a, value(left)))[0]
        margin = LOW.subtract(target, val)
        assert margin > 0, (left, U, margin)
        min_margin = margin if min_margin is None else min(margin, min_margin)
        left = U
        count += len(cells)

    assert left == 1200 * SCALE
    print("Independent Decimal outward replay:", len(data), "intervals,", count, "cells")
    print("Smallest independently evaluated strict margin:", min_margin)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python without -O.")
    raw = Path(sys.argv[1]).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == EXPECTED_SHA
    verify(json.loads(raw))
