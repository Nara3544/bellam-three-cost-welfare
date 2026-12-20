#!/usr/bin/env python3
"""Exact quantitative cross-checks for the B2 review of A2 and C3."""

from __future__ import annotations

from decimal import Decimal, localcontext
from fractions import Fraction as Q

import b2_exact as be


def show(label, value):
    with localcontext() as ctx:
        ctx.prec = 70
        print(label, Decimal(value.numerator) / Decimal(value.denominator))


def main():
    _seller, tau_w, K_w = be.load_witness()
    tau_lo = Q(81961228086382037407669502622480287291477010395496, 10**50)
    tau_hi = Q(81961228086382037407669502622480287291477010395497, 10**50)
    K_lo = tau_lo / (1 - tau_lo)
    K_hi = tau_hi / (1 - tau_hi)
    witness_K_lo = Q(45436146362329341, 10**16)
    witness_tau_lo = Q(819612280863820575, 10**18)

    show("A2 K lower", K_lo)
    show("A2 K upper", K_hi)
    show("witness K_w", K_w)
    show("witness K_w - A2 K lower", K_w - K_lo)
    show("A2 K upper - witness K lower", K_hi - witness_K_lo)
    show("witness tau - strict open left", tau_w - witness_tau_lo)
    assert K_w > K_lo
    assert K_hi < witness_K_lo
    assert tau_w > witness_tau_lo

    distance = Q(1, 10**6)
    gradient_bound = Q(1, 10**53) / 16
    boundary = distance * (distance / 32 - gradient_bound)
    show("A2 boundary lower bound", boundary)
    assert boundary > 0
    print("PASS exact A2 odds, strict-left, and boundary-existence cross-checks")


if __name__ == "__main__":
    main()
