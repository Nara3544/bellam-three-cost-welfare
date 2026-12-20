#!/usr/bin/env python3
"""Check the rational constants for DIAG_NEAR_FACE's transport bound."""

from fractions import Fraction as Q


def main():
    target_odds = Q(204903, 45097)
    seven_cost_floor = Q(231, 50)
    min_hazard_sum, max_hazard_sum = Q(177, 512), Q(403, 512)
    min_radius = Q(19, 1000)
    slab_width = Q(3, 50000)

    product_cap = (1 + max_hazard_sum / 7) ** 7
    gain_cap = product_cap - 1
    gain_derivative_cap = product_cap * (1 + max_hazard_sum**2 / (2 * min_radius))
    transport_cost = target_odds * (
        gain_derivative_cap + gain_cap / min_radius
    )
    odds_margin = seven_cost_floor - target_odds
    margin = odds_margin * (min_hazard_sum - slab_width) - slab_width * transport_cost
    if not (odds_margin > 0 and min_hazard_sum > slab_width and margin > 0):
        raise ArithmeticError(f"nonpositive near-face margin: {margin}")
    print(f"PASS near-face transport: a_i > {slab_width}; normalized margin > {float(margin):.9g}")


if __name__ == "__main__":
    main()
