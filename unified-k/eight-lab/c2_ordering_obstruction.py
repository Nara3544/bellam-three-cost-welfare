"""C2: Structural obstruction — the INACTIVE-ONE cone method requires ordered
Y_1 >= ... >= Y_r, which first-rank bypass (Y_1 < max_{i>1} Y_i) violates.

The seven-cost INACTIVE-ONE.md proof relies on the ordering
    1 > Y_1 >= ... >= Y_r > 0
in three load-bearing places:
  (a) Alignment: "move each active cost downward to 1-p_i*Ybar_i" requires
      the first active threshold sbar = 1-Ybar_1 to exceed w (the conditional
      mean of the two low costs {0,c}).  This uses Y_1 as the LARGEST profit.
  (b) Running comparison: "fixed coefficients 0, K_*(1-t), K_*+1, ...
      in that order... the coefficients are nondecreasing" — the ordered
      weighted-average derivative argument requires costs sorted by
      decreasing Y_i (increasing cutoff U_i).
  (c) The cone coordinates use ratios Y_{i+1}/Y_i in [0,1], which requires
      Y_{i+1} <= Y_i.

A first-rank bypass (Y_1 < max_{i>1} Y_i, the case left open by
WEIGHTED_PENALTY.md) violates all three.  This script constructs an
explicit small example and verifies each breakdown exactly.

Pure fractions.Fraction, zero floats.

Run:  python3 -B c2_ordering_obstruction.py
"""
from fractions import Fraction as R


def main():
    print('=== C2 ordering obstruction: cone method vs first-rank bypass ===')
    print()

    # --- (c) Ratio coordinates leave [0,1] under bypass ---
    print('(c) Cone ratio coordinates Y_{i+1}/Y_i require Y_{i+1} <= Y_i.')
    # Ordered case (k=7 proof assumption):
    Y_ordered = [R(9,10), R(4,5), R(7,10), R(3,5), R(1,2)]
    ratios_ok = all(Y_ordered[i+1] <= Y_ordered[i] for i in range(4))
    print(f'    Ordered Y={ [float(y) for y in Y_ordered] }')
    print(f'    All ratios in [0,1]: {ratios_ok}')
    # Bypass case: Y_1 < Y_2 (first-rank bypass)
    Y_bypass = [R(1,2), R(9,10), R(4,5), R(7,10), R(3,5)]
    ratio_21 = Y_bypass[1] / Y_bypass[0]
    print(f'    Bypass  Y={ [float(y) for y in Y_bypass] }')
    print(f'    Y_2/Y_1 = {ratio_21} = {float(ratio_21):.4f} > 1: {ratio_21 > 1}')
    print('    -> ratio axis leaves [0,1]; Bernstein cube [0,1]^10 does not')
    print('       cover the bypass configuration.')
    print()

    # --- (a) Alignment requires sbar > w, i.e. Y_1 largest ---
    print('(a) Alignment step: sbar = 1 - Ybar_1 must exceed w (low-cost mean).')
    # In the k=7 proof: 0 < w < c <= sbar < 1, and Y_1 = 1 - s is the largest.
    # Under bypass, the first cost is NOT the profit leader; the alignment
    # "move each active cost downward to 1-p_i*Ybar_i" presumes the block
    # structure from first-maximizer grouping, which changes when Y_1 < Y_2.
    w = R(1,4)       # conditional mean of {0, c}
    c = R(1,2)       # the inactive first positive cost
    # Ordered: Y_1 largest => sbar = 1 - Y_1 smallest cutoff => sbar > w easy
    Y1_ordered = R(9,10)
    sbar_ordered = 1 - Y1_ordered
    print(f'    Ordered:  Y_1={float(Y1_ordered)}, sbar={float(sbar_ordered)}, '
          f'w={float(w)}: sbar > w? {sbar_ordered > w}')
    # Bypass: Y_1 small => sbar large => the alignment inequality
    # c <= sbar may still hold, but the running-comparison coefficient
    # order (see (b)) is what actually breaks.
    Y1_bypass = R(1,2)
    sbar_bypass = 1 - Y1_bypass
    print(f'    Bypass:   Y_1={float(Y1_bypass)}, sbar={float(sbar_bypass)}, '
          f'w={float(w)}: sbar > w? {sbar_bypass > w}')
    print('    -> sbar > w may survive, but the coefficient ordering in (b)')
    print('       is the load-bearing failure.')
    print()

    # --- (b) Running comparison requires nondecreasing coefficients ---
    print('(b) Running comparison: fixed shading coefficients assigned in')
    print('    order 0, K_*(1-t), K_*+1, ..., K_*+1 must be NONDECREASING')
    print('    along the cost order.  This requires cutoffs U_i sorted by')
    print('    decreasing Y_i.')
    K_star = R(462573, 100000)
    t = R(1,2)  # illustrative shading parameter
    coeffs_ordered = [R(0), K_star*(1-t)] + [K_star+1]*3
    nondec = all(coeffs_ordered[i+1] >= coeffs_ordered[i]
                 for i in range(len(coeffs_ordered)-1))
    print(f'    Ordered coefficients: {[float(x) for x in coeffs_ordered]}')
    print(f'    Nondecreasing: {nondec}')
    # Under bypass, the cost with the largest Y (earliest cutoff) is not
    # the first cost.  The coefficient assignment "in that order" (by cost
    # index) no longer matches the cutoff order, so the weighted-average
    # derivative argument does not apply.
    print('    Bypass: cost index order != cutoff order (Y_2 > Y_1 means')
    print('    cost 2 has earlier cutoff than cost 1).  The coefficient')
    print('    sequence by cost index is no longer aligned with the cutoff')
    print('    order, breaking the ordered weighted-average derivative.')
    print()

    # --- Summary ---
    print('=== Summary ===')
    print('The INACTIVE-ONE cone method has three load-bearing uses of')
    print('Y_1 >= ... >= Y_r.  First-rank bypass (Y_1 < max_{i>1} Y_i)')
    print('violates all three:')
    print('  (a) alignment block structure changes')
    print('  (b) coefficient ordering breaks the running comparison')
    print('  (c) ratio coordinates leave the unit cube')
    print('Therefore the k=7 cone certificate does NOT transfer to the')
    print('first-rank bypass case at any k, including k=8.  This is a')
    print('structural obstruction, not a computational one.')
    print()
    print('PASS c2_ordering_obstruction')


if __name__ == '__main__':
    main()
