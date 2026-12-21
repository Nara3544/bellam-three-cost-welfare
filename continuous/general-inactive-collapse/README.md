# Inactive first-transition score and exact fixed-tree collapse

This companion strengthens the finite Bellam proof's inactive branch; it does **not** resolve the unrestricted guarantee at nine or more costs. Work in the adverse welfare tie convention at the exact attained odds, with high value one and zero bottom seller cost. Use the retained finite canonical tree and live/initial-block conventions from LIVE_BLOCK and the earlier prefix leakage proof.

Three distinct inequalities are combined without treating an upper bound as stationarity:

1. **[Score-aware prefix leakage](PREFIX_SCORE_LEAKAGE.md) (1)–(3):** a retained prefix child's score is a concave increasing ceiling in its actual level. Use the established cutoff debit from the last inactive bid inside Jensen; the resulting one-variable bounds use the same unknown sum of transition gains \(Z\). One may check the same \(Z\) by exact subdivision or a cubic test.
2. **[All-prefix transfer to first transitions](PREFIX_SCORE_LEAKAGE.md#6-a-positive-unconditional-lower-for-required-first-transitions):** incoming prefix score contracts from one generation to the next by at least the factor \(1-Qb/B\), so the known all-edge BLOCK_TRANSFER lower yields a genuine strict positive lower on first transitions. It remains useful if the upper on live gains otherwise makes the deficit zero. Positive attenuation also gives the small-inactive-mass flow chart in §8.
3. **[Fixed-live support collapse](FIXED_LIVE_COLLAPSE.md):** moving the positive inactive masses to zero weakly increases missed-cost cutoffs for every retained live rank. Keep the old live argument topology, compare at a known shorter **unrestricted** odds lower, and use old weights to unfold the collapsed recursion. This yields a separate first-transition lower with exact mean/denominator credit. In particular, for \(k=9\) the known eight-cost exact value and the rational nine-cost witness imply
   \[
       1-Q>1/148
   \]
   at any inactive attaining profile. Thus sufficiently small conditional inactive mass is now excluded **strictly** at nine costs; the floor is higher when at most seven costs survive the collapse (see the table in §6). Higher inactive mass, and the unrestricted nine-cost exact value, are still open. The conditional cap \(Q\) is \(f_0/F_\ell\), not the unconditional zero mass.

See [independent review](AUDIT.md) for checked premises and replay scope.

The proofs' premises and score normalization are written out in the linked notes. Strict positivity and cancellation are valid on tree occurrences, including repeated numerical buyer values. The floor, the old deficit lower and the collapse lower are separate lower bounds on **one** first-transition score, so combine by maximum, never addition. In particular no assumption of pointwise prefix domination after changing the probabilities is used. A shorter-diagonal lower alone never authorizes the collapse comparison.

Run `python3 -B verify_prefix_score_leakage.py` and `python3 -B verify_fixed_live_collapse.py`, without `-O`. Both use exact fractions. The reported bid/score tests are independent finite regressions, not claimed complete domain coverage. The first tool also checks exact exclusion at two relaxed aggregate diagnostic points; neither is asserted to be a physical extremizer.
