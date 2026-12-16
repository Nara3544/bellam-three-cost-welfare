# Welfare guarantees in bilateral trade

A computer-assisted proof of the **three-cost case** of Saurav Bellam’s Conjecture 8 ([arXiv:2612.03036v2, Appendix B](https://arxiv.org/html/2612.03036v2#A2)).

For independent, nonnegative buyer and seller values, with the seller supported on three costs, the worst-case guarantee of buyer-offering with a reserve is exactly the paper’s three-point benchmark `rho_3`, approximately **0.8496333061**. The reserve can be chosen to suit the instance. The ratio is expected welfare divided by expected first-best welfare; it is not a profit, trade probability, or fraction of gains from trade.

The proof derives the paper’s remaining inequalities and verifies their polynomial certificates over the full real parameter domain using integer arithmetic. The sharp upper bound comes from the original family, with a perturbation argument for arbitrary buyer tie-breaking. The result does not assume any rounded value for the optimum.

## Sharp unrestricted value

**[The unrestricted ratio equals the attained minimum of Bellam’s two-parameter family](continuous/global/README.md).** The sharp guarantee is approximately **80.1503735134186%**, with a [rigorous 50-decimal bracket and unique minimizing parameters](continuous/global/FAMILY.md). The computer-assisted proofs have independent replays. A [separate classification](continuous/global/CLASSIFICATION.md) describes every adverse-tie extremizing pair.

## Additional results

- **Four costs:** [strict separation from Bellam's proposed four-value family](four-cost/REVIEW.md), including independently replayable exact rational and polynomial checks. This refutes the stated benchmark. The [exact corrected four-cost guarantee](four-cost/SHARP.md) is approximately 0.83791557714657033313; the proof covers arbitrary independent buyers.
- **Five costs:** [exact sharp guarantee and replays](five-cost/README.md), approximately **0.8306523463677974859511174**. An unrestricted reduction rules out every worse seller outside the witness family. The algebraic minimum is independently isolated with a 50-decimal bracket.
- **Any finite number of costs:** [finite-support reduction](finite-support/THEOREM.md) and [sharpness](finite-support/SHARPNESS.md). For a fixed seller on k costs, at most 2^(k−1) buyer values suffice, and some sellers require that many in the adverse-welfare tie convention.
- **Three costs, Lean:** [pinned source and replay](lean/README.md). Lean verifies all analytic premises of Proposition 11 and the sharpness of the analytic test. The economic reduction in Proposition 11 is not formalized here.

- **Seven costs (partial):** [exclusion of the all-active bypass branch](seven-cost/BYPASS.md), with an independently verified rational upper witness near 0.82224527686806. This is an upper bound, not the sharp value; both [single](seven-cost/INACTIVE-ONE.md) and [multiple](seven-cost/INACTIVE-MULTIPLE.md) inactivity branches are excluded in follow-up proofs. The [equal-profit family minimum](seven-cost/DIAGONAL.md) is independently verified to 50 decimal places. Global localization of the remaining ordered branch is still open, so the unrestricted seven-cost guarantee is not yet identified.

- **Six costs:** [exact unrestricted guarantee](six-cost/README.md), approximately 0.82575523973809726388. Independent exact replays and 50-decimal enclosure.

- **All finite k ≥ 4:** [hand proof of strict separation from the original equal-loss family](ALL-K.md). The original family benchmarks are attained and strictly decrease; the individual values for k ≥ 7 are not evaluated by these results.

- **General distributions:** [79.0% lower bound with two independent certificate replays](continuous/oneparam-790/README.md), the [earlier 78.7% certificate](continuous/REVIEW.md), [a separate counterexample for the relaxed-welfare question](continuous/RELAXED.md), and [attainment of the unrestricted worst case](continuous/ATTAINMENT.md). The [exact canonical test](continuous/CANONICAL.md) works on a [finite horizon](continuous/HORIZON.md) and yields a [bounded-density optimal reserve](continuous/DENSITY.md) for each nondegenerate seller. A [worst case can be chosen with bounded supports and exactly one buyer value above the seller’s highest cost](continuous/SUPPORT.md). The exact variational characterization and certified numerical enclosure are above.

- **[No finite seller can attain the unrestricted worst case](continuous/FINITE-STRICT.md).** Every finite-$k$ guarantee is strictly above the unrestricted one. [Each increase in the allowed number of seller costs also strictly lowers the sharp guarantee](continuous/ADJACENT.md). A worst buyer is [constructible by a convergent threshold tree](continuous/TREE.md). In the one-high-type construction the high buyer [loses some gains below the seller's highest cost](continuous/SUFFIX.md), and [posts the reserve on a nontrivial terminal interval](continuous/TERMINAL.md).

- **[Equal revenue on a terminal interval](continuous/LOCAL-TAIL.md).** In a globally worst one-high-type instance, the high buyer's profit is constant in the bid on some interval ending at the largest seller cost. This determines the shape of that upper tail, not the full worst seller or the numerical guarantee.

- **[Sharp leading coefficient of the finite-support error](continuous/rate/README.md).** In the adverse-tie model, the gap between the $k$-cost guarantee and the unrestricted guarantee is $C/k+o(1/k)$, with $0.14064679549108666<C<0.14064679549108667$. The exact finite values for $k\geq5$ are not determined by this asymptotic.

- **[Exact shape of large finite optimizers](continuous/rate/THEOREM.md).** For all sufficiently large $k$, every attaining seller has equal high-buyer profits at all positive costs. The starting integer is not known from the proof.

- **[Conditional rigidity of the worst distribution](continuous/POSTING.md).** If the high buyer posts the reserve everywhere in a global one-high worst case, its seller necessarily has Bellam’s two-parameter shape. The [global bridge](continuous/global/BRIDGE.md) supplies the posting premise for this worst-case analysis.

## Independent review

[Start with the reviewer guide](REVIEW.md) for the exact claim, expected outputs, and mathematical audit checklist.

## Reproduce

Using Python 3.10+; standard library only:

```sh
python3 verify.py
python3 verify_independent.py
```

Both commands must exit successfully. They use different transformations of the polynomial certificates. [Proof](PROOF.md) · [Independent audit and upper bound](AUDIT.md).

## Status

Research note, not peer-reviewed. Written with AI assistance and cross-checked by independent AI implementations. This release is a computer-assisted proof; it is **not** an end-to-end Lean formalization. See the unrestricted theorem above for the exact variational characterization.


## Sharp buyer support

[Sharp buyer-support theorem](continuous/rate/SHARP-BUYER-SUPPORT.md) with [independent audit](continuous/rate/BUYER-AUDIT.md): the joint worst-case infimum requires at least `1 + 2^(k-2)` buyer values for `k = 2, 3, 4, 5, 6` and for all sufficiently large `k`. This is not a uniform bound for each fixed non-extremal seller, and is not proved for all remaining intermediate integers. In the adverse convention the full extremizing pair at five and at six costs is unique up to common positive scale, by the equality classification and the respective audited family minimizers.
