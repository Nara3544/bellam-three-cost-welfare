# Seven seller costs: current proof status

**The sharp seven-cost guarantee is not yet proved.** The equal-profit family minimum is exact and independently replayed; it supplies an upper bound for the unrestricted seven-cost problem. A remaining ordered branch still needs a global proof that it cannot do worse.

## What is certified

| Result | Evidence |
| --- | --- |
| All-active bypass excluded | [Derivation and exact replay](BYPASS.md) · [Independent audit](BYPASS-AUDIT.md) |
| Inactivity branches excluded at the stated comparison cutoff | [Exactly one inactive term](INACTIVE-ONE.md) · [Independent analytic/code audit](INACTIVE-ONE-AUDIT.md) · [Two or more inactive terms](INACTIVE-MULTIPLE.md) |
| Unique minimum **within the equal-profit family** | [Global family proof and replay commands](DIAGONAL.md) · [Independent replay and audit](DIAGONAL-AUDIT.md) |

The family minimum lies strictly between
`0.82224527686805553773532258562829601032781477292846` and
`0.82224527686805553773532258562829601032781477292847`.
Separately, a [fully rational witness](upper.py) gives a slightly weaker upper bound; [audit](BYPASS-AUDIT.md) reproduces it with direct reserve probes. Neither witness proves the matching unrestricted lower bound.

## Review order

1. Read [the bypass proof](BYPASS.md) for the normalized comparison and the exclusion cutoff.
2. Check the [single](INACTIVE-ONE.md) and [multiple](INACTIVE-MULTIPLE.md) inactivity reductions and their commands.
3. Use [the family proof](DIAGONAL.md#replay) to reproduce the family localization, uniqueness and numerical enclosure.
4. Treat global localization of the remaining all-active ordered case as open. A local transfer or a successful numerical search is not a substitute.

[Back to all results](../README.md)
