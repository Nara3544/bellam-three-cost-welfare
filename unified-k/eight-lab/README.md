# Eight seller costs: solved sharp value

**Current result.** In the adverse welfare tie convention, the unrestricted sharp welfare guarantee over independent, nonnegative buyer and seller values with finite means and positive first-best welfare, with at most eight seller costs, is approximately **81.9612280863820374%**.

The exact value is an algebraically isolated stationary root, with a strict 55-decimal rational enclosure. See [the complete sharp theorem, model, and independent handoff](order-split-witness-cap/README.md). The infimum transfers to other well-defined profit-maximizing tie rules by perturbation, not the adverse-tie equality classification.

## Verification chain (read in this order)

| Step | Proof and replay |
| --- | --- |
| Unrestricted to equal-profit staircase, including all inactive cases and first drops | [Sharp witness-cap reduction](order-split-witness-cap/README.md) · [audit](order-split-witness-cap/AUDIT.md) · [30-slice transcript](order-split-witness-cap/TRANSCRIPT.md) |
| Necessary candidate domain at the actual witness cap | [Sharp candidate domain](sharp-candidate-domain/SHARP_CANDIDATE_DOMAIN.md) |
| Global stationary localization in the diagonal family | [Sharp diagonal theorem](sharp-diagonal/SHARP_DIAGONAL.md) |
| Algebraic isolation and rational enclosure | [Local sharp certificate](local-sharp/README.md) |
| Composition, dependency scope, and tie qualifications | [Independent handoff](order-split-witness-cap/INDEPENDENT_HANDOFF.md) |

The exact replays use pinned analytic dependencies and directed or rational arithmetic as specified in their individual documents. They are not an end-to-end Lean verification or external peer review.

## Historical research (not the final proof)

The [original lab log](https://github.com/Nara3544/bellam-three-cost-welfare/blob/876676911a99c4e5d07ddb90aa414b27a8cafa28/unified-k/eight-lab/README.md) contains the older partial bounds, unsuccessful majorants, centered-box tests, and their commands. The [completed intermediate milestone](diagonal-milestone/DIAGONAL_MILESTONE.md) established a lower bound but not the sharp value by itself. The current theorem replaces the earlier milestone as the headline result; none of the underlying source files or historical proofs have been removed.

For ongoing work on larger support sizes see [the nine-cost status](../nine-lab/README.md) and [the unified proof map](../README.md).
