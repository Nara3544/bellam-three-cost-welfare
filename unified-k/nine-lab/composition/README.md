# Nine seller costs: composition of the case exclusions

**Status: all cases are covered and the composition was audited twice by AI
agents (§6).** Every step is
computer-assisted or conditional on the inherited statements listed in §4.
All reviews so far were made by AI systems. There is no formal proof and no
external peer review.

## 1. Statement

In the adverse-tie model of the
[eight-cost note](../../eight-lab/order-split-witness-cap/README.md) §1, let
γ_9 be the worst-case guarantee with at most nine seller costs and τ_D^(9) the
minimum over the true nine-cost equal-profit staircase family. Relative to §4,

    γ_9 = τ_D^(9) = F(z9),

    0.8175668239069014854613409629559547932914478684938624341724290736013254
      <= γ_9 <=
    0.8175668239069014854613409629559547932914478684938624341724290736013255.

z9 is the isolated root of [local-sharp](../local-sharp/NINE_LOCAL.md). These
are enclosure endpoints. Uniqueness of the unrestricted minimizer is not
claimed.

## 2. Cap and attainment

T=448146/100000. The exact feasible [nine-cost witness](../../breaker/verify_witnesses_k8_9_10.py)
gives, with U₉=817566823906909671/10^18,

    γ_9 < U₉ < T/(1+T) < 204903/250000 < γ_8.

The last inequality is the [eight-cost theorem](../../eight-lab/order-split-witness-cap/README.md). Hence γ_9<γ_8, so an attaining adverse pair exists with exactly nine costs
of positive mass, least cost zero, one canonical high buyer at 1 above all
costs, and high score exactly one at the actual odds K=γ_9/(1−γ_9)<T.
All cases below concern this one pair at this K.

## 3. Cases

Let j be the number of inactive (zero-score) positive ranks at K. There are
eight positive ranks, and the inactive ones are the first j by nesting.

| j | live ranks | Conclusion | Source | Cap used |
|---:|---:|---|---|---|
| 8 | 0 | high score 0, not 1 | [general-inactive-transfer](../general-inactive-transfer/README.md) | none |
| 4–7 | 4–1 | excluded | [general-inactive-transfer](../general-inactive-transfer/README.md) §2 | T |
| 3 | 5 | excluded | [five-live-transfer](../five-live-transfer/README.md) | T |
| 2 | 6 | excluded | [order-dual-cover](../../general-lab/order-dual-cover/README.md) with [self-bound](../../general-lab/self-bound/README.md) (3) | T |
| 1 | 7 | excluded | [one-inactive](../one-inactive/K9_ONE_INACTIVE.md); second route [single-all](../../general-lab/single-all/README.md) | T |
| 0 | 8 | all positive profits equal | [order-bridge](../../general-lab/order-bridge/README.md), then [drop-uniform](../../general-lab/drop-uniform/COMPLETE.md) | 91/20, then T |

So j=0 and the seller is a nine-cost staircase with common profit x∈(0,1).
[ACTIVE_REDUCTION](../../wave3/teamB_localization/ACTIVE_REDUCTION.md) step 4
gives B_9=K·L_9 with L_9>0, hence γ_9≥τ_D^(9). Every staircase with its
threshold-tree buyer is an admissible instance, hence γ_9≤τ_D^(9).
[k9-middle](../k9-middle/README.md) identifies every minimizing staircase with
z9 and gives the enclosure.

### Points that need a reason

- **Conditions for j=2.** [order-dual-cover](../../general-lab/order-dual-cover/README.md)
  §1.1 derives them for the attaining pair.
- **Full activation.** order-bridge §5 calls j=1 and j=2 open. The rows j=1 and
  j=2 above now supply them, so its hypothesis holds.
- **Two-sided stationarity in ORDER_ROWS** (Z_b=C_b in the split-base audit).
  Freeze the maximising tree of the attaining pair and move one hazard both
  ways. The frozen score is at most the canonical score, which is at most 1 at
  the odds K for every admissible seller, and it equals 1 at the start. It is
  differentiable along the motion, because zero gaps stay zero. So its
  derivative is zero.
- **A minimizing staircase exists.** The attaining seller is itself a staircase
  with hazards in (0,1) and x∈(0,1), and no staircase has a value below γ_9.
  [FAMILY-INTERIOR](../../../continuous/rate/FAMILY-INTERIOR.md) proves existence
  separately.
- **Arithmetic for j=0.** Objections O3 and O4 in
  [original-split](../../general-lab/original-split/OBJECTIONS.md) concern the
  older program in wave3. The two covers used here have outward one-ulp
  rounding, start-up checks of the arithmetic, and archived counts for all 30
  slices.

The first strict drop in the case j=0 has a second cover at the wider cap
91/20, in [all-finite-active-replay](../../all-finite-active-replay/).

## 4. What is inherited

1. The canonical buyer theorem, attainment and high equality
   ([THEOREM](../../../finite-support/THEOREM.md),
   [ADJACENT](../../../continuous/ADJACENT.md) §§1–2).
2. The exact eight-cost guarantee, with its own chain down to seven costs.
3. For j≥2, the block alignment, the low-cost AM–GM bound and the score cap K+1
   (general-inactive-transfer §1, with
   [PREFIX_REDUCTION](../../prover/PREFIX_REDUCTION.md)).
4. For j≥1, [LIVE_BLOCK](../../wave3/teamB_localization/LIVE_BLOCK.md) and
   [BLOCK_TRANSFER](../../wave3/teamB_localization/BLOCK_TRANSFER.md) (f₀>69/200).
5. For j=4–7 the closed eight-cost cubes with at most four live ranks. For j=3
   the one with five, and FIVE_CONTACT, SPARSE_FLOW, GEOMETRIC_WEIGHT,
   QUADRATIC, PREFIX_FLOW, THREE_LIVE and BYPASS_PRICE.
6. For j=1, INACTIVE_STATIONARY, INACTIVE_BYPASS, STRICT_RECORD, SHARED_RECORD,
   FINITE_GAIN, WEIGHTED_PENALTY with the tied-first-child correction, and the
   RECORD lemmas.
7. For j=0, EXPOSURE, TERMINAL_GLOBAL, TAIL_MOTION, TOP_CONTACT, FIRST_GLOBAL,
   TOP_FLOOR, SPLIT_JOINT, UNIFORM and FULL_ORDER, then ORDER_ROWS and
   ORDER_SPLIT. The [rows audit](../../general-lab/rows-audit/README.md), the
   [sharpenings audit](../../general-lab/sharpenings/README.md) and the
   [split-base audit](../../general-lab/split-base-audit/README.md) re-derive
   the last two under FULL_ORDER. The final step uses
   [DIAGONAL_TELESCOPING](../../prover/DIAGONAL_TELESCOPING.md).
8. For the staircase minimum, statements I1–I5 of k9-middle, with
   [TRUE-RADIAL](../../../continuous/rate/TRUE-RADIAL.md) for the value formula and
   [FAMILY-INTERIOR](../../../continuous/rate/FAMILY-INTERIOR.md) behind I1.
9. IEEE binary64 arithmetic as stated by each program.

## 5. Check

`python3 check.py` verifies the exact comparisons in §2, that the case list
covers j=0,…,8, and that the cited files exist. It does not rerun any cover.

## 6. Audit

The first [composition audit](../composition-audit/README.md) marked j=2, j=0 and
the final step as incomplete, because their conditions had no stated reason. The
points in §3 and the longer list in §4 were added in answer. A
[second audit](../composition-audit-2/README.md) re-derived those additions and
found no gap in the composition. It did not re-derive the inherited lemmas or
rerun a cover. A [lemma audit](../lemma-audit/README.md)
covers four notes behind j=0 that had no separate review: TOP_CONTACT,
PREFIX_INTEGRAL, ADJACENT_MARGIN and part of DIAGONAL_TELESCOPING.
ORDER_ROWS calls uniform positivity open. The composition does
not use it: the covers for j=0 replace it.
