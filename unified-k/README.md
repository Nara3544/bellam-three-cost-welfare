# Unified finite-support results

The question is whether the unrestricted sharp welfare guarantee $\gamma_k$ equals the minimum $\tau_D^{(k)}$ of the true equal-high-profit staircase family at every finite seller support size. These pages concern Bellam's true-welfare objective and specify adverse welfare tie-breaking where needed.

## Current status

| Claim | Status | Entry point |
| --- | --- | --- |
| $\gamma_k=\tau_D^{(k)}$ through eight costs | Proved under the stated audited computer-assisted chain | [Exact eight-cost result](eight-lab/order-split-witness-cap/README.md); [earlier results](../README.md) |
| $\gamma_9=\tau_D^{(9)}=0.81756682390690148\ldots$ | Computer-assisted, relative to the inherited inputs listed in the note; AI audits only | [Nine-cost composition](nine-lab/composition/README.md) |
| Individual values at ten and more costs | Open, apart from upper bounds and eventual structure | [Nine-cost status](nine-lab/README.md) |
| Strictly increasing positive-rank hazards and masses of minimizing diagonals for every $k\ge8$ | Proved, within the diagonal family only | [Count-independent theorem](../continuous/general-adjacent/full-finite-order/README.md) |
| Exclusion of a first strict high-profit drop for fully active finite candidates | All 30 arithmetic slices passed; conditional on the listed analytic inputs | [Replay, source and scope](all-finite-active-replay/ORDER_SPLIT_ALL_FINITE.md) |
| Unrestricted extremizers are eventually staircases | Proved for sufficiently large $k$; no effective starting integer for the full result | [Eventual theorem](../continuous/rate/THEOREM.md) |
| $\gamma_k=\tau_D^{(k)}$ for every finite $k$ | Open | Remaining gaps below |

## Proof architecture

1. **Finite reduction:** [prefix reduction and conditioning](prover/PREFIX_REDUCTION.md), [canonical threshold tree and telescoping](prover/DIAGONAL_TELESCOPING.md).
2. **Unrestricted structure:** rule out inactive positive ranks, bypasses and strict profit drops. At eight costs this is complete through the verified witness cap. At nine costs the [inactive transfer](nine-lab/general-inactive-transfer/README.md) and [five-live transfer](nine-lab/five-live-transfer/README.md) rule out three or more inactive positive ranks; the [one-inactive proof](nine-lab/one-inactive/K9_ONE_INACTIVE.md) excludes the singleton case; the [two-inactive cover](general-lab/order-dual-cover/README.md) excludes the last one.
3. **Diagonal structure:** [strict order for every $k\ge8$](../continuous/general-adjacent/full-finite-order/README.md), [first-hazard projection](../continuous/first-projection/FIRST_PROJECTION.md), and [compatible endpoint projection](../continuous/compatible-projection/JOINT_FIRST_TOP.md). The last projection is conditional on its stated chambers.
4. **Exact minimization:** the full diagonal minimization has been certified at eight costs; at nine costs the [diagonal value cover](nine-lab/k9-middle/README.md) identifies the global diagonal minimizer with the [isolated local root](nine-lab/local-sharp/NINE_LOCAL.md), relative to its listed inputs. The [composition note](nine-lab/composition/README.md) connects it to the unrestricted value.

## Reusable work on the unresolved reduction

- [Nonlinear inactive-prefix leakage](../continuous/general-inactive-leakage/PREFIX_LEAKAGE_STRENGTHENED.md).
- [Fixed-live collapse and quantitative mass floors](../continuous/general-inactive-collapse/README.md).
- [Earlier finite variations and conditional projection](prover/PROJECTION_AND_VARIATION.md).

## Verified upper bounds beyond eight costs

The [exact rational witnesses](breaker/verify_witnesses_k8_9_10.py) give $\gamma_9<0.817566823906909671$ and $\gamma_{10}<0.815933338994149575$. The [nine-cost local proof](nine-lab/local-sharp/NINE_LOCAL.md) improves the feasible upper bound to $\gamma_9<0.817566823906901486$. The matching nine-cost lower bound is in the [composition note](nine-lab/composition/README.md). At ten costs only the upper bound is known. The older eight-cost witness is superseded by the sharp theorem.

## Historical and negative results

The [original investigation and its reproduction commands](https://github.com/Nara3544/bellam-three-cost-welfare/blob/876676911a99c4e5d07ddb90aa414b27a8cafa28/unified-k/README.md) are preserved at a fixed commit. The [negative-results catalog](NEGATIVE_RESULTS.md) refutes several unrestricted fixed-hazard projections and single-crossing conditions, not the global staircase conjecture. The [original audit](auditor/AUDIT.md) and [proof inventory](audit/PROOF_INVENTORY.md) document the initial scope. Older numerical experiments are not independent proofs of current claims.

Use [the reviewer guide](../REVIEW.md) for reproducible checks. Source files and intermediate certificates retain their paths so that pinned dependencies, exact replays and negative results remain available.
