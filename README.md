# Welfare guarantees in bilateral trade

**Research update** — [Finite-support uniqueness for all k ≥ 2](finite-uniqueness/README.md) includes two proof candidates, reproduction instructions and three AI audit reports. Earlier results follow below.

Computer-assisted results on Saurav Bellam’s [Conjecture 8 (Appendix B)](https://arxiv.org/html/2612.03036v2#A2) and related sharp welfare guarantees for buyer-offering with a reserve.

## Current status: welfare guarantees

| Seller costs allowed | Welfare guarantee (% of first-best welfare) | Status and evidence |
| --- | ---: | --- |
| 3 | 84.96333061% | **Proved.** Matches Bellam’s three-point benchmark. [Proof](PROOF.md) · [Independent audit](AUDIT.md) |
| 4 | 83.79155771% | **Proved.** The proposed four-point benchmark is too high. [Sharp result](four-cost/SHARP.md) |
| 5 | 83.06523464% | **Proved.** [Proof and replays](five-cost/README.md) |
| 6 | 82.57552397% | **Proved.** [Proof and replays](six-cost/README.md) |
| 7 | 82.22452768680555% | **Proved.** [Sharp result and replays](seven-cost/README.md) |
| 8 | 81.9612280863820374% | **Proved (computer-assisted).** [Sharp unrestricted result and independent handoff](unified-k/eight-lab/order-split-witness-cap/README.md) |
| General distributions | 80.1503735134186% | **Proved.** [Sharp theorem](continuous/global/README.md) · [Extremizer classification](continuous/global/CLASSIFICATION.md) |

Decimals summarize the theorems; the linked proofs define the exact constants. The finite rows mean **at most** the indicated number of seller costs. For two costs, see [Bellam’s original result](https://arxiv.org/html/2612.03036v2#S3.SS2).

**What this resolves about Conjecture 8.** The proposed value $\rho_3$ is the welfare guarantee for three costs. For every finite $k \ge 4$, the proposed value $\rho_k$ is [strictly above the welfare guarantee](ALL-K.md). For general distributions the welfare guarantee equals $\rho^*$, the value of the example in [Theorem 5 and Section 5](https://arxiv.org/html/2612.03036v2#S5). Refuting the proposed finite benchmark does not, by itself, determine its replacement.

**What remains open here.** The individual sharp finite values for $k\ge10$ remain open. For nine costs, a [computer-assisted argument](unified-k/nine-lab/composition/README.md) gives 81.756682390690148%, relative to the inherited lemmas it lists. It has been checked by AI audits only, so it is not yet in the table above. The [strict diagonal ordering theorem](continuous/general-adjacent/full-finite-order/README.md) covers every $k\ge8$ within that family; it does not settle unrestricted reduction or the minimizing value for larger sizes.

## What is being measured?

Seller costs and buyer values are independent and nonnegative, with finite means and positive expected first-best welfare. For each pair of distributions, choose the deterministic reserve that gives the best expected welfare, then take the worst case over distribution pairs. Following Section 2, we compare expected welfare $W_r(F,G)$ to first-best welfare $W^*(F,G)$. The final owner's value counts toward welfare, including the seller's cost when no trade occurs. The ratio is not profit, trade probability, or gains-from-trade divided by first-best gains-from-trade. The linked statements specify the buyer tie convention; attainment and uniqueness statements break ties against welfare unless otherwise stated.

## Finite-support structure

- **Convergence rate:** The finite-support guarantee satisfies `γₖ = Γ + C/k + o(1/k)`, where `0.14064679549108666 < C < 0.14064679549108667`. [Proof and numerical replays](continuous/rate/README.md). This is not an explicit finite-`k` error bound.
- **Sharper asymptotics:** [Second-order coefficient and cubic remainder](continuous/rate/CUBIC-REMAINDER.md) refine the leading expansion; no explicit all-$k$ error constant is asserted.
- **Strict ordering and eventual form:** [Each additional seller cost strictly lowers the sharp guarantee](continuous/ADJACENT.md); [no finite seller attains the unrestricted minimum](continuous/FINITE-STRICT.md). For [all sufficiently large support sizes](continuous/rate/THEOREM.md), attaining sellers have equal high-buyer profits at positive costs. No effective starting integer for the full unrestricted staircase theorem is proved. Separately, for minimizing diagonal tuples, [strict positive-rank hazard and mass order](continuous/general-adjacent/full-finite-order/README.md) is effective for every $k\ge8$.
- **How many buyer values are needed?** At the joint worst case the minima are **2, 3, 5, 9, 17, 33** for two through seven seller costs, and the formula `1 + 2^(k−2)` holds for all sufficiently large `k`. [Statement and audit through six costs](continuous/rate/BUYER-AUDIT.md) · [Seven-cost result](seven-cost/SHARP.md). This is not the separate [support bound for a fixed seller](finite-support/THEOREM.md).

## Review and reproduce

- [Reviewer guide](REVIEW.md): pick a result, find the proof, and run its checkers.
- [Research map](RESEARCH-MAP.md): current proofs, reusable components, open problems and historical work.
- [Unified finite-support research](unified-k/README.md): exact vs conditional results and remaining reduction steps.
- [Lean scope](lean/README.md): Lean checks the analytic premises of the three-cost proof and the sharpness of its analytic test, **not** the end-to-end economic reduction.

The proofs and code have AI assistance and independent computational replays. They have not been externally peer-reviewed.
