# Welfare guarantees in bilateral trade

Computer-assisted results on Saurav Bellam’s [Conjecture 8 (Appendix B)](https://arxiv.org/html/2612.03036v2#A2) and related sharp welfare guarantees for buyer-offering with a reserve.

## Results at a glance

| Seller costs allowed | Sharp welfare guarantee | Status and evidence |
| --- | ---: | --- |
| 3 | 84.96333061% | **Proved.** Matches Bellam’s three-point benchmark. [Proof](PROOF.md) · [Independent audit](AUDIT.md) |
| 4 | 83.79155771% | **Proved.** The proposed four-point benchmark is too high. [Sharp result](four-cost/SHARP.md) |
| 5 | 83.06523464% | **Proved.** [Proof and replays](five-cost/README.md) |
| 6 | 82.57552397% | **Proved.** [Proof and replays](six-cost/README.md) |
| 7 | ≤82.22452768680556% | **Partial.** The equal-profit family minimum is certified, but other ordered profiles have not yet been fully excluded. [Status and replays](seven-cost/README.md) |
| No support restriction | 80.1503735134186% | **Proved.** [Sharp theorem](continuous/global/README.md) · [Extremizer classification](continuous/global/CLASSIFICATION.md) |

Decimals summarize the theorems; the linked proofs define the exact constants. The seven-cost number is an upper bound rounded **up**, not an established sharp guarantee. This table is an index of the main results, not a list of every known finite case.

The benchmark in Conjecture 8 [fails for every finite number of costs from four onward](ALL-K.md). That separation by itself does not identify the corrected sharp guarantees.

## What is being measured?

Seller costs and buyer values are independent and nonnegative, with finite means and positive expected first-best welfare. For each pair of distributions, choose the deterministic reserve that gives the best expected welfare, then take the worst case over distribution pairs. Welfare is the value of the final owner, including the seller when no trade occurs. The ratio is not profit, trade probability, or gains-from-trade divided by first-best gains-from-trade. The linked statements specify the buyer tie convention; attainment and uniqueness statements use adverse welfare ties unless otherwise stated.

## Finite-support structure

- **Convergence rate:** The finite-support guarantee satisfies `γₖ = Γ + C/k + o(1/k)`, where `0.14064679549108666 < C < 0.14064679549108667`. [Proof and numerical replays](continuous/rate/README.md). This is not an explicit finite-`k` error bound.
- **Strict ordering and eventual form:** [Each additional seller cost strictly lowers the sharp guarantee](continuous/ADJACENT.md); [no finite seller attains the unrestricted minimum](continuous/FINITE-STRICT.md). For [all sufficiently large support sizes](continuous/rate/THEOREM.md), attaining sellers have equal high-buyer profits at positive costs. No effective starting integer is proved.
- **How many buyer values are needed?** At the joint worst case the minima are **2, 3, 5, 9, 17** for two through six seller costs, and the formula `1 + 2^(k−2)` holds for all sufficiently large `k`. [Statement and audit](continuous/rate/BUYER-AUDIT.md). This is not the separate [support bound for a fixed seller](finite-support/THEOREM.md).

## Review and reproduce

- [Reviewer guide](REVIEW.md): pick a result, find the proof, and run its checkers.
- [Research map](RESEARCH-MAP.md): older bounds, structural lemmas and supporting notes.
- [Lean scope](lean/README.md): Lean checks the analytic premises of the three-cost proof and the sharpness of its analytic test, **not** the end-to-end economic reduction.

The proofs and code have AI assistance and independent computational replays. They have not been externally peer-reviewed.
