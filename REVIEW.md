# Independent review guide

The repository is designed to be reviewed without any conversation history. Choose the result you want to audit. The worked replay and checklist below apply only to the original three-cost proof.

## Choose what to review

- **[Eight-cost sharp unrestricted value](unified-k/eight-lab/README.md).** Audit the inactive/active structural reduction and the global diagonal localization separately; then verify that both connect to the same isolated algebraic root. Follow the 30-slice directed replay contract, not just the archived count check.
- **[Nine-cost proof status](unified-k/nine-lab/README.md).** Review the feasible upper point, local isolator, candidate conditions and inactive exclusions independently. No global sharp value is claimed.
- **[All finite counts: strict diagonal order for k ≥ 8](continuous/general-adjacent/full-finite-order/README.md).** Review the ten-cost witness, count-independent domain, child curvature transfer and physical swaps. This theorem is not unrestricted reduction.
- **[General distributions: sharp guarantee ≈80.1503735134186%](continuous/global/README.md).** Start here for the unrestricted case. For a parallel audit, have one reviewer challenge [the distribution-to-family bridge](continuous/global/BRIDGE.md), especially padding at the binding reserve and the activation endpoint; have another rerun the exact checks and audit the [family minimization](continuous/global/FAMILY.md).
- **[Finite-support leading coefficient](continuous/rate/README.md).** The lower argument covers arbitrary finite extremizers, not just equal-revenue meshes. Audit the debit for arbitrary holes and the activation crossing; then run both numerical replays.
- [Eventual exact shape of every finite optimizer](continuous/rate/THEOREM.md). Review the contact and no-drops audits separately; neither yields a finite starting threshold.
- [Earlier general-distribution lower bound of 78.7%](continuous/REVIEW.md), retained for historical reproduction; it is not the sharp guarantee.

- [Seven-cost exact guarantee](seven-cost/README.md): review the family minimization, global lower-bound coverage, and adverse equality classification separately.
- [Six-cost exact guarantee](six-cost/README.md): replay the outer reduction independently of the family minimum.
- [Five-cost exact guarantee](five-cost/README.md): audit the outer localization, local derivative certificate, diagonal telescoping, and algebraic isolation separately.
- [Four-cost sharp guarantee, counterexample, and reproduction](four-cost/REVIEW.md)
- [Hand proof for all finite k ≥ 4](ALL-K.md): confirm the exact equalizer recurrence, the same-seller mass shift, compact boundary contraction and the split improving the family itself. No computation is required.
- [Three-cost Lean proof and reproducible build](lean/README.md)
- [All finite k: finite support theorem](finite-support/THEOREM.md) and [sharpness proof](finite-support/SHARPNESS.md)

For a smaller independent first check, replay the four-cost upper witness at all reserve breakpoints before auditing its matching lower bound. The rest of this guide reviews only the original three-cost computer-assisted proof.

## Worked audit: the three-cost claim

Take independent, nonnegative seller cost and buyer value distributions with finite means and positive expected first-best welfare. Restrict the seller to three distinct costs, each with positive probability. The designer sets a deterministic minimum permissible offer; the buyer makes a profit-maximizing offer or declines to trade. The seller accepts offers at or above her cost. Welfare is the value of the final owner, including the seller's value if no trade occurs.

For each pair of distributions take the **supremum over deterministic reserves** of expected welfare divided by expected first-best welfare. Then take the **infimum over distribution pairs**. The result is exactly the three-point benchmark defined in [PROOF.md, section 1](PROOF.md#1-the-constant-as-an-infimum). The decimal 0.8496333061 is illustrative, not the exact input to any check. The upper bound in [AUDIT.md](AUDIT.md) includes an approximation argument for arbitrary buyer tie-breaking. Neither attainment for arbitrary ties nor the case of four or more costs is claimed.

## Reproduce from a clean checkout

```sh
git rev-parse HEAD
python3 --version
python3 -B verify.py
python3 -B verify_independent.py
```

Use Python 3.10+ with assertions enabled (do not use `-O` or set `PYTHONOPTIMIZE`). No packages, downloaded inputs, credentials, or network calls are used by the checkers.

- Primary checker: 40 inactive boxes and 49 active boxes, including nine boxes that reduce to the diagonal by a derivative sign. The final line is `All boxes certified.`
- Independent checker: five certificate groups with 52, 37, 53, 7, and 7 terminal boxes. Each has exact total volume 1. The formulas are derived in [SECOND_DERIVATION.md](SECOND_DERIVATION.md).

## What to audit, not just run

1. Match the normalization, welfare definition, and quantifier order against [Bellam, arXiv:2612.03036v2, Appendix B](https://arxiv.org/html/2612.03036v2#A2). The mathematical arguments and both executables are in this repository; the paper identifies the prior result and its terminology.
2. Check the lower bound from the distribution of reserves to a deterministic reserve, including the atom at the top cost and tie cases. Verify that all branches of the positive part and every endpoint of the inner supremum are covered.
3. Re-derive the certificate polynomials from the inequalities, check the sign of every canceled denominator on the actual domain, and check that the diagonal is handled by the exact benchmark instead of by numerical optimization.
4. Independently check the proof rules for the nonnegative coefficients and the recursive cube subdivisions. Any unsupported branch or failed assertion is a defect, not a numerical tolerance.
5. Re-derive the upper bound, particularly why perturbing the highest buyer value gives a limit uniform in the reserve. Separate a proof defect from a request for a stronger result.

Report findings with the commit SHA, file/section, and an exact counterexample or reproducible failure if possible. A passing run certifies the coded statements, not that the economics model has been formalized end to end in Lean. No external peer review is claimed.

