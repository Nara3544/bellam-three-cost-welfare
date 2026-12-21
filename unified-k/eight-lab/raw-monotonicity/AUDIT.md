# Independent review

**Verdict.** The derivative induction and linkage to the rational box cover are valid under the hypotheses in the README. This is a finite-support threshold improvement over the baseline [UNIFORM.md](../../wave3/teamB_localization/UNIFORM.md), not a new lower bound on the welfare ratio. Both proofs pertain to equal-profit staircases; this new proof does not extend the older result for ordered sellers with nearly equal profits.

## Derivation checks

* The baseline raw recursion is in [DIAGONAL_TELESCOPING §2](../../prover/DIAGONAL_TELESCOPING.md). Divide the raw coefficient by `K`, write `E(v)/q=x(r+b)` and `M/(q K x)=D), and substitute the baseline missed-cost thresholds to get the stated recursion. The child shifts lie in their earlier physical steps. There is no missing endpoint: the entering child has zero coefficient while the old product formulas agree. The singleton case is trivial. At activation equality, `n(0)=0` with positive derivative on every nondegenerate open step.
* The derivative signs are based on positive `D`, not on a lower bound for the unknown optimum. The dummy index pairs the child function values against oppositely ordered ratios `g_j/h_j`; the pair product is positive because both differences have the same sign. Bounding the sole negative sum by (3) gives the lower derivative estimate; the upper uses strict increase only after proving the lower. Thus there is no circularity. A continuous positive derivative on every open step gives strict global increase across joined steps.
* For the small-sum bound the two scalar estimates give `(16A²+10A)/[4(1-A)]≤33/40` at `A≤1/5`; activation gives `r≥A²/10`, and `D≥rA/5` follows separately even when `r` is arbitrarily large.
* To check the finite cover, the actual maximizing index has `a>0`, `p=a+u<A`, hence cannot be discarded by the p or a guards. Lowering the total hazard before the conditional AM–GM bound, then minimizing it exactly over the closed a interval, gives a valid lower bound for reciprocal survival even when `A_0<a`. The no-activation guard is strict on the physical domain, because `1/q-1-A>0`. For feasible boxes with `L>0`, both r and D are at least L. The ratio bounds decrease with r because the offset lower bound is no larger than A_hi. The pair-product weight upper bound follows from padding the other hazards with zero and applying Cauchy–Schwarz. The two half-boxes include all seam points.
* An independent exact rational consistency regression passed at 20 eight-cost instances and 20 twelve-cost instances, half at activation equality. It checked continuity at all covered seams and both derivative bounds at two interior points per step. These finite samples are diagnostic only.
* The true canonical identification uses the exact high-buyer interval `[s,U_m]` of the baseline Theorem 2. It does not on its own establish a passing low test or the unrestricted guarantee. The high-buyer witness also puts the eight-cost diagonal infimum below the covered odds; this last point was already within the prior uniform result.

## Exact arithmetic replays

Python 3.12.16. No numerical tolerances or floating-point operations are used in either cover. A missing leaf causes a nonzero exit. The alternative checker uses recursive traversal, a different tie-break for split axes, and cross multiplication of the final rational inequality.

| Positive hazards | Comparison odds upper bound | Strict bound | Main nodes / strict / infeasible / depth | Independent nodes / strict / infeasible / depth |
|---:|---:|---:|---:|---:|
| 7 | 24/5 | 99/100 | 14,913 / 7,288 / 169 / 27 | 14,979 / 7,333 / 157 / 27 |
| 7 | 249/50 | 9,999/10,000 | 289,233 / 144,442 / 175 / 40 | 304,003 / 151,842 / 160 / 41 |
| 11 | 204903/45097 | 99/100 | 42,381 / 21,007 / 184 / 33 | 43,949 / 21,808 / 167 / 33 |

The exact verifier is a certificate of the stated sufficient inequality, not a formalization of the human proof. In particular, choosing the stronger `99/100` auxiliary acceptance threshold at `249/50` does not close the cover; it is not claimed there. These checks do not say whether a larger comparison odds or larger support will ultimately be possible.
