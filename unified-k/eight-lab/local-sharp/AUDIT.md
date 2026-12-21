# Independent audit of the local exact isolation

## Result

The checker certifies a positive Hessian for the actual adverse-tie odds on the closed radius-$10^{-5}$ cube in the merged-hazard and radius chart. The radius-$10^{-58}$ cube contains the unique stationary point there; its chart image lies strictly inside the previously certified A2 box (and the two local value enclosures agree). No localization or lower bound for an exterior or off-diagonal profile is established.

The analytic reductions reviewed were:

1. The seller law and reserve semantics are those of [TRUE-RADIAL §§1–2](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/TRUE-RADIAL.md). Matching prefix indices shows $P_i/P_j$ in the compressed recursion is the running product of precisely the hazards above rank $j$ up to $i$. The child auxiliary coordinate is $a_j(P_i/P_j)(1-t)$, not that expression plus the child's own hazard. The root-child contact is exact as a rational identity. A zero edge is skipped only at that contact; the survival product must still include the skipped rank before deeper edges, as in the source.
2. Products and positive reciprocals in interval arithmetic are outward even when other quantities and their derivatives change sign. For $u>0$, $(1/u)'=-u'/u^2$ and $\partial_{ij}(1/u)=2(\partial_i u)(\partial_j u)/u^3-(\partial_{ij}u)/u^2$; the product rule has both mixed cross terms. Constants and input chart transformations get the proper chain rule. Directed intervals enclose the real symmetric Hessian even though interval endpoints themselves need not form a symmetric matrix. The Gershgorin row estimate and invertible congruence give the stated Euclidean lower floor.
3. Uniform directed bounds on $I-P\nabla^2K$ control the sup-norm Lipschitz constant, and the displacement test controls the entire inner image. Nonsingularity of $P$ converts the fixed-point statement into stationarity; positivity over the larger cube supplies its uniqueness and minimum. The code works with $K$, not a scaled residual or $F$.
4. The quadratic lower model accounts for the fact that the rational probe is not the stationary point. The upper center bound is legitimate by convexity and existence. The odds endpoints are positive, so the increasing transform preserves the value enclosures. With positive rational clearing factors the stationarity equations have no extraneous solutions in the isolating box.

## Replays

On Python 3.12.16 both local scripts exited 0. SHA-256 of their UTF-8 text with LF endings:

~~~text
c54136f98692e1421a6c8688bef1c5e57b9c597fbf9bb9ad157f1761033a1f6b  verify_local_sharp.py
940446ffe38b48177453dcf8a015e261bcfc82fe92938ec4256ad5afe131b8c6  audit_local_sharp.py
~~~

The second script's independently coded exact Fraction Taylor evaluator starts in money coordinates: explicit seller masses, cutoffs, buyer node weights, benchmark, and loss. It does not use the compressed subtree recursion and checks first and second directional derivatives via a formal indeterminate to degree 2, without finite differences. Each comparison produced 65 nodes including the high buyer. Of 48 comparisons, 36 basis/pair-sum directions at one rational point determine all derivative components; eight use unrelated, unsorted physical hazard vectors and signed directions; four compare exact point derivatives against the production intervals over the entire outer cube. These samples check formulas, not all-box coverage, which is supplied only by the directed interval evaluation.

The same audit rechecks the explicit rational Hessian floor, contraction/displacement constants, center-to-minimum value enclosures, the A2 chart overlap, and the strict separation from the exact rounded monetary witness using its own money-coordinate evaluator. It treats the pinned economic tree identity as mathematical input rather than a general verification of other seller families or tie rules. Later proof files must cite this result with its local scope.
