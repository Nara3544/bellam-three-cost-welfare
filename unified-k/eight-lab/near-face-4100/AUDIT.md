# Independent audit of the near-face path-length refinement

The proof and checker were reviewed independently against the old $1/4500$ slab calculation and against §9 of [the pinned public transport argument](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/eight-lab/DIAG_NEAR_FACE.md#9-uniform-transport-bound-using-strict-activation). The new theorem does not use the earlier $1/4500$ numerical conclusion or the withdrawn $1/3900$ attempt.

- **Products and rank sets.** The root derivative is exactly an indicator and pays no $a_i/R$ charge. Subsequent factors satisfy the full, original derivative bound; no factorwise strengthening is presumed. Rank strictly decreases, so each subset of ranks fixes its path and contributes at most once. A path with $m$ ranks has precisely $m-1$ later factors. Product differentiation never divides by a hazard, so the limiting zero coordinate causes no singularity. The elementary-symmetric maximum follows from pairwise averaging with explicit monotone squared-deviation control. The proof uses the exact path-length weights rather than an unsupported global gradient estimate.
- **Directional transport.** Strict activation is used only at the original sub-milestone minimizer. Monotonicity of $M$ and $q$ transfers the needed one-sided bound throughout the deletion segment; it is not assumed that displaced parameters are stationary. The denominator in the AM–GM radial bound is positive on every slab. The gain-cap sum uses the minimum of two independently valid upper bounds.
- **Strict proportional claim.** A hypothetical $t_1\le A/1500$ falls below $\overline A/1500$ on its exact slab. Both terms in the normalized residual lower bound decrease with this width. The program checks strict positive margins all the way through closed slab endpoints; there is no gap between intervals and no floating-point threshold decision.

Exact replays with Python 3.12.16 and assertions enabled:

| Check | Observed |
| --- | --- |
| Pinned finite scalar gate | 2,542 retained slabs; $A\in[647/2048,959/1024]$, $31/2000<r<2/5$ |
| Pinned scalar flow gate | 13,256 retained boxes; $A\in[177/512,403/512]$, $19/1000<r\le15/64$ |
| Pinned original near-face calculation | PASS at $3/50000$ |
| Prior slab refinement | 226 slabs, PASS at $1/4500$ |
| New fixed-width refinement | 1,808 slabs; minimum lower bound rounded down to $62215946/10^{12}$ |
| New proportional refinement | 226 slabs; minimum lower bound rounded down to $827991136/10^{12}$ |

The staged checker additionally refuses to run with assertions disabled. Checker SHA-256 (LF source with final newline): bd373848ad60e29367c421665b524099183d9ee81ca0e1a6c4c5f59c4c53d688.

The slab minima are normalized residual margins, not welfare increments. This is a localizing necessary condition in the eight-cost equal-profit family, not an unrestricted theorem or external peer review.
