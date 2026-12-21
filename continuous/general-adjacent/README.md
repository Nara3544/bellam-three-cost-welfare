# Adjacent swaps at arbitrary upper depth and on fine hazard meshes

This adds an exact local rearrangement principle for equal-profit threshold-tree diagonals. It is distinct from an unrestricted welfare guarantee or a proof of global diagonal optimality.

1. [GENERAL_ADJACENT.md](GENERAL_ADJACENT.md): once the lower-prefix function meets the displayed third-curvature condition, the swapped pair's score loss in all higher branches is bounded by a **single** scalar amount independent of the number and depth of those branches. The exact relation is a convex combination; arbitrarily many higher hazards do not multiply the interface error. All hypotheses needed for the virtual comparison, activation, a strict swap, and an equality-direction limit are included.
2. [FINE_MESH_CURVATURE_REFINED.md](FINE_MESH_CURVATURE_REFINED.md): the lower-prefix third curvature is proved analytically for any number of hazards under explicit fineness, sum and radial bounds. No floating scan, interval subdivision, or unknown constants enter its proof.
3. [FINE_MESH_BRIDGE.md](FINE_MESH_BRIDGE.md): explicit physical-coordinate conditions imply a strictly ordered interior minimizing diagonal. The existing eventual-mesh convergence ensures eventual applicability, offering a different proof of the already-known qualitative hazard ordering, not a new effective onset or mass-order result.

Run `python3 -B verify_general_adjacent.py` with assertions enabled to replay exact rational identities at 480 pair-interface inputs and the 120 full-tree comparisons; sampled signs are not part of the analytic proof. In particular, the general adjacent lemma asserts no positivity of the lower-prefix third derivative outside the explicit available domain.
