# A cancellation-reduced coupled residual and radius projection

The signed radial tree formulation writes \(Q=1/\prod(1-a_j)\), \(s_0=Q-1\), and \(E_i(t)=R_i(t)-s_0\), where \(R_i\) is the subtree contribution per unit incoming gain in the normalized threshold-tree comparison. By simple root summation, it can return both the **true residual** and its radial derivative in one tree pass:
\[
 D_K(r)=(1+r)Q+(s_0-K)A+\sum_j a_j E_{j-1}(0),\qquad
 \partial_r D_K(r)=Q+\sum_j a_j\partial_r E_{j-1}(0).
\]
No activation or ordering hypothesis is needed for this algebraic identity. It uses \(s_0\) independent of \(r\), so the derivative of the baseline term \((s_0-K)A\) vanishes exactly. This is not the older forced-majorant objective and does not assume equality- or merge-stationarity at a fixed cap.

The recurrence inside a node uses the precomputed positive quantities \(J_i,V_i,s_i,W_i\) in the cancellation-reduced derivative. For both outputs,
\[
 E_i=\frac{W_i-(K+1)V_i-(s_i+(K+1)J_i)t+\sum_{j\le i}g_j E_{j-1}}{r+p_i+t},
\qquad E_i'=\frac{\sum_{j\le i}g_j E_{j-1}'-E_i}{r+p_i+t}.
\]
The circle at a root child contains an identically absent adjacent edge; skip it but update survival. The non-root paths are unchanged. Positive, exact outward interval evaluation or generic polynomial jets may be used. In particular in a common normalized hazard Taylor box the value \(D_K(r_0)\) and radial slope \(B=D_K'(r_0)\) share this same stable decomposition, so the all-radius lower Taylor polynomial
\[
 D_K(r_0)-\beta B^2,\qquad
 \beta\ \ge\frac{r_0+t}{(\sqrt Q+\sqrt{Q-B})^2}
\]
retains much of its cancellation. The source declines the all-radius step unless a uniform \(Q-B>0\) is checked. Here \(t\) is an outward upper cutoff for the last positive radial residue at the **same fixed comparison K**. In a stationary bracket at varying true odds, if one uses only a worst-case pole cutoff that bound must hold for the full odds interval, not merely its upper endpoint. The formulas only provide a more stable projection; they do not solve any additional region until a directed cover finishes.

Run `python3 -B verify_stable_value_slope.py` with assertions enabled to check 96 exact Fraction pairs [D_K,D'_K] for varying positive hazards, radii and comparison odds against the independent unsimplified positive-tree expansion. `stable_radial_both.inc` is the corresponding templated fragment; it uses the caller's outward interval arithmetic, inv, and mp. The finite regressions do not replace the exact identity above.
