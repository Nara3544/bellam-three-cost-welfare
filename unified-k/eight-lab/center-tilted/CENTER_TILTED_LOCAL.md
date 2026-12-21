# An affine reference proves a wider CENTER local-cube floor

**Result.** Keep the same CENTER rational anchors and coordinate system as the already checked three-inner projection. For every first-five prefix \(p\) within \(1/1250\) of the CENTER anchor \(p_0\) in sup norm, the normalized fixed-odds residual \(F(p,y)\) is greater than \(2/10^6\) on the entire original inner cube \(\|y-y_0\|_\infty\le3/100\), where \(y=(u,b,r)\). No statement about exterior points is part of this certificate.

## Affine reference and centered inequalities

Set
\[
\begin{split}
\widehat y(p)&=y_0+c+T(p-p_0),\\
c&=(-145,59,147)/10^7,\\
T&=\frac1{1000}
\begin{pmatrix}
-258&-283&-291&-294&-297\\
-503&-549&-563&-569&-574\\
294&158&112&96&89
\end{pmatrix}.
\end{split}
\]
These rational numbers simply choose a reference; no approximation error, implicit-function or interior-stationarity hypothesis is imposed. Outward interval evaluation verifies that the entire affine graph lies within the exact inner cube. The previously verified Hessian lower bound \(F_{yy}\succ4I\) applies on the whole relevant outer/inner product (the original certificate already used wide outer radius \(1/1250\)). Therefore, putting \(V(p)=F(p,\widehat y(p))\) and \(J(p)=F_y(p,\widehat y(p))\), the quadratic lower model gives
\[
F(p,y)\ \ge\ V(p)+J(p)\cdot(y-\widehat y(p))+2\|y-\widehat y(p)\|^2
\ \ge\ V(p)-\|J(p)\|^2/8 .
\]

Let \(L=\binom{I_5}{T}\) and let \(S_y\) extract the final three rows from an 8-vector. On an outer sub-box, put \(m\) at its dyadic midpoint and use directed \(s_i\ge\sup|p_i-m_i|\). Evaluate the value and derivative enclosures at \((m,\widehat y(m))\), and the Hessian over a Cartesian enclosure of \((p,\widehat y(p))\) for the whole sub-box. Affineness gives
\[
\nabla V=L^\top\nabla F,\qquad
\nabla^2V=L^\top(\nabla^2 F)L,\qquad
D J=S_y(\nabla^2 F)L,
\]
with no derivative of \(L\). The centered estimates are
\[
V(p)\ge V(m)-\sum_i s_i|\partial_i V(m)|
-\tfrac12\sum_{i,j}s_i s_j\sup|\partial_{ij}^2 V|,
\quad
|J_k(p)|\le |J_k(m)|+\sum_i s_i\sup|(\partial_i J_k)|.
\]
The \(1/2\) diagonal and full off-diagonal factors in the checker account for symmetry. Each accepted floor bounds the whole sub-box and the full original inner cube. No unconstrained minimizer is approximated and then asserted to be exact.

## Replay

First replay the original THREE_INNER_PROJECTION proof for the \(4I\) bound, then compile and run the separate checker:

    g++ -std=c++17 -O3 verify_center_tilted_local.cpp -o verify_center_tilted_local
    ./verify_center_tilted_local

Expect 1,813 leaves, 1,812 splits, maximum depth 14, and smallest exact directed lower endpoint \(8805939/2^{42}>2/10^6\). No unresolved interval can exit successfully. This bound is on the normalized residual, not a welfare-point margin or the sharp diagonal guarantee.
