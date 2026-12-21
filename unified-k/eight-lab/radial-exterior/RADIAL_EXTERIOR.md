# Exact low- and high-top exterior cuts for the eight-cost diagonal

Use \(K=204903/45097\), equivalently milestone welfare \(204903/250000\). Write \(A=\sum_{j=1}^7 a_j\), \(r=(1-x)/x\), \(Q=1/\prod_j(1-a_j)\), \(d=(1+r)(Q-1)-A\). The residual \(D_K=(1+r)Q+dH-KG\) is strictly positive on the following closed portion of the true equal-profit diagonal:
\[
\begin{gathered}
 0<a_1\le a_2\le\cdots\le a_7\le3/10,\qquad
 (a_7\le2/25\ \text{or}\ a_7\ge17/100),\qquad a_1\ge A/40,\\
 177/512\le A\le403/512,\qquad
 19/1000\le r\le15/64,\qquad d\le Kr .
\end{gathered}
\]
These are known necessary bounds and order for a hypothetical interior minimizing diagonal below the milestone. Thus that minimizer, if it exists, has \(2/25<a_7<17/100\). The result does not cover the rest of the equal-profit diagonal chamber, off-diagonal sellers, or the unrestricted \(\gamma_8\). Some leaves certify their entire positive radial halfline; the whole exterior conclusion only claims the stated bounded, activated radial slab.

## Cover and scalars

Use axis-aligned outward dyadic rectangles in the seven hazards, initially \([177/20480,3/10]^6\) times either \([177/3584,2/25]\) or \([17/100,3/10]\). The low-side lower endpoint uses \(a_7\ge A/7\). Propagating lower endpoints forward and upper endpoints backward along \(a_1\le\cdots\le a_7\) loses no ordered points. Reject rectangles only if they cannot meet the sum range or first-hazard floor, or a later sign test resolves them. Each bisection explicitly visits both children with a common endpoint.

In a hazard rectangle, use \([A_{\rm lo},A_{\rm hi}]\) for the sum enclosure after intersection with its stated range, and \(b\) for the lower bound on \(a_7\). A lower bound \(Q_{\rm lo}\) on \(Q\) is the maximum of:
1. The inverse survival at the seven hazard lower endpoints.
2. \((1-A_{\rm lo}/7)^{-7}\), by AM–GM.
3. When \(b>A_{\rm hi}/7\) and \(A_{\rm lo}\ge b\), the bound \(1/\{(1-b)(1-(A_{\rm lo}-b)/6)^6\}\). Indeed the product of the other six survivals is at most their sixth-power AM–GM bound, the resulting total survival upper bound decreases as the highest hazard increases beyond \(A/7\), and decreases with increasing \(A\) at fixed \(b\).

The activation condition \((1+r)(Q-1)-A\le Kr\) cannot hold at \(Q\ge K+1\), since \(Q-1>A\). If the latter possibility is not excluded uniformly, a strictly positive \(K+1-Q_{\rm lo}\) gives the valid additional lower bound on \(r\)
\[
 \frac{\max(0,Q_{\rm lo}-1-A_{\rm hi})}{K+1-Q_{\rm lo}} .
\]
The checker rounds that estimate downward, falls back to the original lower endpoint if the denominator is not checked positive, and uses the maximum with \(19/1000\). Exclude a rectangle if the resulting lower endpoint exceeds \(15/64\).

## Conservative scalar clearance

With an interval \(r\in[r_{\rm lo},r_{\rm hi}]\) now available, bound \(G\) above by \(g\ge A_{\rm hi}\) using [DIAG_STATIONARY §10](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/eight-lab/DIAG_STATIONARY.md#10-scalar-restrictions-using-the-tree-flow):
\[
 G\le A+\frac{5}{12}\int_0^A\frac{p^2}{r+p}\,dp.
\]
Use \(A_{\rm hi}\), \(r_{\rm lo}\) and the four-panel upper trapezoid sum of \(p^2/(r_{\rm lo}+p)\), which is convex. The sum and \(g\) are rounded upward.

For root-child weights \(H_0=\sum_{j=1}^7 a_j/(r+p_{j-1})\), a lower bound \(h\) is the maximum of direct interval lower evaluation (at largest radius), and the sum of an eight-panel midpoint integral at \(A_{\rm lo},r_{\rm hi}\) and the uniform rectangle-gap bound \(A_{\rm lo}^2/[14(r_{\rm hi}+A_{\rm hi})^2]\). The integral uses the convex function \(1/(r_{\rm hi}+p)\); the rectangle-gap estimate follows from integrating the difference of left endpoint and point values on each actual hazard slab and using \(\sum a_j^2\ge A^2/7\).

Flow gives \(H\ge H_0+(G-A)/(r+A)\) since every descendant denominator is at most \(r+A\). Under activation \(K-d/(r+A)>0\), so
\[
 D_K\ge (1+r)Q+d\,[H_0+(g-A)/(r+A)]-Kg .
\]
In the code \(g\) is kept fixed at its outward upper value; the remaining positive bracket is lowered to \(h+(g-A_{\rm hi})/(r_{\rm hi}+A_{\rm hi})\) and \(d\) is lowered using \(\max(0,(1+r_{\rm lo})(Q_{\rm lo}-1)-A_{\rm hi})\). If the resulting exact lower bound is positive, the rectangle is cleared at every retained radius.

## Remaining leaves via radial envelopes

Use the dimension-reduced methodology described in [RADIAL_TAYLOR_TUBE](../radial-taylor-tube/RADIAL_TAYLOR_TUBE.md). These tests are independent of activation and apply to all positive radii at each accepted hazard point. At a single positive dyadic \(r_0\) per rectangle, obtain an upper \(b_{\rm hi}\) on \(|B|=|D_K'(r_0)|\) and a positive lower \(q_{\rm lo}\) on \(Q\). If \(b_{\rm hi}<q_{\rm lo}\), then a sufficient test is positivity of
\[
 D_K(r_0)-\kappa B^2,\qquad
 \kappa=\frac{r_0+t}{4(q_{\rm lo}-b_{\rm hi})},\qquad
 t\ge \frac{Q-1-A}{Q-1}.
\]
In the first-order version, center derivative interval AD in seven hazard axes bounds the variation of both \(D_K(r_0)\) and \(B\) by the segment mean-value inequality; use the squared uniform gradient bound in the radial debit. The second-order version uses the simultaneous Taylor models and retains \(B^2\) alongside \(D_K(r_0)\) in the common degree-two polynomial. It uses the three exact sign tests described in the tube proof, with no need to cover a radial grid. A point derivative branch selects a usable dyadic anchor only; it is not an assumption of stationarity.

## Replay

```sh
g++ -std=c++17 -O3 verify_radial_exterior.cpp -o verify_radial_exterior
./verify_radial_exterior
```

All proof branches are integer comparisons in outward interval arithmetic. An unresolved box splits; a safety cap aborts without a pass. A complete low-side replay has 70 geometric/activation, 0 scalar, 0 first-order radial, and 1376 Taylor radial leaves; 1445 splits; maximum depth 17. A complete high-side replay has 488 geometric/activation, 141 scalar, 2 first-order radial, and 14062 Taylor radial leaves; 14692 splits; maximum depth 32. It uses no previously certified local boxes, no floating-point checks, no tuning from externally provided validation data, and no assumption that a particular shape of retained boxes covers the rest of the candidate domain.
