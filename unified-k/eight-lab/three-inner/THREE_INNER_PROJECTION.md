# An exact localized three-coordinate projection of the diagonal residual

At milestone comparison odds \(K=204903/45097\), let \(F=C+dH-KG=(1+r)(B-KL)/q\) be the normalized actual eight-cost equal-profit threshold-tree residual ([TRUE-RADIAL §2](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/TRUE-RADIAL.md#2-the-loss-contacts-and-pole-order)). Use inner coordinates
\[
(u,b,r),\quad u=a_6,\quad b=a_6+(1-a_6)a_7,\quad a_7=(b-u)/(1-u).
\]
The five remaining hazards are the outer coordinates, held fixed in inner derivatives. The present result is **local**, not a cover of the possible global optimizing diagonal or the full scale range. It proves that the inner optimization over the two specified boxes is well-defined and rigorously five-dimensional there.

## 1. Exact boxes and conclusions

The first-five prefix centers are
\[
p^{(0)}=(476,598,692,761,813)/10^4,\qquad
p^{(1)}=(4628405,5774758,6655780,7304271,7801693)/10^8.
\]
For \(p^{(0)}\) the inner center is \((858/10^4,\ u_0+(1-u_0)(898/10^4),\ 833/9167)\) with \(u_0=858/10^4\). For \(p^{(1)}\), the inner center is
\[
(89311401766,\ 174736768823,\ 89306577234)/10^{12}.
\]
These are rational anchors, not assertions of exact stationarity or attainment. For each center use first-five outer sup-norm half-width \(1/1250\) and inner sup-norm half-width \(3/100\).

* For *every* fixed lower-five prefix in either outer box, on the entire corresponding inner closed box the inner Hessian satisfies
  \(\nabla^2_{(u,b,r)}F\succ 4I\).
* For every such prefix, the inner box has a unique minimum and it is in its interior, at Euclidean distance \(<9/500\) from the fixed inner center. Therefore it is the unique stationary point in the given (convex) inner box, and the minimizing inner variables depend smoothly on the prefix in the interior.
* On concentric smaller prefix sup-norm boxes of half-width \(1/20000\), the local inner minima are within distance \(1/500\) of their fixed anchors, and the lower bounds on the normalized residual throughout the *original* inner box are respectively \(17/10^7\) and \(4/10^4\). These are normalized residuals, not welfare-point improvements.

These inner rectangles can include nonsorted hazards or fail activation, which does not invalidate the arithmetic threshold-tree residual. The proof evaluates the actual tree on a larger open model domain with positive hazards and \(r\), using no raw monotonicity or activation dependency. In both rectangles each fixed-prefix hazard is between 0.04 and 0.083, and the inner coordinates satisfy 0 < u < 0.12 < b < 1 and r > 0. Thus the transformed highest hazard lies in (0, 1). The argument only checks these two local rectangles; it neither excludes a minimizer outside them nor merges the result with JOINT_FIRST_TOP or any other elimination.

## 2. Derivative computation

For the common five-hazard prefix define \(g(t),h(t)\) as the normalized \(G,H\) contributions after receiving a unit *incoming gain* at rank six, with coordinate \(p+t\) where \(p=\sum_{j\le5}a_j\). A branch starts by contributing \(1,1/(r+p+t)\), then passes gain \(g_j(t)/(r+p+t)\) to its child; all child coefficients repeat this same recursion at earlier ranks as in [LAST-SPLIT (2)](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/LAST-SPLIT.md#2-a-two-sided-slope-estimate-without-a-running-maximum). The only extra root branches have gains \(u\) and \(v=(b-u)/(1-u)\). The first invokes the prefix at 0, and the second at \(u\), since the penultimate edge is identically absent at the highest turnover endpoint and all older ranks use that same prefix argument. Thus
\[
(G,H)=(G_{\rm pre},H_{\rm pre})+u(g(0),h(0))+v(g(u),h(u)).
\]
The fixed-survival coordinate enforces \(q=(1-b)\prod_{j\le5}(1-a_j)\) directly. The code propagates first and ordinary second derivatives by the product rule, and for reciprocal \(a^{-1}\) uses second derivative \(2a_i'a_j'/a^3-a''_{ij}/a^2\). During the Hessian test only three derivative variables need be carried. During the center-gradient step eight are carried so that all mixed outer/inner derivatives can be enclosed. All value and derivative operations are exact signed dyadic intervals, including each rational input anchor.

## 3. Positive Hessian and retained local minimizer

For an inner interval Hessian subtract \(4I\), let \(A,B,C\) be the directed lower diagonal endpoints and \(x,y,z\) the absolute upper bounds for the off-diagonals in positions \(01,02,12\). Check
\[
 A>0,\qquad AB>x^2,\qquad
 ABC>A z^2+B y^2+C x^2+2xyz .
\]
This is a sufficient positive-definiteness test by Sylvester. The first two inequalities imply B > 0, and the last implies C > 0 by rearranging it as C(AB − x²) > A z² + B y² + 2xyz. Thus replacing each off-diagonal magnitude by its upper bound is valid even though the checker does not separately test the sign of C. To justify taking lower diagonal endpoints in the determinant, replace the actual diagonal by these endpoints. The resulting matrix is positive definite by the displayed test for every allowed signed off-diagonal; adding back the nonnegative actual diagonal increments preserves positivity. No interval maximum is mistaken for the actual Hessian. If the inequality is unresolved on a box, split the widest inner interval in half and check both closed children; never discard a box on shape, order, or activation assumptions.

For any allowed outer prefix \(p\) and fixed inner center \(y_0\), use \(g_0=\nabla_yF(p,y_0)\). An exact rectangular bound on the mixed outer/inner Hessian over the segment from the prefix center to \(p\) gives a bound on each component of \(g_0\) by the mean-value inequality. Both uniform squared Euclidean norms are \(<(.072)^2\), so \(\|g_0\|<4(9/500)\). Minimizing \(F(p,\cdot)\) over the compact inner box yields a unique minimizer \(y_*\) by strict convexity. Comparing its first-order variational inequality with the gradient at \(y_0\), and using the Hessian lower bound integrated on the segment, gives
\[
4\|y_*-y_0\|^2\le (\nabla F(y_*)-\nabla F(y_0))\cdot(y_*-y_0)
 \le \|g_0\|\cdot\|y_*-y_0\| .
\]
Thus the claimed distance bounds hold even before knowing the minimizer is interior. The same computation at the smaller prefix boxes gives distance \(<1/500\). This places the minimizer in the interior of the inner box and allows the implicit-function assertion because its Hessian is nonsingular.

For the local positive floors use \(F(p,y)\ge F(p,y_0)+g_0\cdot(y-y_0)+2\|y-y_0\|^2\); completing the square lowers this by at most \(\|g_0\|^2/8\) compared to \(F(p,y_0)\). Estimate the latter using the lower center value, the outer gradient magnitudes at center, and outer Hessian magnitudes on the small prefix box (including the entire connecting segment). The verifier establishes both floors without evaluating a numerical minimizer.

## 4. Exact replay

Compile `g++ -std=c++17 -O3 verify_three_inner_convexity.cpp -o verify_three_inner_convexity` and run the executable. The signed integer grid is \(2^{-42}\) with checked wide intermediates. A domain/overflow interval that cannot be checked splits; failure to finish before the coded limits aborts. The wide-box proof uses 4,208 and 4,469 accepted closed inner leaves, both maximal depth 14; the subsequent directed squared-gradient upper endpoints are \(22572010924/2^{42}\) and \(22410859871/2^{42}\). All sign and branch decisions are integer arithmetic.