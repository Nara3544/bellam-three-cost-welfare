# A sum-scale-variance gate for the eight-cost diagonal candidate

This is a three-dimensional necessary-domain restriction. It is independent of strict hazard sorting, near-face floors, transverse derivatives and the local INNER covers. It does not assert an eight-cost lower bound, and is not a characterization of attainable moment triples.

Consider a hypothetical interior global minimizing eight-cost equal-profit diagonal whose welfare falls below \(204903/250000\). Let \(a_1,\ldots,a_7\) be its positive hazards, \(A=\sum a_j\), \(r=(1-x)/x\), \(q=\prod_j(1-a_j)\), and set
\[
K=204903/45097,\qquad V=\sum_j(a_j-A/7)^2=\sum_j a_j^2-A^2/7.
\]
Interior attainment and strict activation at the candidate's own odds follow from [FAMILY-INTERIOR](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/FAMILY-INTERIOR.md). The baseline [DIAG_STATIONARY §10](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/eight-lab/DIAG_STATIONARY.md#10-scalar-restrictions-using-the-tree-flow) gives
\[
177/512\le A\le403/512,\quad 19/1000<r\le15/64,\quad
d=(1+r)(1/q-1)-A<Kr ,
\]
and the normalized actual tree odds satisfy \(C+dH<KG\), where \(C=(1+r)/q\). The exact gate below proves
\[
\boxed{\quad 7/20\le A\le39/50,\quad 1/50\le r\le23/100,\quad
  V\le\min(13/200,\ A^2/4)\quad}.
\]
In particular \(\sum a_j^2/A^2\le11/28\); the variance cap is available as a continuous shape constraint, not merely a maximum-hazard bound.

## 1. Matched moment in inverse survival, gain and weight

The function \(f(t)=-\log(1-t)\) has \(f''(t)\ge1\) on \([0,1)\). Apply its quadratic lower support at \(A/7\), summing and canceling linear terms, to obtain
\[
P:=1/q\ge(1-A/7)^{-7} e^{V/2}
 \ge P_\ell:=(1-A/7)^{-7}(1+V/2+V^2/8).
\]
The second step is the nonnegative first three terms of the exponential series. Thus \(C_\ell=(1+r)P_\ell\le C\) and \(d_\ell=(1+r)(P_\ell-1)-A\le d\). Both the activation and the residual tests can decrease \(d\) to this lower bound (or its positive part in the residual).

For the normalized gain \(G\), the first tree estimate of FAMILY-INTERIOR and the root-child refinement used in DIAG_STATIONARY §10 yield
\[
G \le A+(A^2-\sum a_j^2)/4 = A+(6A^2/7-V)/4,
\qquad G\le A+\tfrac5{12}\int_0^A\frac{t^2}{r+t}\,dt .
\]
The first follows by the individual branch bound \(G_{\rm unit}(0)\le1+p/2\) and summing root gains. The second uses the stronger root-branch bound \(G_{\rm unit}(0)\le1+\sum_{j<i}a_jp_{j-1}/(r+p)\) with at most six earlier hazards, giving \(\sum_{j<i}a_j p_{j-1}\le5p^2/12\) by Cauchy, and left rectangles for the increasing function \(t^2/(r+t)\). Use the four-panel trapezoid upper bound for that nonnegative convex integrand, including its zero value at t=0. Both analytic bounds are increasing in \(A\) at fixed \(V\) and decreasing in \(V,r\) where they depend on those variables (for the first use just monotonicity of the displayed quadratic). This makes their exact box upper bounds \(g_1,g_2\) easy to compute at the favorable endpoints. Put \(g=\min(g_1,g_2)\). For a true point in the box, \(g\ge G\).

Root contributions to \(H\) are the left-rectangle sum for \(1/(r+t)\) on the hazard partition. On an interval \([p,p+a]\) the left-minus-integral gap is at least \(a^2/[2(r+A)^2]\); hence a lower bound for their sum is
\[
h_0=\operatorname{Mid}_4\int_0^A\frac{dt}{r+t}
                +\frac{A^2/7+V}{2(r+A)^2}.
\]
The first term means the four-panel midpoint sum of this convex reciprocal, not a numerical approximation asserted equal to the integral. As in the baseline, the numerator factors \(A/(r+\lambda A)\), with \(\lambda>0\), increase in \(A\) and decrease in \(r\); separately bound the square-debit numerator from below, and its denominator from above. Every nonroot gain beyond the root-child gains, of total \(G-A\), has denominator at most \(r+A\). Therefore \(H\ge h_0+(G-A)/(r+A)\).

## 2. Sign of substituting an upper bound for \(G\)

The subtraction step must precede the \(G\)-upper substitution: since \(d<Kr\), \(K-d/(r+A)>0\). The strict necessary inequality \(C+dH<KG\) implies
\[
 C+d\,h_0+d(G-A)/(r+A)<KG .
\]
Move the \(G\) term left, replace \(G\) on the right by its box upper bound \(g\), and rearrange. The resulting necessary inequality is
\[
 C+d\left[h_0+\frac{g-A}{r+A}\right] < K g .
\]
The extra numerator \(g-A\) is nonnegative at every actual point because \(g\ge G\ge A\). On a box it can safely be bounded below by \((g-A_{\rm hi})^+\) and combined with the upper denominator, even if the simple endpoint difference is initially negative. Similarly the checker lowers \(C\), \(h_0\), and \(d\) independently only in positive multipliers. This supplies a safe residual exclusion; a nonexcluded moment triple need not come from any viable set of hazards.

## 3. Outward exact proof

The initial C++ box is the baseline \((A,r)\) rectangle times \(V\in[0,(6/7)(403/512)^2]\), valid since all hazards are nonnegative and \(\sum a_j^2\le A^2\). Each of the four advertised inequalities is covered separately. A leaf is either proved inside the target moment inequality or excluded by the elementary variance ceiling, the strict activation lower bound, or the strictly positive lower bound on the necessary residual from §2. For the variance ratio test, the entire sign interval of \(V-A^2/4\) must be nonpositive. Otherwise bisect an axis on the exact \(2^{-42}\) grid and test both closed children. Any depth guard, endpoint overflow, unresolved denominator, or precision exhaustion fails closed; no floating-point sign is used.

With `g++ -std=c++17 -O3 verify_shape_moment_gate.cpp -o verify_shape_moment_gate && ./verify_shape_moment_gate`, the (excluded, inside, splits, split-depth) counts are:

| Target | Excluded | Inside | Splits | Maximum split-node depth |
|---|---:|---:|---:|---:|
| \(V\le13/200\) | 8,163 | 837 | 8,999 | 26 |
| \(7/20\le A\le39/50\) | 1,460 | 273 | 1,732 | 34 |
| \(1/50\le r\le23/100\) | 3,148 | 979 | 4,126 | 31 |
| \(V\le A^2/4\) | 3,512 | 412 | 3,923 | 22 |

This is a new aggregate restriction to reduce interval volume in subsequent geometry or branch-and-bound. The inequalities are for hypothetical sub-milestone minimizing diagonals only, not for arbitrary profiles. No new unrestricted or diagonal optimum is asserted.