# A conditional stationary contraction for sharp eight-cost localization

Let \(z=(a_1,\ldots,a_7,r)\), \(Q=\prod_j(1-a_j)^{-1}\), \(A=\sum_j a_j\), \(C=(1+r)Q\), \(d=C-1-r-A\). Let \(G,H\) be the normalized actual threshold-tree gain and nonroot weight, so the own odds are \(\kappa(z)=(C+dH)/G\) with \(G>0\). Put \(D_\kappa(z)=C+dH-\kappa G\), treating the superscript \(\kappa\) as a constant when differentiating in \(z\).

Set
\[
K_-=\frac{204903}{45097},\qquad K_{\rm w}=\frac{45436146362329342}{10^{16}}.
\]
Here \(K_{\rm w}\) is an outward upper comparison: exact multiplication verifies \(K_{\rm w}/(1+K_{\rm w})>819612280863820576/10^{18}\), which is itself the strict upper value of the rational eight-cost witness in [A2 §2.4](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/eight-lab/A2.md#24-witness-consistency-check). Thus a global minimizing diagonal's odds are strictly below \(K_{\rm w}\). No claim excluding \(\kappa<K_-\) is used to prove the conditional statement; its application to all potential minimizers needs that separate milestone result. No seller reduction or sub-milestone-only hazard/scale/order gate is assumed.

Let \(c\) be the exact dyadic reference vector in the checker. It is based on the printed decimal approximation of the A2 reference with the eighth coordinate converted by \(r=(1-x)/x\); no closeness estimate to the exact A2 reference is used because endpoint inclusion is directly checked. If a stationary diagonal at own odds in \([K_-,K_{\rm w}]\) satisfies \(\|z-c\|_\infty\le1/200\), then its \((a_1,\ldots,a_7,x)\), where \(x=1/(1+r)\), lies strictly in the original A2 dyadic local box **even without** its one-tick expansion. In particular, A2's unique stationary point and certified local value apply to this candidate. This result does not locate the global diagonal in the initial cube or prove the unrestricted eight-cost value.

## Mechanism

At own odds, differentiation of the exact ratio gives
\[
\nabla\kappa(z)=\frac{\nabla_z D_{\kappa(z)}(z)}{G(z)},
\]
where the right hand differentiates at frozen odds and only then substitutes the value. Thus a stationary \(z\) obeys the exact fixed-point identity
\[
 z-c=(z-c)-Y\nabla D_\kappa(z)
\]
for any chosen fixed rational matrix \(Y\). We used the integer matrix divided by \(10^6\) stored in the checker. It was chosen near the inverse Hessian at the reference, but neither nonsingularity nor any error property from a floating-point fit is required for the identity or proof.

For an enclosing radius \(R\), let \(z=c+R\xi,\ |\xi_i|\le1\). For each row \(i\), use a simultaneous directional first jet seeded by row \(i\) of \(Y\) and propagate it inside a degree-two interval Taylor model in the eight independent \(\xi_i\). This yields a certified interval-coefficient polynomial with an absolute uniform remainder for
\[
 T_i(z)=(z_i-c_i)-\sum_jY_{ij}\,\partial_jD_\kappa(z).
\]
Its constant, linear, quadratic, and remainder absolute bounds yield an outward bound on \(|T_i|\) for all such \(z\) and all \(\kappa\in[K_-,K_{\rm w}]\). The vanishing linear portion is captured *after* subtracting the linear parameter \(z_i-c_i\); it is never inferred from sampled derivatives. An upper bound for \(\max_i|T_i|\) is a new containing radius for every stationary point in the previous cube. It is **not** a Banach contraction estimate, existence assertion, or claim on \(|T_i(z)-T_i(z')|\).

The verifier carries the exact Bellam staircase recursion only, including the first leaf \(a_1d/r\). For a unit incoming edge at rank \(i\) and coordinate \(t\), the denominator is \(r+\sum_{j<i}a_j+t\). Child \(j<i\) has coordinate \(a_j\prod_{j<k<i}(1-a_k)(1-t)\) and edge gain \(a_j\) minus that coordinate. These are the same normalized tree as [TRUE-RADIAL §1.1–2](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/TRUE-RADIAL.md). The skipped immediate predecessor at root children is the literal \(t=0\) branch and its zero edge is identically zero as a function of **all** eight parameters, including dual seeds. All box points have \(0<a_i<1\) and \(r>0\). No derivative of a clipping function is taken; the code evaluates the smooth recursion.

Every interval operation is exact directed dyadic arithmetic at \(S=2^{42}\). Addition and multiplication carry a nonnegative error envelope on discarded Taylor terms; reciprocal follows the geometric second-order identity when the lower positive constant exceeds the uniform nonconstant bound. A failed reciprocal guard cannot return a pass. The signs and ancestry of the tree follow independently from TRUE-RADIAL, not from this arithmetic.

## Replay

    g++ -std=c++17 -O3 verify_sharp_outer_contraction.cpp -o verify_sharp_outer_contraction
    ./verify_sharp_outer_contraction

The initial radius is \(\lceil S/200\rceil/S\). The five fixed replay upper numerators, each over \(S\), are respectively
\[
17556634068,\quad10061697683,\quad2730126329,\quad164753977,\quad1599594.
\]
The final \(1599594/2^{42}<4/10^7\) is used only to verify exact coordinate-wise A2 inclusion, including the decreasing \(r\mapsto x\) conversion. The checker asserts replay counts, strictly smaller radius at all five iterations, exact A2 inclusion, and the \(K_{\rm w}\) comparison to the published upper witness.
