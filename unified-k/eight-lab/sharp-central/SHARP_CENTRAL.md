# Central sharp-cap strips for an eight-cost minimizing diagonal

Define
\[
K_-=\frac{204903}{45097},\qquad K_{\rm w}=\frac{45436146362329342}{10^{16}}.
\]
Let \(a_1,\ldots,a_7\) and \(r=(1-x)/x\) be the coordinates of a global minimizing **equal-profit diagonal**. If the largest hazard \(a_7\) is in \([88/1000,92/1000]\), then this minimizer lies in the [A2 local box](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/eight-lab/A2.md). This is not an exterior cover, and does not imply an unrestricted sharp result or that a minimizing diagonal lies in these particular strips.

## Why the necessary conditions hold

The [completed eight-cost diagonal milestone](https://github.com/Nara3544/bellam-three-cost-welfare/blob/8ce0846331838da57aed263acbef9d1b96896f18/unified-k/eight-lab/diagonal-milestone/DIAGONAL_MILESTONE.md) supplies the lower endpoint \(K_-\) for the odds of **all** diagonals. The exact feasible upper witness in [A2 §2.4](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/eight-lab/A2.md#24-witness-consistency-check) gives strict \(\kappa<K_{\rm w}\) for any minimizing diagonal. Separately, [FAMILY-INTERIOR](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/FAMILY-INTERIOR.md) gives interior attainment, stationarity at the actual odds, and strict activation. The [witness-cap candidate domain](https://github.com/Nara3544/bellam-three-cost-welfare/blob/507cd49de5f83799c6820cd4030d722826f07007/unified-k/eight-lab/sharp-candidate-domain/SHARP_CANDIDATE_DOMAIN.md) supplies the ordering, \(a_1>A/40\), \(A,r\) bounds, shape-variance bounds and top-gap inequalities **at \(K_{\rm w}\)**. We retain weaker \(177/512\le A\le403/512\) and \(19/1000\le r\le15/64\) in the central program. The tighter true bound \(7/20\le A\le39/50\) will be used only when invoking the local contraction theorem.

Let \(Q=1/\prod_j(1-a_j)\), \(A=\sum_j a_j\), \(d=(1+r)(Q-1)-A\), and \(G,H\) be the normalized loss and nonroot weights of the [actual threshold tree](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/TRUE-RADIAL.md#2-the-loss-contacts-and-pole-order). We use
\[
 D_K=(1+r)Q+dH-KG,\qquad \kappa=((1+r)Q+dH)/G.
\]
A nonstationary sign leaf can only reject a candidate by proving \(D_{K_{\rm w}}>0\), contrary to its witness bound. Stationarity leaves use the unknown **actual** odds \(\kappa\in[K_-,K_{\rm w}]\), frozen when differentiating \(D_\kappa\). At an interior minimum \(\partial D_\kappa=G\,\partial\kappa=0\) in every physical coordinate. No derivative at the larger fixed comparison odds is asserted to vanish.

## Capture leaf and radial signs

Use the exact same dyadic transformed A2 reference \(c\) as the [independently audited wide/local contractions](https://github.com/Nara3544/bellam-three-cost-welfare/blob/d68cb3c4d83982472b7e20f8f98cbb31c0bfe75d/unified-k/eight-lab/sharp-contraction/SHARP_WIDE_CONTRACTION.md). Put \(\rho=\lfloor 2^{42}/40\rfloor/2^{42}\). A capture leaf fits every hazard in \([c_j-\rho,c_j+\rho]\). If the possible radial interval does not itself lie in \([L,U]=[c_r-\rho,c_r+\rho]\), check the missing lower/upper inclusion by verifying \(D'_\kappa(L)<0\) and/or \(D'_\kappa(U)>0\) uniformly over the hazard rectangle and the full actual odds band. For each physical hazard vector and frozen positive \(\kappa\), [TRUE-RADIAL §4](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/TRUE-RADIAL.md#4-the-level-crossing-and-a-unique-minimizer) gives precisely one zero of \(D'_\kappa\), with sign negative before and positive after it. Thus the strict signs imply the corresponding endpoint inclusions at every eligible stationary point even if no slope monotonicity away from that zero is known. Any other side already enclosed by the certified radial interval needs no test. Since \(\rho<1/28\), the wide contraction, using the tight true \(A\) domain and sorting, now puts the candidate in A2. Merely finding a candidate inside a small hazard-only box would not suffice.

## Value and stationary rejection leaves

The [milestone engine](https://github.com/Nara3544/bellam-three-cost-welfare/blob/8ce0846331838da57aed263acbef9d1b96896f18/unified-k/eight-lab/diagonal-milestone/DIAGONAL_MILESTONE.md) supplies the exact tree representation, directed \(2^{-42}\) arithmetic, scalar flow bound, and the first-order radial envelope. The present derivative solver omits only the exactly identically zero predecessor edge at a root-child entry argument zero; its survival update remains. This is an exact identity, including its first and second derivatives.

A stronger bound on \(Q\) conditions on the two top hazards. For prefix sum \(T=\sum_{j\le5}a_j\) and prefix variance \(V=\sum_{j\le5}(a_j-T/5)^2\), strong concavity of \(\log(1-z)\) on \([0,1)\) gives inverse prefix survival at least \((1-T/5)^{-5}\exp(V/2)\). Directed endpoint gaps and \(\sum_{i<j}(a_i-a_j)^2=5V\) give its safe \(V\) lower bound; use \(\exp(V/2)\ge1+V/2+V^2/8\). Sorting and monotone top-gap maps may intersect a retained box; the branch rejects only impossible conditions or accepts after a proof. The sum, shape and activated radial masks use the wider candidate domain explicitly.

For the second-order bound sharpen the known positive-pole cutoff with \(\nu(p)\ge\sum_jg_j(p)(2-P_{j-1})\). Here \(P_j=\prod_{\ell\le j}(1-a_\ell)\). Indeed, in TRUE-RADIAL §§2–3 the secant \(U\) on each edge from \(p\) to a child in \([p_{j-1},p_j]\) bounds below by \(1-P_{j-1}\) by the positive derivative equations, and \(\nu(p)=\ell(p)+\sum_jg_j(p)U(\mathrm{child})\), with \(\ell(p)=\sum_jg_j(p)\). Also \(g_j(p)\ge a_j(P_7/P_j)(p-p_j)^+\) from its nonnegative piecewise derivative and \(g_j(p_j)=0\). Thus the rational test \(d_0-d_1p-K_{\rm w}\nu(p)\le0\) can be proved uniformly at an outward pivot. The old upper bound \((Q-1-A)/(Q-1)\) is already less than 1, and the true residue signs cannot switch back to positive, so every successful lower pivot lessens the upper cutoff \(t\). If no pivot proves the sign, the old upper cutoff remains valid.

At a fixed positive radial anchor \(r_0\), let \(B=D'_{K_{\rm w}}(r_0)\). The all-radius lower bound is \(D_{K_{\rm w}}(r_0)-\beta B^2\) with
\[
 \beta=\frac{r_0+t}{(\sqrt{Q}+\sqrt{Q-B})^2}\quad(Q-B>0).
\]
This follows from the [one-switch radial lower envelope](https://github.com/Nara3544/bellam-three-cost-welfare/blob/9721b6dbb5df1f1ceb1b47c4f7734dacf6a2f312/continuous/radial-envelope/RADIAL_ENVELOPE.md) after minimizing its rational tangent lower bound on the positive half-line (enlarging the domain to \(r>-t\) when doing the square-root minimization). If \(Q-B<0\) the more conservative envelope uses zero-cutoff for that sign, but this checker declines whenever even \(Q_{\rm lo}-|B|_{\rm hi}\) is not positive. The code takes lower dyadic square-root endpoints and a common upper \(\beta\); then encloses the polynomial with the **signed** slope squared, rather than paying its independent absolute bound as a constant. An unverified proposed anchor has no proof effect. The interval arithmetic evaluates the constructed lower bound only after enclosing the denominator and Taylor remainders.

The optional stationary rejection first refines the radial interval at frozen own odds using the same one-sign-change proof, then either finds a sign in an ordinary hazard derivative or in the fixed-merged penultimate direction. The latter uses [the explicit one-higher identity](MIDDLE_STATIONARITY.md#1-one-higher-hazard) and [the tighter true nonroot-weight bound](MIDDLE_STATIONARITY.md#4-tighter-inexpensive-h-bound-optional); the second-higher direction in the translation unit is not called by this replay. Denominator, overflow, or sign failures contribute no exclusion. The code visits both closed children unless a leaf is disproved or captured, and refuses to pass unless the leaf accounting is complete.

## Replay

~~~sh
g++ -std=c++17 -O3 verify_sharp_central.cpp -o verify_sharp_central
for branch in 0 1 2 3; do
    ./verify_sharp_central "$branch" || exit $?
done
python3 -B verify_middle_stationarity.py
~~~

The stand-alone identity replay (Python assertions enabled) is not a proof of volume coverage; it independently checks the exact frozen derivative identities on rational profiles. The C++ source uses only integer arithmetic to decide branch signs. Its progress-only numeric diagnostics make no decisions. C++ source SHA-256: `895553c368c666d375debfcf62e011246e590b4a8af9697c63bcb5f1ae9faff5`.

| Branch | Closed interval of \(a_7\) | Geometry | Activation | Scalar | First-order / stationary | Taylor | Captured | Splits | Split depth |
|---:|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | .088–.089 | 0 | 0 | 0 | 5991 | 9573 | 3466 | 19029 | 21 |
| 1 | .089–.090 | 0 | 0 | 0 | 7495 | 11523 | 3981 | 22998 | 22 |
| 2 | .090–.091 | 0 | 0 | 0 | 9255 | 12917 | 3844 | 26015 | 22 |
| 3 | .091–.092 | 0 | 0 | 0 | 11312 | 14336 | 3524 | 29171 | 22 |

All four labeled runs independently exited successfully when executed in parallel after the earlier unlabeled exact run. They total 97,213 splits; each individual branch's terminal-leaf sum equals its split count plus one.

All intervals are closed and rounded outward; the four consecutive rows cover precisely the required real interval \([88/1000,92/1000]\) up to outward rounding. Wider global conclusions additionally require certified outer ranges at this **same** upper cap and, for unrestricted sellers, the separate off-diagonal reduction at this or a larger cap.
