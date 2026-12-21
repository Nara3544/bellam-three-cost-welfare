# Frozen-odds adjacent stationarity with one or two higher hazards

**Scope.** An identity for a smooth equal-profit staircase at a point and a necessary condition if it is an interior stationary point of its own welfare odds. For the eight-cost milestone, use the existing sorted, activated hypothetical global minimizing staircase domain. The test does not claim that \(F_K\) is stationary at a fixed comparison cap, solve the diagonal problem, classify unrestricted sellers, or impose a new analytic global gap bound. Pinned definitions are in [LAST-SPLIT](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/LAST-SPLIT.md), [FAMILY-INTERIOR](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/FAMILY-INTERIOR.md), [MIDDLE_PAIR](https://github.com/Nara3544/bellam-three-cost-welfare/blob/2eb60a66b872752597c88eed0e6121cc153bbf7a/unified-k/eight-lab/middle-pair/MIDDLE_PAIR.md) and [TOP_STATIONARY_GAP_IDENTITY](https://github.com/Nara3544/bellam-three-cost-welfare/blob/2eb60a66b872752597c88eed0e6121cc153bbf7a/unified-k/eight-lab/top-stationary-gap/TOP_STATIONARY_GAP_IDENTITY.md).

Let \(\kappa=(C+dH)/G\) be the true threshold-tree odds at the physical point, \(D=d/\kappa\), and \(F_\kappa=C+dH-\kappa G\). Differentiate at fixed numerical \(\kappa\). Let the shared prefix have \(i\) hazards, matched pair \((u,v)\), higher \(w\), and an optional second higher \(z\). At \(k=8\), \(i=4\) for one higher and \(i=3\) for two higher. Fix \(r\), the prefix, all higher hazards, and the merged hazard \(B=u+v-uv\) while varying \(u\). The first-order kinematics are
\[
 e=r+\sum_{j\le i}a_j,\quad T=uv,\quad L=e+u+v,\quad y=u(1-v),
 \quad \sigma=\frac{1-v}{1-u},\quad g=v-u,\quad \delta=\frac{g}{1-u},
 \quad v'=-\sigma,\quad C'=0,\quad A'=T'=L'=\delta,\quad y'=\sigma,\quad d'=-\delta .
\]
These hold without assuming \(v\ge u\). At an interior critical point, the path is an admissible open direction in the full smooth hazard cube even if it leaves a sorted chamber or approaches a tie; no derivative of the sort operation is taken.

## 1. One higher hazard

Write \(n(t)=n_i(t)\) in the finite raw coefficient recursion, freezing \(D\) at the base point. The variable part of \(S_D=G-DH\) is
\[
 u n(0)+v n(u)+w n_{i+2}(0),\qquad
 n_{i+2}(0)=n(B)+\frac{T}{L}[1+n(y)-n(B)].
\]
Let \(E_i(0,u)=[n(u)-n(0)-u n'(u)]/u^2\) for \(u>0\). Then direct differentiation gives
\[
 \Xi=-F'_\kappa/\kappa
 =g W-u^2E_i(0,u)+\frac{wT\sigma}{L} n'(y),
 \qquad
 W=n'(u)+\frac{n(u)+H/\kappa+w(1-T/L)[1+n(y)-n(B)]/L}{1-u}.
 \tag{P}
\]
Indeed \(S_D'\) is the derivative with the coefficient \(D\) frozen, while \(d'=-\delta\), so the *negative* residual derivative adds \(+\delta H/\kappa\) to \(S_D'\). The derivative of \(T/L\) is \(\delta(1-T/L)/L\); the other higher term differentiates via \(y'=\sigma\). There is no need to divide by \(W\), to assume its sign or to estimate an arbitrary site's \(\kappa'\). In the interval contractor reject only if all realizations of (P) have a common nonzero sign. To avoid cancellation of a small \(u^2\), use the exact divided-difference recursion (§2 of TOP_STATIONARY_GAP_IDENTITY) and its first-row simplification
\[
 E_i(0,u)=\frac{n_i'(u)+\sum_{j=1}^i h_j^2(S^c_j+g_{j,1}E^c_j)}{e}.
\]
This follows by substituting \(S_i(0,u)=n_i'(u)+uE_i(0,u)\) before rearranging. The recursion is smooth on all used extended arguments, since they lie in \([0,1)\), lower child coordinates stay inside their physical earlier cells, and normalizing denominators are positive. This uses the exact formula as an equality, in contrast to the comparison \(E_i\ge n'(u)/e\) used to prove the highest-pair ordering.

## 2. Two higher hazards

Let \(t=1-w,\ s=1-(1-B)t,\ E=L+w\),
\[
 Y=y t,\quad J=u+(1-u)v t,\quad X=u(1-vt),\quad Q=e+u+v t,\quad c=\frac{v w T t}{Q}.
\]
The extra variable term is \(z\, n_{i+3}(0)=z\,n_{i+2}(w)\), where
\[
 M=(u-Y)n(Y)+vw\,n(J)+c[1+n(X)-n(J)],\qquad
 n_{i+2}(w)-1=\frac{(e+s)(n(s)-1)+M}{E}.
\]
These are the frozen-score equations of MIDDLE_PAIR §1, not derivative claims about the maximized envelope. The merger \(B\) is fixed, hence \(s'=0\), while
\[
 Y'=t\sigma,\quad J'=w,\quad X'=w+t\sigma,\quad Q'=w+t\delta,\quad E'=\delta,
 \quad c'=w t\left[\frac{-\sigma T+v\delta}{Q}-\frac{vT(w+t\delta)}{Q^2}\right].
\]
In particular \(J=tB+wu\), so its derivative is \(w\). Keep the exact derivative of \(M\) by product rule. In (P) add
\[
 \frac zE\left\{ M'-\delta\,[n_{i+2}(w)-1]\right\}.
\]
Signs of this extra term are not asserted globally. This optional second gate can be applied to the next interior pair, and costs only a few four-generation values.

## 3. Test and implementation directions

Actual odds lie in \([907/200,204903/45097]\) for a hypothetical sub-milestone stationary \(k=8\) diagonal (existing diagonal lower floor, exact cap). Compute \(D=d/\kappa\) outward and intersect with \([0,r_{hi}]\) by FAMILY-INTERIOR; use the actual \(d\), not a different synthetic mean. The candidate is sorted so its true \(g\ge0\), allowing intersection of the gap interval only. \(H\) is at least the root-child left rectangle sum and at most \(A/r\) by the product of path weight bounds \(a_j/(r+p_{j-1})\) (FIRST_SIGN). The latter can be replaced by a tighter proven upper bound without changing formula. The main routine penultimate_impossible(a,rr) uses just (P) and fails safely on interval overflow or a loose denominator; the optional pg_gap(a,rr,3) additionally uses the two-high terms. No float trial chooses a rejection. The expression \(\max(0,a_j-s_j)\) is an interval contraction, not differentiation of the positive-part function: physical and needed virtual arguments obey \(0\le s_j\le a_j\), so true normalized gains are nonnegative.

For each hypothetical interior minimizing diagonal \(F'_\kappa=G\kappa_{\mathrm{vary}}'=0\) with \(\kappa\) fixed in the expression. In particular no assumption is made that \(F_K'\) vanishes at the strictly larger milestone cap. If the derivative interval excludes zero, the underlying candidate box is impossible. The contractor may be applied after an existing proof of radial localization; it does not compute that localization.

**Replay:** verify_middle_stationarity.py contains independent literal descending-path derivatives, compares (P) to \(-F_\kappa'/\kappa\) exactly, compares the second-high coefficient to the literal formula, and checks both ordinary and deflated curvature divided differences. PASS counts: 200 one-high and 160 two-high rational profiles. These are identity regressions, not a whole-domain gap proof. penultimate_prefilter.inc is the separate interval fragment for A's existing C++ arithmetic. It may be inserted immediately before stationary_excl, with “if (penultimate_impossible(a,radial)) return true;” after narrowing the radial bracket. The interval fragment compiled successfully against the existing central solver; no speedup count or full central certification claimed here.


## 4. Tighter inexpensive \(H\) bound, optional

Let \(p_j=\sum_{l\le j}a_l\), \(P_j=\prod_{l\le j}(1-a_l)\), and \(w_j=a_j/(r+p_{j-1})\) for the \(j\)-th root child. For a branch starting there, every descendant first-best gain coordinate is below its root-child coordinate and every normalized price coefficient is at least \(P_{j-1}\); the assertion at the root child is equality, and descendants have smaller buyer values. A lower edge of rank \(l\le j-2\) therefore has normalized numerator \(a_l(1-h/P_l)\le a_l(1-P_{j-1}/P_l)\) and normalized target denominator at least \(r+p_{l-1}\). The path uses each lower rank at most once in descending order. Upper-bound nonroot mass by summing all descending subsets, including the empty subset for this root child:
\[
 H\le\sum_j w_j \prod_{l=1}^{j-2}\left(1+
     \frac{a_l(1-P_{j-1}/P_l)}{r+p_{l-1}}\right).
\]
The ratio inside the product is evaluated by the finite product of \(1-a_k\) from \(k=l+1\) through \(j-1\), not by interval division of already dependent products. This enclosure remains valid without hazard ordering. Intersect it with \(A/r\) and with \(H_{\mathrm{root}}+\sum_j a_j p_{j-1}/(2r)\). The latter follows from the exact decomposition of \(G\) into root gains \(A\) and all deeper gains and the upper \(G-A\le\sum_j a_j p_{j-1}/2\) of FAMILY-INTERIOR §1; all deeper denominators are at least \(r\). The weight \(H_{\mathrm{root}}\) defined here is the sum of root children, not the root's own weight.
 
This variant is in penultimate_prefilter_tight_h.inc, same interface. An independent Fraction literal tree regression passed 300 profiles of between two and seven hazards. At one representative near-center rational point, naive \(A/r\approx5.60870\), lower root sum \(\approx2.21357\), updated upper bound \(\approx2.45910\), and actual \(H\approx2.37926\). The numerical magnitudes illustrate tightness only, not central coverage.


### Exact second-level upgrade (optional)

At root branch \(j\) count its level-two edges \(l\le j-2\) exactly. For a given such edge define
\[
 \rho_{jl}=\prod_{k=l+1}^{j-1}(1-a_k)=P_{j-1}/P_l,\quad
 s_{jl}=a_l\rho_{jl},\quad d_{jl}=\frac{a_l(1-\rho_{jl})}{r+p_{l-1}+s_{jl}} .
\]
The child factor \(d_{jl}\) uses its exact denominator. Its price coefficient is \(P_{l-1}-a_l P_{j-1}/(1-a_l)\), at least \(P_l\). At any subsequent edge of rank \(k<l\), the upper gain multiplier is therefore \(a_k(1-P_l/P_k)/(r+p_{k-1})\). Define
\[
 Q_l=\prod_{k<l}\left[1+\frac{a_k(1-P_l/P_k)}{r+p_{k-1}}\right].
\]
Each future subset in that branch is counted at most once. Including the empty subset for the child itself gives the tight bracket
\[
 \sum_j w_j \left(1+\sum_{l\le j-2}d_{jl}\right)\le H\le
 \sum_j w_j \left(1+\sum_{l\le j-2}d_{jl}Q_l\right).
\]
The two earlier overall upper caps may still be intersected with this interval. This variant is in penultimate_prefilter_depth2_h.inc; syntax checked in the central source and exact literal comparison passed the same 300 profiles. At the representative near-center point the enclosure tightens to \([2.37512748,\,2.38206212]\) around \(H\approx2.37925953\). This is a deterministic inequality for every physical diagonal, including vectors that do not meet the milestone bounds.

A separate integrated penultimate-only check on the closed a7 interval [.0898,.0899] passed with 39,853 splits (8,041 linear/stationarity and 31,813 Taylor leaves). This regime is already covered by the independently completed low-side radial result, so this is a usage/replay check, not a new exclusion range. The reported combined count does not isolate how many leaves the penultimate prefilter uniquely rejected.
