# First-tilt stationarity couples the total hazard sum with the scale

This supplements [SHAPE_MOMENT_GATE](https://github.com/Nara3544/bellam-three-cost-welfare/blob/48b802b8e8bb8541719f46c505505f022da672fd/unified-k/eight-lab/shape-moment/SHAPE_MOMENT_GATE.md) with a low-degree, four-scalar constraint used to screen projected stationary candidates. It concerns a hypothetical interior global minimizing eight-cost equal-profit diagonal below the \(204903/250000\) welfare milestone, not an arbitrary profile or the eight-cost guarantee itself.

Let \(A,r,V\) be the total of seven hazards, physical scale and unnormalized variance defined in SHAPE_MOMENT_GATE. Let \(u=a_1\), \(w=u/A\). Use the proved lower/upper bounds \(w\in[1/40,1/7]\), from the [first-rank floor and the established adjacent ordering](https://github.com/Nara3544/bellam-three-cost-welfare/blob/c7a5292a703db3f4d843e816961a1ff96c8fe70a/unified-k/eight-lab/ordered-face-a40/README.md). Only the condition that \(a_1\) is a smallest hazard is needed for the upper bound. Then the scalar certificate proves
\[
r\ge\frac3{20}A^2.
\]
This improves the lower tail relative to \(r\ge1/50\) alone whenever \(A>\sqrt{2/15}\). The previous activation-only bound suffices to delete many of those boxes already, but the first-tilt gate also excludes 1,808 leaves in the checked partition, so this specific cover actually uses the new stationarity information.

## 1. Remaining suffix moments

At fixed tilted scale \(R=r+u\), let \(L=A-u\), \(P_s=\sum_{j=2}^7a_j^2=(A^2/7+V)-u^2\), \(V_s=P_s-L^2/6\). Cauchy supplies \(V_s\ge0\) for true suffixes. The suffix inverse survival \(Q\) obeys two lower bounds using the same strong Jensen estimate as SHAPE_MOMENT_GATE:
\[
Q \ge \max\left\{ (1-L/6)^{-6}(1+V_s/2+V_s^2/8),
(1-u)(1-A/7)^{-7}(1+V/2+V^2/8)\right\}
=Q_\ell .
\]
Thus \(C\ge C_\ell=(1+r)Q_\ell/(1-u)\). The corresponding \(d_\ell=C_\ell-1-r-A\) may be clipped at zero before multiplication by positive quantities, since \(d\ge0\). Use this actual suffix bound in the usual two tests \(d<Kr\) and \(C+dH<KG\) after the same directed gain-upper substitution in SHAPE_MOMENT_GATE. When a box interval for \(V_s\) crosses zero, intersect the value input to the survival lower bound with the nonnegative half-line; only the true physical values matter.

For the suffix tree with \(R,L\), let \(H_s\) be its nonroot total mass, and take its root lower bound \(h_s\) from the four-panel midpoint reciprocal and the square-debit term using \(\sum a_j^2=P_s\) for suffix ranks. In a numerical box use \(\max(P_s,L^2/6)\) as the latter input for robustness. This supplies a lower bound undisturbed by ignorance of suffix distributions.

## 2. First tilt at fixed comparison is signed relative to own odds

At fixed suffix and \(R\), [FAMILY-INTERIOR §2](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/FAMILY-INTERIOR.md#2-a-first-hazard-direction-keeping-the-suffix-fixed) and the nonroot conservation identity give \(G=G_s+uJ\), \(J=1+L-RH_s>0\), and \(C'(u)=R Q/(1-u)^2\). For the conservation identity, let \(b_i\) be a nonroot suffix node's normalized gain coordinate, \(\ell_i=1-h_i\) its normalized price complement, and \(w_i\) its weight. Then \(b_i=\ell_i+\sum_{i\to j}g_{ij}\) in the notation of TRUE-RADIAL. Summing with weights gives \(G_s-RH_s=\sum_iw_i\ell_i+(G_s-L)\), since the root edges contribute \(L\) to \(G_s\). Thus \(\sum_iw_i\ell_i=L-RH_s\) and the root adds one to \(J\). Also \(d'=C'\) because \(r+A=R+L\) is constant along the tilt. The first new leaf gives \(H\ge H_s+u/r\) and \(H'(u)\ge R/r^2\) by the first new leaf alone. Thus
\[
 F_K'(u)=C'(u)(1+H)+dH'-KJ\ \ge\
\frac{R Q_\ell}{(1-u)^2}(1+h_s+u/r)
+d_\ell^+\frac R{r^2}-K\bigl[1+(L-Rh_s)^+\bigr].
\]
Indeed \(L-RH_s\) is the nonnegative sum of inserted leaf coefficients (apart from the old root). The upper bound bracket keeps the right direction when using a lower bound on \(H_s\). This derivative is taken along the admissible smooth tilted motion, not at fixed physical \(r\).

At an interior minimizing diagonal let \(\kappa=(C+dH)/G<K\). Interior stationarity gives \(F_\kappa'(u)=0\) with \(\kappa\) frozen for the derivative, whereas
\[
 F_K'(u)=F_\kappa'(u)+(\kappa-K) G'(u)= (\kappa-K)J<0.
\]
Therefore a nonnegative and, a fortiori, a strictly positive lower bound on the displayed tilted derivative excludes such a candidate. It would be incorrect to set \(F_K'(u)=0\); only the sign comparison is used.

## 3. Exact cover

Run `g++ -std=c++17 -O3 verify_first_stationary_moment.cpp -o verify_first_stationary_moment && ./verify_first_stationary_moment`. Outward integer interval subdivision begins at the SHAPE_MOMENT_GATE \(A,r,V\) box, supplemented by \(w\in[1/40,1/7]\), all closed. A leaf either certifies \(r\ge3A^2/20\) uniformly or rejects the box by impossible suffix variance/full variance ratio, failed activation, positive residual, or positive tilted derivative. Exact counts: 70 mask exclusions, 1737 activation exclusions, 29 residual exclusions, 1808 first-derivative exclusions, 963 within the target, 4606 splits, maximum depth among split nodes 24. This is a necessary-domain certificate, not a root-count or a global lower bound.