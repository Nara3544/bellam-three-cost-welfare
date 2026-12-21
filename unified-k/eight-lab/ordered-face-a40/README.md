# A near-face floor for the smallest ordered eight-cost hazard

**Result.** At any hypothetical global minimum *within the eight-cost equal-profit diagonal family* with welfare below \(204903/250000\), its first hazard satisfies \(a_1>A/40\), where \(A\) is the sum of the seven hazards. This first-rank consequence needs no hazard ordering. Combined with the separately proved strict ordering, \(a_1=\min_i a_i\), so every hazard satisfies \(a_i>A/40\ge177/20480>0.00864\). This is a necessary condition, not a claim that such a minimum exists, a global diagonal lower bound, or a result for unrestricted sellers.

The first-rank proof uses [interior attainment and strict activation](../../../continuous/rate/FAMILY-INTERIOR.md), [the scalar localization of DIAG_STATIONARY §10](https://github.com/Nara3544/bellam-three-cost-welfare/blob/5b0824724fc730a4d0c5541500675f57b5a1da03/unified-k/eight-lab/DIAG_STATIONARY.md#10-scalar-restrictions-using-the-tree-flow), and [the seven-cost diagonal floor](../../../seven-cost/DIAGONAL-LOWER.md) \(K_7\ge231/50\). Put \(K_*=204903/45097\), write \(r=(1-x)/x\), and let \(u=a_1\). At the hypothetical minimum \(K<K_*\), \(d<K_*r\), \(A\in[177/512,403/512]\), and \(r\in[19/1000,15/64]\). For the all-ranks corollary, use the separately audited ordering lemmas. The middle pair uses the penultimate pair as a premise. The six references are: [first pair](https://github.com/Nara3544/bellam-three-cost-welfare/blob/5b0824724fc730a4d0c5541500675f57b5a1da03/unified-k/eight-lab/FIRST_PAIR_WEIGHT.md#10-aggregate-proof-via-the-outgoing-flow), [second pair](https://github.com/Nara3544/bellam-three-cost-welfare/blob/5b0824724fc730a4d0c5541500675f57b5a1da03/unified-k/eight-lab/second-pair/README.md), [third pair](https://github.com/Nara3544/bellam-three-cost-welfare/blob/5b0824724fc730a4d0c5541500675f57b5a1da03/unified-k/eight-lab/third-pair/THIRD_PAIR.md), [middle pair](https://github.com/Nara3544/bellam-three-cost-welfare/blob/5b0824724fc730a4d0c5541500675f57b5a1da03/unified-k/eight-lab/middle-pair/MIDDLE_PAIR.md), [penultimate pair](https://github.com/Nara3544/bellam-three-cost-welfare/blob/5b0824724fc730a4d0c5541500675f57b5a1da03/unified-k/eight-lab/tail-pairs/PENULTIMATE_PAIR_ORDER.md), [last pair](https://github.com/Nara3544/bellam-three-cost-welfare/blob/5b0824724fc730a4d0c5541500675f57b5a1da03/unified-k/eight-lab/tail-pairs/LAST_PAIR_ORDER.md). The first-rank proof below does not assume any pair is sorted.

## 1. First-rank transport keeping the suffix fixed

Let \(p=A-u\) and \(R=r+u\); delete the first hazard while keeping this \(R\) as the radial coordinate of the six-hazard suffix. Put \(Q=1/\prod_{j=2}^7(1-a_j)\). As in FAMILY-INTERIOR §2, reinsert a first hazard \(t\in[0,u]\) and take radial coordinate \(R-t\). Write \(H_0,G_0\) for the normalized total weight and gain of the unmodified suffix. For constants \(\ell_i\in[0,1]\), \(c_i\ge0\) indexed by the suffix nodes including the root, \(c_{\rm root}=\ell_{\rm root}=1\), the exact formulas are
\[
\begin{gathered}
C(t)=\frac{(1+R-t)Q}{1-t},\quad d(t)=C(t)-(1+R+p),\\
H(t)=H_0+\sum_i\frac{c_it}{R-t\ell_i},\qquad
G(t)=G_0+tJ,\quad J=\sum_i c_i=1+e,\quad
e=p-R H_0\ge0.
\end{gathered}
\]
The exact identity for \(e\) follows by summing \(b_v=(1-h_v)+\sum_{v\to j}g_{v,j}\) over all old nonroot nodes with their weights. The weighted left side is \(G_0-RH_0\), the weighted first term is \(e\), and the outgoing weighted gains from old nonroot nodes total \(G_0-p\), since the weighted root edges sum to \(p\). The denominator \(R-t\) of the first leaf is positive on the whole segment since \(R-u=r>0\). The normalized comparison residual is \(T(t)=C(t)+d(t)H(t)-K_*G(t)\); a true sub-milestone diagonal has \(T(u)<0\).

Since \(C'=d'=RQ/(1-t)^2\) and \(C''=d''=2RQ/(1-t)^3\), \(H'= \sum_i c_iR/(R-t\ell_i)^2\) and \(H''=\sum_i 2c_iR\ell_i/(R-t\ell_i)^3\), every term in
\[
T''=C''(1+H)+2C'H'+dH''
\]
is nonnegative. Use \(H\ge H_0\) and just the root's first leaf to bound \(H'\ge1/R\), \(H''\ge2/R^2\). With \(C_0=(1+R)Q\), \(d_0=C_0-(1+R+p)\), this yields
\[
\begin{aligned}
T(0)&\ge (231/50-K_*)G_0,\\
T'(0)&=RQ(1+H_0)+(d_0/R-K_*)(1+e),\\
\tfrac12 T''(t)&\ge RQ(1+H_0)+Q+d_0/R^2 .
\end{aligned}
\]
Taylor with integral remainder now yields \(T(u)\ge T(0)+u L+u^2 M\), where \(L\) and \(M\) are the displayed lower bounds on \(T'(0)\) and \(T''/2\). The code bounds the loss slope by a nonnegative upper enclosure of \(\max(0, (K_*-d_0/R)(1+e)-RQ(1+H_0))\), using both the exact \(H'(0)=(1+e)/R\) and the safe upper endpoint for the nonnegative factor \(K_*-d_0/R\) (positive by suffix activation). The clipping is intentionally weaker when the lower slope is positive.

## 2. Curvature and scalar envelopes

For any submodel with \(m\) hazards, sum \(a\), radial parameter \(r\), and inverse survival \(P\), \(\delta=(1+r)(P-1)-a\), let \(G,H\) be its gain and weight totals. The estimates used here are
\[
\begin{aligned}
a&\le G\le g(a,r,m),\\
g(a,r,m)&=\min\left\{a+\frac{m-1}{4m}a^2,\ a+\frac{m-1}{2m}\operatorname{Trap}_8\!\int_0^a \frac{x^2}{r+x}\,dx\right\},\\
h(a,r,m)&=\operatorname{Mid}_8\!\int_0^a\frac{dx}{r+x}+\frac{a^2}{2m(r+a)^2},\\
H&\ge h(a,r,m)+\frac{G-a}{r+a}.
\end{aligned}
\]
The two quadrature symbols mean the eight-panel trapezoid sum and midpoint sum of the indicated integrands, not the integrals themselves. These are precisely the DIAG_STATIONARY §10 estimates, allowing any \(m\ge2\): before a root child, \(\sum_{j<i}a_j p_{j-1}\le(m-1)p_{i-1}^2/(2m)\) by Cauchy, an intentionally loose coefficient since at most \(m-1\) hazards occur there. The resulting left sum over an increasing integrand is no larger than the integral; \(x^2/(r+x)\) is convex. For the root weight use the midpoint lower sum for the convex reciprocal and the left-to-integral gap \(a_i^2/[2(r+a)^2]\); then \(\sum a_i^2\ge a^2/m\). The remaining gain \(G-a\) has normalized denominators at most \(r+a\).

For the seven-hazard original model in the exact cover, the first-hazard ratio is \(w=u/A\in[0,1/40]\). Given \(A\) and \(w\), AM–GM gives
\[
P_{\rm orig}\ge \frac1{(1-Aw)(1-A(1-w)/6)^6}.
\]
Each denominator factor is largest at the lower \(A\); at that lower \(A\), the product of the factors is increasing in \(w\le1/40<1/7\). Its log derivative is \(A[(1-A(1-w)/6)^{-1}-(1-Aw)^{-1}]\ge0\), so both factors use upper \(w\) jointly. The two subtractions use *lower* rounded products to ensure an upper bound on survival and consequently a lower bound on its inverse. The original activation condition \(\delta<K_* r\) is a scalar discard. Also \(C+\delta H<K_*G\) and the flow bound imply, on moving the \(G\) term to the right, that
\[
C+\delta\left[h(a,r,m)+\frac{g(a,r,m)-a}{r+a}\right]<K_*g(a,r,m)
\]
for the original model. The substitution \(G\le g\) is legitimate because \(K_*-\delta/(r+a)>0\) by activation.

For the six-hazard suffix with \(p,R,Q\), use \(Q\ge(1-p/6)^{-6}\) and the same \(g,h\). The first-deleted suffix is still activated at \(K_*\), since \(d_0\le d(u)<K_*r<K_*R\). Therefore the preceding substitution also gives the *lower* bound on its boundary residual
\[
T(0)\ge C_0+d_0\left[h(p,R,6)+\frac{g(p,R,6)-p}{R+p}\right]-K_*g(p,R,6).
\]
Retain the stronger of this bound and the independent seven-cost \(T(0)\ge(231/50-K_*)G_0\ge(231/50-K_*)p\). If the resulting interval is inconclusive, additionally split the true \(G_0\) range into 16 closed equal slabs from lower \(p\) to upper \(g\). In each slab \([g_l,g_h]\), sharpen \(H_0\ge h+(g_l-p)^+/(R+p)\), \(e=p-RH_0\) by the exact flow identity, and use the larger of the two boundary margins
\[
(231/50-K_*)g_l,\qquad C_0+d_0H_0-K_*g_h.
\]
Here the second expression is computed with the *lower bound* on \(H_0\). These are valid simultaneously, so the minimum proved lower residual over all 16 slabs is valid irrespective of actual \(G_0\).

## 3. Exact coverage

Use closed boxes in \((A,r,w)\) with \(A\in[177/512,403/512]\), \(r\in[19/1000,15/64]\), and \(w\in[0,1/40]\). In each box form outward integer bounds on the preceding inequalities, using positive ranges for every normalization. For the lower root weight use the monotone combination: the integral part at lower \(A\) and upper \(r\) (equivalently each \(A/(r+\lambda A)\) term is increasing in \(A\)), and the square debit at lower \(A\) and upper \(r+A\). A box is excluded by activation only when the minimum of the affine lower envelope for \(\delta-K_*r\) at its endpoints is nonnegative. For the scalar clearance and transport, first take correctly directed bounds on coefficients and only then combine them. The lower \(d_0\) may be clipped at zero because the true \(d_0\) is nonnegative.

A box is rejected if the original activation or scalar clearance is impossible, or if the transport lower bound \(T(u)>0\) is certified. The last case directly rules out the required \(T(u)<0\). If not yet rejected, split into two closed subboxes. The verified counts are 3 activation exclusions, 944 additional scalar exclusions, and 4,312 transport exclusions, for 5,258 splits and maximum depth 26. No leftover box is accepted.

Run `g++ -std=c++17 -O3 verify_ordered_face_a40.cpp -o verify_ordered_face_a40 && ./verify_ordered_face_a40`. The script's dyadic grid is \(2^{-42}\), integer signs are exact, and floating-point is used only when reporting an unsuccessful unresolved box. Also run `python3 -B verify_ordered_face_fraction.py` for the [independent audit](AUDIT.md), which uses exact rational rather than dyadic arithmetic. The tilt keeps the suffix tree's weights fixed and supplies a positive second-order remainder without a multi-hazard derivative bound.
