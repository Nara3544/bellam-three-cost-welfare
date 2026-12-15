# A strict separation at four costs

**Scope.** Bellam, *Improved Welfare Bounds for Buyer-Offering with a Reserve in Bilateral Trade*, [arXiv:2612.03036v2, Appendix B](https://arxiv.org/html/2612.03036v2#A2), specifies for k=4 the seller support \(0<c<d<1\) together with zero, buyer values \(w,c,d,H\) with \(0\le w<c<d<1<H\), and the seller cumulative probabilities
\[
 F_1=(H-1)/(H-w),\quad F_2=(H-1)/(H-c),\quad
 F_3=(H-1)/(H-d),\quad F_4=1.
\]
The paper additionally describes choosing buyer probabilities to equalize the reserve regimes. We do not need to decide how to interpret the equalization: the lower bound below permits **every** distribution on the four specified buyer values, including zero weights. The counterexample adds a fifth buyer value. Thus the four-value family in Appendix B cannot achieve the true four-cost infimum, contrary to the k=4 specialization of Conjecture 8 as stated there. This does **not** refute a distinct proposal that keeps the specified seller parameterization but permits arbitrary buyers; our counterexample itself retains the seller parameterization. It also does not determine the true four-cost constant.

An exact Python 3.9+ standard-library replay is in `bellam_k4_exact.py`. The two inequalities establishing the separation are
\[
 \gamma_4\ \le\
 \frac{4778825234814511301338273}{5702914156402129919923873}
 <\frac{419}{500}
 \ \le\ \inf_{\text{specified support and CDF; any buyer weights}}\sup_R \frac{W_R}{W^*},
\]
where \(\gamma_4\) is the unrestricted four-cost guarantee. All claims hold in the adverse tie convention; a uniform perturbation at the end yields the same strict separation for every other buyer tie rule in the model.

## 1. Coordinates and a single polynomial certificate

For the family lower bound divide all values by H, so the high buyer has value 1. Use
\[
 a=1-F_1/F_2,\quad b=1-F_2/F_3,\quad g=1-F_3,\quad x=1-w/H,
 \qquad p=(1-a)(1-b)(1-g)=F_1 .
\]
Set \(W=1-x,\ C=W+ax,\ D=C+bx,\ S=a+b+g\). The normalized seller costs are
\[
0,\qquad C,\qquad J=C+(1-a)bx,\qquad T=1-px.
\]
The normalized buyer values are \(W,C,J,1\). Writing \(f_i=F_i-F_{i-1}\), the high type's missed gain amounts for the last three costs are \(pax,pbx,pgx\). Consequently the mean and the first-best gains of the low buyers satisfy
\[
 m=1-p-pxS,\qquad E(W)=pW,\quad E(C)=pC,\quad E(J)=pD.
\]
In particular the gain from cost C at buyer J is \(f_2(J-C)=pabx\). The true threshold for that missed trade is
\[
 t=J-(J-C)F_2/F_1=C-abx=W+a(1-b)x\in(W,C).
\]
This interior cut is why the loss is not literally constant throughout every nominal reserve regime if buyer J has positive mass.

The following inequality is valid for the entire **closed** unit cube in \((a,b,g,x)\):
\[
\boxed{
81\left[WCD+m\{ax C(D+bgx)+bx W D+gx W C\}\right]
-419px(SD+abgx)W C\ \ge0. }\tag{P}
\]
The companion checker expands the polynomial, of coordinatewise degrees at most \((5,4,3,4)\), and uses 127 boxes, maximum depth 20, via the following exact algorithm. For each coordinate of degree n, substitute \(z/(1+z)\) and multiply by \((1+z)^n\). A monomial of exponent j thus contributes \(\binom{n-j}{h-j}\) to exponent \(h\ge j\). Nonnegative coefficients of every monomial suffice for its sign on the positive orthant and by continuity on the original closed cube. Bisect an unresolved cube in cyclic coordinate order. In a transformed coordinate, the homogeneous polynomial for the left child comes from \(z\mapsto z/(2+z)\), denominator cleared, hence contributes \(\binom{n-j}{h-j}2^{n-h}\) for \(h\ge j\). For the right child use \(z\mapsto1+2z\), contributing \(\binom jh 2^h\) for \(h\le j\). Both children must pass. An unresolved box at depth 20 aborts. All signs are checked using integers; no discretization or optimizer data enter the proof.

## 2. A randomized reserve for every buyer weight vector

Let \(\lambda=81/500,\ \rho=419/500\). For \(m>0,p>0,z>0\), put \(n_{p,m}(z)=(\rho-\lambda m/(pz))^+\), with \(n_{p,m}=0\) for nonpositive arguments. Define
\[
 Z_0=n_{p,m}(W),\quad Z_1=n_{p,m}(C),\quad
 Z_2=\left(\rho-\frac{\lambda m}{pD}+\frac{abx}{D}Z_0\right)^+ .
\]
They are ordered \(0\le Z_0\le Z_1\le Z_2\) since \(W\le C\le D\).

We first prove the high-value inequality
\[
 px(aZ_0+bZ_1+gZ_2)\le\lambda. \tag{1}
\]
In this algebraic step allow trailing coefficients among \(a,b,g\) to vanish; it suffices to consider an initial list of strictly positive coefficients padded to length three by zeros. If none is positive (1) is trivial. For a nonempty list \(x>0,\ p>0,\ m>0,\ C>0,\ D>0\). One can view the trailing zeros as zero-mass costs, or read the formulas directly.

If \(Z_0>0\), all positive parts are active and \(W>0\). Multiplying the slack of (1) by \(500WCD>0\) gives exactly (P). If \(Z_0=0\), replace
\[
 (a,b,g,x)\ \longmapsto\ (b,g,0,(1-a)x).
\]
This drops the first positive coefficient and merges the original mass at C into the zero cost. Indeed \(p'=p/(1-a),\ p'x'=px,\ m'=m-f_2 C\le m,\ W'=C,\ C'=J\), and
\[
 p'W'\ge pC,\qquad p'C'=F_2J\ge pD=E(J).
\]
Equivalently \(F_2J-E(J)=f_2 C\). Thus \(Z'_0\ge Z_1,\ Z'_1\ge Z_2\), since the extra term of \(Z_2\) vanishes. The original left side of (1) is no larger than the new one. If only a was positive then it was zero already. This terminates after at most three steps and covers \(W=0\) without division by zero. The proof of (1) did not assume that \(Z_2\le1\).

To show \(Z_2\le1\), use the one-positive-coefficient specialization of (1). In ordinary two-cost units this says: for \(0<u<V\), low acceptance probability \(f\in(0,1)\), and \(\bar m\ge(1-f)u\),
\[
 (1-f)(V-u)n_{f,\bar m}(V-(V-u)/f)\le\lambda V. \tag{2}
\]
If the threshold is nonpositive this is immediate; otherwise set \(a=1-f,\ b=g=0,\ x=(V-u)/(fV)\in(0,1)\) in (1), and use monotonicity in the mean. Apply (2) with \(u=C,\ V=J,\ f=F_1/F_2,\ \bar m=m/F_2\). The threshold is t, and \(Z_0\le n_{p,m}(t)\). Multiplying by \(F_2\) gives
\(pabxZ_0\le\lambda F_2J\le\lambda(m+pD)\), proving \(Z_2\le1\).

Take reserves \(0,\ (t+C)/2,\ (C+J)/2,\ (J+T)/2\), with probabilities \(Z_0,\ Z_1-Z_0,\ Z_2-Z_1,\ 1-Z_2\). Under adverse ties the respective expected losses for the four buyer values are
\[
 pW(1-Z_0),\quad pC(1-Z_1),\quad
 pD(1-Z_2)+pabxZ_0,\quad px(aZ_0+bZ_1+gZ_2).
\]
To verify this, the high buyer's bids \(W,C,J,T\) all give the same profit. She bids zero at reserve zero, C in the second regime, J in the third, and T in the fourth. The J buyer shades at zero and loses only the gain at C. At the second reserve she strictly prefers C to the floor because the latter exceeds t; at the third she accepts all efficient costs, and at the fourth is shut out. The two lowest values either trade every positive gain or are shut out. If \(W=0\), its gain is zero regardless of tie. The definitions and (1) bound each loss by \(\lambda\) times that buyer's first-best welfare. Averaging yields the desired lower bound for some deterministic reserve, independently of weights and tie rule.

## 3. Exact strict upper witness via a fifth buyer

Return to unscaled units, with seller costs \(0,c,d,1\). Take
\[
 w=1/4,\quad c=12/25,\quad d=3/4,\quad H=20/9,\quad
 (F_1,F_2,F_3,F_4)=(44/71,275/392,44/53,1).
\]
The extra buyer is at
\(t=d-(d-c)F_2/F_1=2787/6272\in(w,c)\).
Write \(U_1=f_2(H-c),\ U_2=f_3(H-d),\ U_3=f_4(H-1)\), and \(l=f_2(d-c)\). Let \(E\) denote first-best gains in these original units. Use independent buyer values \(w,t,c,d,H\) with unnormalized masses
\[
 b_w=\frac{U_1}{E(w)},\quad
 b_t=\frac{b_d l}{E(t)},\quad
 b_c=\frac{U_2}{E(c)},\quad
 b_d=\frac{U_3}{E(d)},\quad b_H=1.
\]
They are \(23/25,\ 69134688/2021818931,\ 15975/25088,\ 2783200/6529017,\ 1\). Dividing by their sum specifies a probability distribution.

The H buyer misses the respective gains \(U_1,U_2,U_3\) for \(R\le w,\ R\le c,\ R\le d\), respectively; these are lower bounds at all reserves and exact for \(R\le1\). The d buyer additionally shades for \(R\le t\), losing l at cost c. Each of the four low buyers is shut out at and above its own value under adverse ties. Pair each shaded gain with the corresponding shutdown loss: for any threshold y, \(\mathbf1_{R\le y}+\mathbf1_{R\ge y}\ge1\). Thus the unnormalized loss is at least
\(K=U_1+U_2+U_3+b_d l\), with equality at zero. Let \(W^*_{\rm raw}=\sum b_v(m+E(v))\) in these units. The checker verifies
\[
 1-\frac K{W^*_{\rm raw}}
 =\frac{4778825234814511301338273}{5702914156402129919923873}<419/500 .
\]
It also enumerates all endpoints and interior reserve regimes independently: on each cost interval the only variable profit is that of the reserve bid, affine in R, so the only additional breakpoints are its crossings with eligible fixed bids or opting out. The resulting 14 tests include one representative above H. No grid estimate is involved.

Finally reduce each buyer value by \(\eta=10^{-6}\), keeping the seller and weights unchanged. At any fixed reserve, adding the two optimizing profit inequalities for values \(v-\eta<v\) shows that the lower type's trade probability under **any** tie rule cannot exceed that of the original adverse optimizer. Trade sets are nested, so the new loss is at least the old adverse loss minus \(\eta\), uniformly in the reserve. The benchmark cannot increase. The exact checker verifies
\[
 1-\frac{K-\eta\sum b_v}{W^*_{\rm raw}}<419/500 .
\]
Thus even a favorable buyer tie convention cannot restore the named-support proposal. Taking arbitrarily small perturbations also gives the displayed infimum bound for every tie rule.

