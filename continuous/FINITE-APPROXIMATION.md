# Quantitative reduction from arbitrary sellers to finite sellers

**Private proof for review, 2026-12-15.** In Bellam's buyer-offering-with-a-reserve model, let γ∞ be the worst best-reserve welfare ratio with arbitrary independent nonnegative seller costs and buyer values of finite first moments, and γ_k the analogous quantity with exactly k seller costs of positive mass. Seller acceptance includes equality, and pairs with zero first-best welfare are omitted. The bound below applies to any buyer tie-breaking convention for which welfare is measurable. It does not assert what γ∞ equals numerically.

For k≥2,
 0 ≤ γ_k−γ∞ ≤ min(1, (2 sqrt(2/k)+4/k)/(1−1/k)).
In particular γ_k converges to γ∞ at a distribution-uniform O(k^(−1/2)) rate. The k-th seller can be chosen with at most k values and *exactly the same mean*. The exact-k statement is obtained by the existing support-padding argument, explained below. The proof is simultaneous in every reserve, including reserving sequences that diverge and prices sitting at atoms. It does not require smoothing the original buyer law or positivity of the minimum seller cost.

## 1. Approximate the seller, preserving its mean

Represent the original seller by C=Q(U), where U is uniform on (0,1), Q is any generalized inverse of its CDF F, and U is independent of the buyer V. Divide (0,1) into k intervals of equal length, up to null endpoints. On each interval replace Q by its conditional mean. This yields a distribution C' with at most k distinct values and E[C']=E[C]; all of its means are finite, including on the last interval. At any price t, the set {U:Q(U)≤t} is an initial interval. Every bin strictly on either side of its boundary lies entirely in that event or its complement almost surely, and replacing by its mean does not change the event on these bins. If the complement is strict, Q>t almost everywhere in that bin implies its mean is strictly >t, even if its infimum is t. At most one bin can straddle the boundary. Therefore
  ||F'−F||∞≤η:=1/k.
Atoms inside a bin, and atoms crossing several bins, do not invalidate the event argument. Coincident conditional means simply merge; buyer/seller independence is unchanged. No L1 rate of the approximated cost itself is needed.

## 2. Two seller CDFs and a slightly smaller buyer

Take u=(1−ε)v with 0<ε<1, and hold any reserve R≥0 fixed. An offer q gives profit (v−q)F(q), with slope F(q); opt-out has zero profit and slope. A positive maximum is attained: it suffices to maximize over the compact set [R,v] where the profit function of q is upper semicontinuous (right continuity and monotonicity of F, together with v−q≥0). If there is no positive profit, opt-out is optimal. The least-acceptance optimizer at v gives the adverse outcome, since accepted costs form nested prefixes yielding nonnegative gains. It exists by selecting the least price in the compact positive argmax set, or opt-out at zero profit.

At the original v>0 choose this adverse optimizer p and write A=F(p), taking p=0, A=0 as symbolic data for opt-out. At the approximated u choose any optimizer q under F'; if it opts out or trades with zero acceptance, its gain is zero and needs no comparison. Otherwise q≤u. Write B=F(q), evaluated at the original seller, so q is a feasible price for that seller even if B vanishes. Keeping A=0 for opt-out, original optimality yields
  (v−p)A ≥ (v−q)B.
If p is opt-out or p>u then (u−q)B≥(u−p)A is immediate. If p is a feasible priced action with p≤u, approximated optimality and the CDF error give
  (u−q)B ≥ (u−p)A − η[(u−p)+(u−q)]
           ≥ (u−p)A − 2ηu.
The first displayed inequality also holds for the original opt-out convention, regardless of the chosen symbolic p. Adding the original and approximate inequalities in the correct directions gives
  (v−u)(B−A)≤2ηu,
and hence (B−A)^+≤2η(1−ε)/ε. All these inequalities are pointwise in R and v. When v=0, both sides have zero genuine gains.

For a common price q≤u, expected gains from trade on seller F equal
  g_F(u,q) = (u−q)F(q)+∫_0^q F(t)dt.
Indeed the integral is E[(q−C)^+], including costs of 0 or q. Thus g_{F'}(u,q)≤g_F(u,q)+ηu. Increasing the buyer from u to v does not reduce gains at q in F. Going from p to q at value v increases gains by at most v(B−A)^+: if q serves fewer costs then gains weakly decrease; otherwise the additionally served costs have total mass B−A and per-unit gains at most v. The same claim holds for opt-out p. Therefore, for every R, approximate welfare (with any rule) is at most original adverse welfare plus
  d E[V],    d=η(1−ε)(1+2/ε).
Here the seller mean component has not changed.

First-best welfare is W*=E[C]+E[E_F(V)], where E_F(v)=∫_0^v F(t)dt. Its approximated counterpart satisfies
  (W*)' ≥ W*−e E[V],    e=ε+η(1−ε)<1,
because E_F is 1-Lipschitz and E_{F'}(u)≥E_F(u)−ηu. Integrability uses only the two finite first moments. Since E[V]≤W* and W*>0, the approximate benchmark is positive, and taking suprema over *all* R gives
  best ratio(F',law(u)) ≤ (best adverse ratio(F,law(v))+d)/(1−e).
No interchange of limit and supremum is needed. This also permits the use of maximizing sequences instead of attaining reserves. For measurability one can express maximal profit at fixed R as the supremum over 0 and rational p≥R by right approximation to any positive maximizing bid. The adverse acceptance is its left derivative in v: compare optimizers of increasing v_n to v and use compactness of positive-profit prices and upper semicontinuity to show their limiting acceptance is the least optimal slope at v. The opt-out case has slope zero. From positive profit and slope the adverse price is v−profit/slope, and the gain formula above applies. These give measurable adverse payoffs, so the pointwise comparison is integrable. Any alternative tie rule is assumed to have measurable payoffs.

## 3. Optimize the error and handle the support convention

The original ratio is at most 1. Thus the additive gap is at most
  (d+e)/(1−e)
  = [ε/(1−ε)+2η(1+1/ε)]/(1−η).
Take ε=√(2η)/(1+√(2η)). With η=1/k this gives the constant asserted above. The trivial gap bound 1 can be used for small k. It is not asserted that this rate is sharp.

For completeness, the slight lowering argument gives invariance of infima over tie rules even without approximation: comparing two affine optimality inequalities at v and (v−δ)^+ gives acceptance no higher than the adverse optimizer at v, hence L_new≥L_adv−δ for every reserve. For v=0 both losses vanish. The benchmark can only decrease, and δ↓0 preserves any strict gap to a target ratio. Thus one may start with an arbitrary pair near the adverse γ∞, or with any pair near the infimum under the chosen rule.

With at most k support, take the infimum over approximants. For exactly k, if the approximant has m<k support points and gives a strict target, first find a finite buyer with the same strict target for that fixed seller, for example by the finite-witness theorem. Alternatively truncate its buyer far above the mean; for each reserve the change in gains and first best tends to zero uniformly by at most 2 E[V;V>H], because both gains are ≤V there, and elsewhere unchanged under adverse ties. Pad the seller with k−m distinct costs beyond every original cost and the maximum resulting buyer value, assigning total small mass ε' and scaling all old masses by 1−ε'. Under adverse ties, minimizing loss at any reserve scales by 1−ε': effectively traded costs all belong to the old support and relevant profits scale identically. The added mean enters achieved and first-best welfare as the same common term, tending to zero as ε'↓0. Therefore every strict bound above the at-most-k ratio is obtained also in the exactly-k class. Use the small downward value shift if another tie rule is fixed. This step preserves the numerical bound on the infimum, not an exact same-mean requirement for the padded seller.

This quantitative result is independent of the sharper fixed-seller canonical construction. It does not resolve whether γ∞ reaches Bellam's continuous-family upper bound.
