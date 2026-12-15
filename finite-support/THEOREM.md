# A finite-witness theorem for the canonical reserve test

**Status.** Independent supplementary argument, 2026-12-15. Model and canonical envelope adapted from S. Bellam, *Improved Welfare Bounds for Buyer-Offering with a Reserve in Bilateral Trade*, §§2, B.1, https://arxiv.org/html/2612.03036v2#A2. This is not a claim to determine the value of Conjecture 8 for k≥4. It is an exact reduction for a fixed finite seller. All proof obligations below are mathematical, not formally checked in Lean.

## Theorem

Fix any seller distribution on k distinct nonnegative costs, each of positive probability, and consider independent nonnegative buyers of finite mean, with positive first-best welfare. All statements about arbitrary tie rules refer to rules with well-defined expected payoffs (in particular all measurable rules). For the adverse-welfare tie rule:

1. At each loss target λ∈(0,1), either the canonical test passes, yielding one probability measure on reserves with expected loss at most λ times first best for every buyer value, or there is a buyer with at most 2^(k−1) values for which every deterministic reserve incurs strictly greater loss than λ times first best, uniformly in the reserve.
2. Thus the canonical test is necessary and sufficient for the distribution-by-distribution deterministic guarantee. The worst buyer exists and can be taken with at most 2^(k−1) values. For k≥2 the optimal pointwise randomized reserve also exists and has the same value.
3. For every tie rule the infimum guarantee, even over buyers restricted to this support bound, is the same. The exact adverse-tie buyer need not attain the infimum for other tie rules.

### Normalization and tie lemma

For k=1, a reserve equal to the only cost achieves first best. The degenerate case of zero denominator is outside the stated domain. Henceforth k≥2. Subtract the smallest cost c₁ from all seller costs and write
 0=d₁<d₂<…<d_k, with probabilities fᵢ>0 and Fᵢ=∑_{l≤i} f_l.
Write v=max(v_original−c₁,0), R=max(R_original−c₁,0), and **keep m equal to the original mean cost**, not the shifted mean. Then m>0. The original first-best welfare per type is W(v)=m+E(v), E(v)=∑ fᵢ(v−dᵢ)⁺. This holds also when the original buyer was below c₁, in which case no positive gain is possible. Prices below the smallest cost never trade. Every construction in shifted units lifts by adding c₁ to buyer values and reserves. All probability normalizations are common to losses and benchmarks.

For any fixed R, a buyer's candidate actions are staying out, bidding R and bidding seller costs above R. Their profits are affine in v, with slopes equal to the probabilities of trade. Trade sets are nested prefixes of the costs. Offers with any acceptance probability above zero are weakly dominated by the lowest price giving that probability; among maximizing offers only such prices matter. At an indifference the smallest slope gives the greatest lost welfare, since any additionally traded costs yield nonnegative gains. In particular at R=v the adverse action is staying out. Write L(R,v) for this greatest loss and L_τ(R,v) for any rule's loss.

If v'<v, any profit-maximizer at v' has slope no larger than **every** profit-maximizer at v: add the two optimality inequalities and divide by v−v'. Consequently the trade set at v' is contained in the adverse trade set at v. Evaluating the missed gains at the new value can decrease their sum by at most v−v', because ∑fᵢ=1. Thus for all R, including when v'≤R≤v,
 L_τ(R,v') ≥ L(R,v)−(v−v').                                             (A)
For v'=v=0 both losses vanish regardless of any tie. With v'=(v−ε)⁺ this gives a uniform loss bound without any continuity assumption on a tie rule. This argument also applies in the original coordinates after adding c₁ to shifted values and positive shifted reserves; original reserves below c₁ permit extra bids with zero acceptance probability only. The worst loss L is jointly Borel measurable: existence and comparisons among the finitely many candidate bids involve only piecewise-polynomial conditions on (R,v), including the minimum-slope tie choice. For fixed R, L(R,·) is upper semicontinuous: any action selected along a converging subsequence remains optimal at the limit, and its loss is continuous in v for the fixed acceptance set. Equivalently it is continuous from the left at every positive v, with possible downward jumps from the right. To see left continuity, among the finitely many tied optimal affine actions the smallest slope is optimal throughout a left neighborhood, and actions strictly below at v remain so nearby.

### Threshold decomposition

Let j be the number of costs **strictly** below v>0; if v=d_i, its zero gain from cost i does not enter. On 0≤R<v the buyer can secure positive profit because f₁>0. The smallest profit-maximizing price is nondecreasing in R: if the original optimizer remains feasible it remains the smallest optimizer; if it does not, every new feasible price exceeds it. Cost 1 therefore always trades when R<v. For 2≤i≤j, the set of reserves below v for which cost i is missed is an initial interval Iᵢ(v) contained in [0,dᵢ). Define Tᵢ(v)=sup Iᵢ(v) with Tᵢ(v)=0 for the empty interval. Then
 [0,Tᵢ(v))⊆Iᵢ(v)⊆[0,Tᵢ(v)],   0≤Tᵢ(v)≤dᵢ.
No assertion about the closed endpoint or continuity of v↦Tᵢ(v) is needed. Write Δᵢ(v)=fᵢ(v−dᵢ). For every R≥0,
 L(R,v)=E(v) 1_{R≥v}+∑_{i=2}^j Δᵢ(v) 1_{R∈Iᵢ(v)}.                   (B)
This is a pointwise equality under adverse ties, including at R=v. The first term and all the other terms have disjoint support as groups.

### Canonical envelope and continuity

Set N(0)=0. On each interval d_j<v≤d_{j+1}, 1≤j<k, define
 Ψ(v)=1−λW(v)/E(v)+[∑_{i=2}^j Δᵢ(v) N(Tᵢ(v))]/E(v),
 N(v)=max{N(d_j), sup_{d_j<u≤v} Ψ(u)}.                                  (C)
This is recursive because Tᵢ(v)≤dᵢ≤d_j. The form agrees with Bellam's integral once continuity has been verified.

Here are details to avoid reliance on an unspecified endpoint convention. On the first interval Ψ=1−λ(m+f₁v)/(f₁v) tends to −∞ at zero, and is continuous elsewhere. The running maximum with zero is continuous and finite. Inductively N is continuous and nondecreasing on [0,d_j], defining a finite atomless measure ν there by ν([0,x])=N(x), x≤d_j. By (B), for v∈(d_j,d_{j+1}] the sum in (C) equals ∫_[0,d_j] L(R,v)dν(R). The integral is upper semicontinuous in v and left continuous where the left limit is taken, by the tie lemma and bounded convergence (or reverse Fatou for upper semicontinuity), since L is bounded on this compact region. At the left endpoint d_j>0 the same integral equals the previous interval's shading integral: below d_j there is no shutdown at v=d_j, the endpoint d_j carries zero mass, and for R∈[d_{j−1},d_j) no positive-gain seller is missed. Thus the value of Ψ at d_j from the previous interval is an upper bound for its right limsup. Altogether Ψ on (0,d_k] is upper semicontinuous, left continuous, and tends to −∞ at zero. Its nonnegative running maximum N is continuous: left continuity rules out an upward jump at a new maximum, and upper semicontinuity rules out an upward jump from the right. A positive maximum N(x) is attained at some u∈(0,x], by compactness away from zero. This induction defines a finite function even if N(d_k)>1.

The canonical test is
 N(d_k)≤1, and
 ∑_{i=2}^k Δᵢ(v) N(Tᵢ(v))≤λW(v) for every v>d_k.                        (D)
If it passes, use the atomless measure dN on [0,d_k] plus mass 1−N(d_k) at d_k. By (B) expected loss for v≤d_k is E(v)(1−N(v))+∑Δᵢ(v)N(Tᵢ(v)), at most λW(v) by (C). At v=0 the bound is immediate. For v>d_k, the endpoint atom has no loss and (D) applies. Averaging over an independent buyer distribution and interchanging bounded-below measurable losses shows some deterministic reserve attains the target. This is valid under every tie rule by domination by the adverse rule.

### A constructive converse with at most 2^(k−1) buyer values

For any x∈(0,d_k], construct a finite nonnegative, not necessarily normalized buyer measure Q_x satisfying, simultaneously for all R≥0,
 ∫[L(R,v)−λW(v)] dQ_x(v) ≥ N(x)−1_{R<x}.                                (E)
Set Q_x=0 if N(x)=0, including Q₀=0. Otherwise choose u∈(0,x] with Ψ(u)=N(x). With j the number of costs strictly below u, define recursively
 Q_x= [δ_u+∑_{i=2}^j Δᵢ(u) Q_{Tᵢ(u)}]/E(u).                              (F)
It is finite since E(u)>0, and every child threshold Tᵢ(u)≤dᵢ has at most i−1 costs strictly below it. To check (E), use (B) and the induction hypothesis for each child. The terms 1_{R∈Iᵢ(u)}−1_{R<Tᵢ(u)} are nonnegative. The resulting slack is at least
 1_{R≥u}−λW(u)/E(u)+∑ Δᵢ(u)N(Tᵢ(u))/E(u)
 =Ψ(u)−1_{R<u} ≥ N(x)−1_{R<x}.
In particular the induction handles a threshold equal to zero and does not rely on any tie at a missed-cost endpoint.

Let S_j bound the number of distinct atoms in Q_x for x≤d_{j+1}, setting S₁=1. In (F) there is one root and for each i from 2 to j at most S_{i−1} child atoms. Hence S_j≤1+∑_{l=1}^{j−1}2^{l−1}=2^{j−1}; repeated atoms may be merged. If the first part of (D) fails, Q_{d_k} has strictly positive slack at least N(d_k)−1 for all R, and uses at most 2^{k−2} atoms. If the second part fails at v>d_k, use
 Q=δ_v+∑_{i=2}^k Δᵢ(v) Q_{Tᵢ(v)}.
The same cancellation gives uniform slack at least ∑Δᵢ(v)N(Tᵢ(v))−λW(v)>0, with support size ≤1+∑_{i=2}^k 2^{i−2}=2^{k−1}. Normalize the masses to obtain an actual independent buyer. This proves the exact alternative without a minimax theorem over discontinuous kernels.

### Attainment and arbitrary ties

Define β=sup_G inf_R ∫L(R,v)dG(v)/∫W(v)dG(v), the complementary worst loss fraction for the fixed seller. We have 0<β<1 for k≥2. At R=0 the buyer can bid zero for profit f₁v; gains from trade are at least that profit. Welfare is at least m+f₁v≥f₁W(v), so β≤1−f₁. For positivity take 0<u<d₂ and H slightly above d₂ but below any third cost. Make (H−u)f₁>(H−d₂)F₂. Any R≤u then misses the second cost on type H, and any R>u excludes type u. A buyer with positive weight on both suffers a uniform positive loss.

At λ=β the test must pass, since a uniform strict counterexample would contradict the definition of β. Thus an optimal pointwise randomized reserve exists. For λ_n↑β with 0<λ_n<β, the test must fail, and the finite counterexamples above have uniformly bounded support locations in [0,d_k/f_k]. Indeed the only root that might exceed d_k is a failing high type; for v>d_k/f_k, bidding d_k yields v−d_k>(1−f_k)v, beating all partial bids at R≤d_k. Such a value cannot violate (D). Every descendant is bounded by d_k.

Pad the normalized counterexamples to 2^{k−1} atoms using zero weights. Their vectors of weights and locations range over a compact simplex times a compact cube. Pass to a converging subsequence. For each fixed R, L(R,·) is upper semicontinuous and bounded on this compact support, while W is continuous. Consequently the limiting measure has loss at least β times first-best welfare at this R. The same subsequence works for every R because the finite-dimensional parameter limit is chosen before the arbitrary fixed-R argument. The denominator is at least m>0. This is an attaining adverse-tie buyer with the support bound.

Finally, lower every shifted value of any normalized strict witness by ε, flooring at zero. Formula (A) gives new expected loss under any tie rule at least the old adverse loss minus ε, uniformly in all reserves. First-best welfare cannot increase. Any strictly positive uniform slack survives for sufficiently small ε, with no support growth. Taking λ↑β proves the same infimum guarantee for arbitrary tie-breaking, not necessarily attainment. This also covers crossings at reserve=buyer value and any coalescing perturbed values.

## Limits of the result

At k=3 the canonical failure tree uses at most 4 buyer values; at k=4 at most 8. These are upper bounds, not claims of necessity. The theorem alone does not prove the proposed special k-point family is extremal, nor compute the best constant at larger k. It works for a fixed known finite seller; it does not extend the proof to continuous seller laws by assertion.

