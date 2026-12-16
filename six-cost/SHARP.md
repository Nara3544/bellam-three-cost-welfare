# Six costs: reduction to the corrected equal-profit family

**Scope.** This is the logical assembly of the six-cost argument. It uses separate certificates for inactive terms, bypasses, ordered localization, local mixed derivatives and a preliminary diagonal bound. It neither assumes a high-precision diagonal value nor claims that every minimizing buyer/seller pair has been classified.

Let γ₆ be the infimum of the instance-optimal buyer-offering-with-reserve welfare ratio over independent nonnegative seller and buyer values, with six distinct positive-mass seller costs, finite buyer mean and positive first-best welfare. As before use the adverse tie convention; the finite-witness perturbation lemma transfers the equality of infima to all well-defined tie rules.

## 1. The candidate and a noncircular bracket

Use the corrected threshold-tree construction with five positive costs. For 0<a_i<1, 0<x<1, set

    P₀=1,  P_i=∏_{j≤i}(1−a_j),  q=P₅,
    c₀=0,  c_i=1−P_i x,  f₀=q,  f_i=q a_i/P_i.

Let M=∑f_i c_i, E(v)=∑f_i(v−c_i)⁺. Begin with the root buyer value 1 of weight 1. A node of value v and weight w has one child for each 0<c_i<v, given by

    T_i(v)=c_i−a_i(v−c_i)/(1−a_i),   w_child=w f_i(v−c_i)/E(T_i(v)).

All children lie in [1−x,c_i), and T_i(v)≥c_{i−1}. Recursion terminates. For i≥2 the first-generation child T_i(1)=c_{i−1}, and T₁(1)=1−x. Deeper descendants via cost c_j have T_j(v)>1−P_{j−1}x since v<1. Thus a nonroot node strictly between c_{j−1} and c_j has a subtree of size 2^{j−1}, by induction, while the first-generation subtrees have respective sizes 1,1,2,4,8. There are 17 nodes counting multiplicities; equal values may be merged. The adversarial buyer is the normalized distribution of this tree, independent of the seller.

For completeness, positive-cost bid profits at v≤1 are q x−(1−v)F_i, weakly decreasing in i. Before shutdown a node misses cost c_i precisely up to its switch T_i(v), with endpoint ties favoring lower acceptance. Indeed, at reserve r∈[c_{i−1},c_i) the bid r has profit (v−r)F_{i−1}; comparing to (v−c_i)F_i gives exactly r≤T_i(v). At lower reserves a preceding bid weakly beats any bid covering that cost; in the preceding price step compare the reserve with c_i; above c_i any open trade covers it. More precisely pair each edge's missed gain at its parent with the child's shutdown loss, which has the same weight. If r<T_i(v) the missed gain occurs. If r≥T_i(v) the child shuts down. At equality both can occur. In particular, when r≥v one counts no missed-gain term for this edge, but still counts the child's shutdown. This pairing counts each nonroot shutdown once; the root shutdown adds only nonnegative loss. Hence reserve zero minimizes loss, and the optimal ratio is B/(B+L) with

    B=1+M∑_{nonroot} w_v,    L=∑_{nonroot} w_v E(v)>0.

Indeed total first best is B+L and all the edge losses at reserve zero sum to L. Set K_D=inf B/L over the open parameter cube and τ_D=K_D/(1+K_D). It follows immediately that γ₆≤τ_D.

Use the [diagonal forced-majorant lower bound](DIAGONAL-LOWER.md), proved on the full parameter cube with 553 sign leaves and no deferred box, to obtain K_D≥2367/500. This is solely an inequality about the family. For the upper bound, take the explicit rational parameters

    (a₁,a₂,a₃,a₄,a₅,x)
      = (68649787158,88102834782,101393447721,110949417010,119018257556,908703919160)/10¹².

At these parameters, B/L<236953/50000. The accompanying [direct rational-reserve enumeration](verify_upper.py) checks 6 seller costs and 17 distinct buyer values, 19 cuts and 38 total probes including endpoints, intervening cells and the unbounded tail. It uses exact comparisons of profits and adverse welfare, not the analytic switching formula. Thus

    4.734 ≤ K_D < 4.73906.

This bracket does not assume the unrestricted six-cost lower bound. It does not use the local derivative argument or a diagonal numerical optimum.

## 2. Reduction of a hypothetical strict violation

Suppose γ₆<τ_D. Choose an adverse-tie instance with supremal deterministic welfare ratio strictly smaller than τ_D. We can assume that the lowest seller cost is zero: if the minimum is b>0 replace the seller by C−b and the buyer by (V−b)⁺, independently. Each shifted reserve r≥0 corresponds to the original reserve r+b. For V≥b all gains, acceptance sets and profits of relevant actions are unchanged; for V<b there are no positive gains in either problem. Thus raw welfare losses are unchanged, while first-best welfare decreases by b and stays positive since the seller is nondegenerate. Every shifted reserve still violates the target. We now apply the [finite-seller canonical criterion](../finite-support/THEOREM.md) to this shifted instance with **its own shifted mean** M, not to the original instance in translated coordinates.

Set K=K_D. A violation of N(c₅)≤1 is impossible: the first converse construction in the finite-seller theorem would give a buyer supported on [0,c₅] violating τ_D uniformly in all reserves. Condition the seller on its first five costs. At v≤c₅ the removed top bid cannot give positive profit and adverse ties opt out at zero. Other profitable choices have their profits rescaled by a common positive factor, so the original raw losses equal the conditional losses times F(c₄), whereas original first best is at least conditional first best times F(c₄). Thus this buyer would also violate the five-cost guarantee, contradicting τ_D<236953/286953<24/29≤γ₅. The only remaining way to fail the canonical criterion is its high test at some finite buyer value strictly above the largest cost. Scale costs and prices by dividing by that particular value so it becomes 1. The recursion and test are homogeneous in monetary units and first best at the high type is now 1. This step does not bound the original buyer support or require its largest value to exist.

Use n=N/λ for the normalized canonical prefix, λ=1/(1+K_D). If θ_i(1) is the upper endpoint of the initial missed-cost interval for c_i, the failure reads

    S=∑_{i=1}^5 f_i(1−c_i)n(θ_i(1))>1.

The [inactive-prefix certificate](INACTIVE.md) rules out all cases with a vanishing contribution. The [bypass certificate](BYPASS.md) rules out any skipped high profit node, choosing the first maximizer on a tie. With all positive-cost high profits now ordered, let Y_i=F_i(1−c_i)/q, U_i=1−P_{i−1}Y_i, s=1−Y₁ and R_i=Y_{i+1}/Y_i, where a_i=f_i/F_i and q=f₀. The thresholds are U_i, and K_D s>M/q by activity. The [ordered certificate](ORDERED.md) confines every strict failure to

    a₁∈[3/64,1/8],   a₂,…,a₅∈[1/16,3/16],   s∈[1/16,1/8],
    R₁,…,R₄∈[63/64,1].

All three exclusions apply with the common upper bracket 4.73906. This box and K_D∈[4.734,4.73906] are precisely within the hypotheses of the [extended local mixed-direction lemma](LOCAL.md). That lemma transports a strict failure to a diagonal point R₁=⋯=R₄=1, possibly increasing s to at most 35/256, with the same K_D and a_i. The inequalities used in the local test are checked on this enlarged s interval, not merely on the initial one. The diagonal point remains in the open witness cube with x=1−s.

## 3. Cancellation on the final diagonal

On the transported diagonal the local certificate gives the true prefix by the raw, unclipped recursion through U₅. All nonroot nodes of the above threshold tree lie between s and U₅, and the first-generation thresholds are U_i. Multiply the raw equation at a nonroot node v by its weight times E(v):

    w_v E(v)n(v) = K_D w_v E(v)−M w_v
                    +∑_{children t of v} w_t E(t)n(t).

Sum over all nonroot nodes. Every term cancels except the generation immediately below the root, whose weighted n sum is S. Therefore

    1−S = B−K_D L ≥ 0,

the inequality being the definition of K_D. This contradicts the transported strict failure and proves

    γ₆ = τ_D = inf B/(B+L)

over the six-variable family. No uniqueness, decimal enclosure of the optimizer, or unrestricted attainment is required to establish this equality. For the preliminary numerical interval alone one may combine 2367/2867≤γ₆ with the strictly smaller than 0.825755239738097308047643 rational witness. Further numerical refinements require their own diagonal certificates.


[Standalone checker](verify_upper.py).
