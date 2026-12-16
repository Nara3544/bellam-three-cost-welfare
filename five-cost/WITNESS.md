# Five costs: a nine-buyer upper witness

Model: minimum sale offer selected by the designer, buyer offering with adverse ties, independent nonnegative seller and buyer. The objective is expected final-owner value divided by expected first-best welfare. This note proves a **strict upper bound** on the unrestricted five-cost guarantee, not a matching lower bound. The bound targets neither gains from trade alone nor an instance-independent distribution over reserves.

Let k = m + 1, use parameters 0 < a_i, x < 1 for 1 ≤ i ≤ m. Set P_0 = 1, P_i = ∏_{j≤i}(1−a_j), p = P_m. Seller costs are c_0 = 0 and c_i = 1−P_i x, cumulative probabilities F_i = p/P_i, masses f_i = F_i−F_{i−1}, with f_0 = p. For E(v) = ∑ f_i(v−c_i)^+, define a tree of independent buyer atoms. Give the root v = 1 weight 1. Each node of value v and weight w contributes, for each i ≥ 1 with c_i < v, a child of value
T_i(v) = c_i−a_i(v−c_i)/(1−a_i)
and weight w f_i(v−c_i)/E(T_i(v)). Merge identical values by adding weights; normalize all weights at the end.

**Why it works.** For v ≤ 1, (v−c_i)F_i = p x − (1−v)F_i decreases weakly with i ≥ 1. At any reserve below c_i, the only way to improve on the earliest admissible seller cost bid is to bid the reserve. In [c_{i−1},c_i), this misses i precisely up to T_i(v), including ties. The condition T_i(v) ≥ c_{i−1} follows from v ≤ 1, with T_1(v) ≥ 1−x > 0. At a lower reserve, some bid below c_i always weakly beats a bid at or above c_i. Thus every pre-shutdown missed gain at node v corresponds to one child. As the reserve passes a child value, that gain ceases to be lost and the child shuts down, losing precisely the same weighted gain. At the endpoint itself both losses occur under adverse ties. The root shutdown contributes only another nonnegative term. Hence the minimum aggregate loss is attained at reserve 0, equaling the sum L = ∑_{nonroot} w E(v); the retained welfare is B = 1 + M ∑_{nonroot} w, where M = ∑ f_i c_i. The ratio is B/(B+L). This construction is a trial family, not a proof that every instance reduces to it.

At depth one the child values are 1−x and c_1,…,c_{m−1}. A node c_i has children for costs 1,…,i−1; each such child is strictly between its predecessor cost and its own cost (unless it is the root's child). The subtree rooted at c_i contains 2^{i−1} nodes by induction. Total nodes including multiplicity are therefore 1+2^{k−2} for k ≥ 2. The five-cost example below has exactly nine distinct atoms.

**Exact instance.** Take (a_1,a_2,a_3,a_4,x) = (87341320220,112671202115,129072804143,141769916827,901996502713)/10^12. Independent enumeration by the companion Python script uses only rational numbers. For each buyer and interval of seller costs it includes every crossing of the reserve's affine profit with any later seller bid's constant profit, all cost endpoints, all shutdown points, one probe per open cell and the final tail. These suffice because welfare is constant between crossings. The 11 distinct cut points and 22 total probes establish

0.83065234636779748595 < maximum witness ratio < 0.83065234636779748596.

Thus γ₅ < 0.83065234636779748596, uniformly over all designer reserves for this instance. The left bound concerns the witness only. The instance came from numerical stationary-point search followed by rational rounding; the certificate does not assume any solver or global optimality.




[Run the exact rational checker](verify.py).
