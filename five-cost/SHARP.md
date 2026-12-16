# Five-cost sharpness: stitching the outer, local and diagonal arguments together

**Scope and dependencies.** This is the logical reduction, not a standalone proof. See [preliminary bound](LOWER.md), [localization](LOCALIZATION.md), [local certificate](LOCAL.md), and [diagonal proof](DIAGONAL.md). It assumes the preliminary 24/29 bound, outer localization, the local active-box certificate and the equal-profit witness construction. A separate diagonal certificate isolates and evaluates the resulting constant. Throughout, the target is the best deterministic-reserve welfare divided by first-best welfare, not the ratio of gains from trade.

Let τ_D = inf B/(B+L) over the open five-parameter equal-profit witness family, with root buyer 1, seller minimum cost 0 and normalized weights as in the witness note (B and L use unnormalized buyer weights). Write K_D = τ_D/(1−τ_D) = inf B/L. Here L is positive. Every member is a bona fide independent seller and buyer instance; hence γ₅≤τ_D. The preliminary lower bound and the strict rational witness imply

24/5 ≤ K_D < 490502/100000.

We prove γ₅≥τ_D. If not, the finite-seller canonical criterion and its pointwise four-cost prefix bound give a strictly failing high test at K=K_D after translation and scaling. By outer localization all four terms are active, there is no bypass, and

(a₁,a₂,a₃,a₄,s) ∈ [1/16,1/8] × [1/16,3/16]³ × [1/16,1/8],
R=(R₁,R₂,R₃) ∈ [63/64,1]³.

Keep K and the a_i fixed. Set P_i=∏_{j≤i}(1−a_j), P₀=1, q=P₄. Put Y_i=(1−s)∏_{j<i}R_j, c_i=1−P_i Y_i, U_i=1−P_{i−1}Y_i, f_i=q a_i/P_i, M=1−q(1+∑a_i Y_i), d=M/q. On the closed subdomain K s≥d of the displayed box in (s,R), the local certificate identifies the normalized canonical prefix at every needed threshold with the raw, unclipped recursion, including K s=d. Thus the high score

S(s,R) = ∑_{i=1}^4 f_i(1−c_i)n(U_i)

is the explicit continuously differentiable rational function from that certificate. It has a maximum on this nonempty compact domain, and that maximum exceeds 1 by the strict violation.

At a point where S>1 the local certificate gives either (i) all three partial derivatives with respect to R_i strictly positive or (ii) s<1/8 and the partial derivative with respect to s strictly positive. In case (ii) a small increase of s is feasible: at fixed R,

∂_s(Ks−d) = K−∑ a_i ∏_{j<i}R_j > 0.

In case (i) any R_i below 1 can be increased a little while preserving K s≥d, since d decreases as R_i increases. Both moves strictly raise S. Therefore at a maximizer case (ii) is impossible and all R_i=1. The diagonal must consequently admit S>1 at K_D.

On this diagonal the root's threshold children are U_i, and every nonroot node v uses the lower thresholds T_i(v) of the witness construction for the positive costs below v. Every such descendant lies in [s,U₄]; at s the raw recursion remains valid even in the equality case K s=d. Write w_v for the unnormalized weight of a nonroot node, keeping repeated nodes separately, and E(v)=∑ f_i(v−c_i)⁺. For each nonroot node the raw recursion and the child-weight identity give

w_v E(v)n(v) = K_D w_v E(v)−M w_v + ∑_{children t of v} w_t E(t)n(t).

Summing over all nonroot nodes cancels all left-hand terms except those at the root's children. Their sum is S, since w_{U_i} E(U_i) = f_i(1−c_i). Hence

1−S = 1 + M∑_{nonroot} w_v − K_D ∑_{nonroot} w_v E(v) = B−K_D L ≥ 0.

The last inequality holds by definition of K_D. This contradicts S>1 and proves

γ₅ = τ_D.

This logical conclusion does not require attainment or uniqueness on the diagonal; those come separately from the diagonal localization and Hessian certificate. In particular, diagonal uniqueness does **not** by itself imply uniqueness of unrestricted worst-case seller/buyer pairs.
