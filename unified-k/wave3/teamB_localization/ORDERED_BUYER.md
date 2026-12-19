# A buyer certificate on the entire ordered cone

For m=k−1 positive costs let 1>Y₁≥…≥Yₘ>0, 0<aᵢ<1,
Pᵢ=Π_{j≤i}(1−aⱼ), q=Pₘ, Fᵢ=q/Pᵢ, cᵢ=1−PᵢYᵢ, c₀=0.
Write f₀=q, fᵢ=Fᵢ−Fᵢ₋₁, M=Σfᵢcᵢ, E(v)=Σfᵢ(v−cᵢ)₊.

**Claim.** For the adverse tie rule the raw tree realizes welfare ratio
B/(B+L). In particular B/L ≥ γ_k/(1−γ_k). Neither activity nor
monotonicity of the raw recursion is assumed.

Start at value 1 with weight 1. At each value v make a child for
each positive cost cᵢ<v, with value u=v−(v−cᵢ)/(1−aᵢ) and
weight w_child=w_parent fᵢ(v−cᵢ)/E(u). Indeed

    cᵢ > u ≥ 1−Pᵢ₋₁Yᵢ ≥ cᵢ₋₁,    u ≥ 1−Y₁ > 0.

Thus ranks decrease and the tree terminates. Keep repeated labels
and sum their weights when forming the buyer law. Set H=Σ_nonroot w,
L=Σ_nonroot w E(v), B=1+MH. Normalize weights by Z=1+H.

At any node v the profits at positive cost bids are
qYᵢ−(1−v)Fᵢ, nonincreasing in i. When R<v the reserve bid earns
positive profit. For each cᵢ<v, if R<cᵢ₋₁ the preceding cost bid
weakly dominates every bid covering i and wins ties by lower acceptance.
If cᵢ₋₁≤R<cᵢ, compare R to cᵢ directly, since these maximize profit
among bids missing and covering i respectively. The cost is missed
exactly for R≤u. For R≥cᵢ it is covered. If R≥v opt-out wins and
loss is E(v). These cases also handle equality at a preceding cost.

Summing with unnormalized weights gives total loss

    E(1) 1[R≥1] + Σ_nonroot w E(v) (1[R≥v]+1[R≤v]).

Each term in the sum counts once or twice. The minimum L is attained
at R=0. First-best welfare before normalization is ZM+E(1)+L=B+L.
This proves the claim by the definition of γ_k. This extends the
adverse-tie argument of ../../prover/DIAGONAL_TELESCOPING.md Thm 4.
It does not identify the worst buyer for a fixed seller.
