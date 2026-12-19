# Why deletion screens cannot finish the ordered neighborhood

Fix k≥4 and any minimizing diagonal at τ=τ_D^(k). For every nonempty
D the seller-only upper bound in TREE_DILUTION.md strictly exceeds
γ_{k−|D|}−τ. Consequently all of those necessary conditions hold
throughout a relative neighborhood in the ordered cone, including
strictly nondiagonal sellers.

**Proof.** Take the full diagonal buyer tree at the minimizer. Its
ratio is τ by ORDERED_BUYER.md. Strict activation follows from
../../prover/PREFIX_REDUCTION.md §1. Its first children have values
s,c₁,…,c_{m−1} and positive weights. The inequalities for the welfare
floor hold weakly, since a reserve between c_m and 1 achieves the
minimum loss. The seller-only bound therefore dominates the actual
weighted average of r(v), with weights proportional to node welfare.

If D is proper, g=γ_{k−|D|}≤γ₂<1. At the child s<c₁ every deleted
rank j has dⱼ(s)>0 because all replacement costs are strictly below
cⱼ. Hence the term (1−g)Σ fⱼ E dⱼ discarded from (1) of
PREFIX_REDISTRIBUTION.md is strictly positive. This gives the result.

If D is all positive ranks, C_D(v)=E(v)−qv. At reserve zero the
root and all other nodes trade only cost zero, since qv exceeds
the profit of any positive cost bid by at least qs. Thus the actual
weighted average of r is exactly 1−τ. But the branch with first
child c₂ has a positive-weight descendant from rank 1 below c₁.
Its r is zero while r(c₂)>0. Replacing all values in that branch
by the branch maximum in the ratio estimate is strictly lossy.

Finally θᵢ=1−Pᵢ₋₁Yᵢ on the ordered cone, so all bounds are
continuous there under strict activation. There are finitely many D.
The assertion concerns the specific screens, not the exact canonical
test. It makes no assumption that H4 already holds at k.

## A local alternative that also handles bypass

Fix a minimizing diagonal and K=K_D^(k). Let U₀=0, U₁=s,
Uᵢ=cᵢ₋₁ for i≥2. Assume only the following contact conditions
on the diagonal canonical envelope n (scaled as in PREFIX_REDUCTION):

    Σ zᵢ n(Uᵢ)=1,    n(Uᵢ)>n(Uᵢ₋₁) for every 2≤i≤m.           (A)

Then some full neighborhood excludes high violations from **all**
unordered sellers. More precisely for a sequence converging to this
diagonal with Yᵢ<Yᵢ₊₁ at a fixed index i, the limsup of S is at most

    1 − zᵢ₊₁ [n(Uᵢ₊₁)−n(Uᵢ)].

**Proof.** Choose b strictly between the limiting c_m and 1. For
nearby sellers the positive-cost profits qYⱼ−(1−v)Fⱼ strictly
decrease with j simultaneously for 0≤v≤b. For v>cⱼ the adjacent
cutoff tⱼ(v)=v−(v−cⱼ)/(1−aⱼ) therefore lies above cⱼ₋₁
(including j=1 by s>0 and continuity), and equals θⱼ(v).
The scaled envelope varies uniformly continuously with the parameters
on the needed prefix. Here are details to avoid assuming continuity
at a high-value bid tie. On a closed small parameter box start with
n⁰=0 on [0,b], then take n^{l+1}(x) to be the maximum of zero and
the running supremum through x of

    K + [Σ fⱼ(v−cⱼ)₊ nˡ(tⱼ(v)) − M]/E(v).

For v≤cⱼ insert argument min(v,cⱼ) instead, which joins continuously.
Near zero the score is uniformly negative as M stays positive and
the sum vanishes. Hence every iterate is jointly continuous by taking
running maxima of the clipped continuous score. Each recursive call
with nonzero coefficient moves below cⱼ, strictly reducing the number
of positive costs below its input, so m+1 iterations suffice. This
also applies on the artificial extension from c_m to b.

At v=1, if a bid misses j it has acceptance at most Fⱼ₋₁ and must
beat or tie bidding cⱼ. Thus θⱼ(1)≤max(0,1−qYⱼ/Fⱼ₋₁).
When Yᵢ<Yᵢ₊₁ no bid covering just through i can maximize, as
bidding cᵢ₊₁ strictly dominates such a bid whenever it is feasible
to miss i+1. Thus missing i+1 requires acceptance at most Fᵢ₋₁,
giving θᵢ₊₁(1)≤max(0,1−qYᵢ₊₁/Fᵢ₋₁)→Uᵢ (the upper bound
converges). Combine the bounds by monotonicity and joint continuity
of n. A subsequence fixes the offending index, proving the claim.

Condition (A) is sufficient. Its verification at every minimizing
diagonal remains an obligation. Strict raw increase on [s,U_m]
together with strict activation implies (A) by telescoping.

Here unordered means at least one strict inversion Yᵢ<Yᵢ₊₁.
On the low prefix the iterates equal the envelope by induction on
the number of positive costs strictly below the argument. The first
iterate is exact for zero such costs and the next iterate is exact
for one additional cost, by the running maximum recursion.
