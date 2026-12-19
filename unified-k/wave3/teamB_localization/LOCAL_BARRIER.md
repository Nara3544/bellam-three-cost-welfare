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
