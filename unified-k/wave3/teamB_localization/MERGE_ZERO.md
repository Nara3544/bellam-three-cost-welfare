# An unconditional first-mass bound for the actual welfare problem

Let an adverse-tie instance have k≥3 costs 0=c₀<c₁<… with masses
fᵢ>0 and any independent nonnegative finite-mean buyer V. Write W*
for first-best welfare, W_R for realized expected welfare, and
ρ=sup_R W_R/W*. Then

    (γ_{k−1}−ρ) W* ≤ f₁ E[(V−c₁)₊] − (1−γ_{k−1}) f₁ E[(c₁−V)₊].   (1)

**Proof.** Move the entire c₁ atom to zero, retaining all other atoms
and the same buyer law. Denote the merged quantities by primes.
Fix v,R. If R≥v both buyers opt out. For R<v and R≥c₁ feasible
profits are unchanged. For R<c₁ and R<v separate bids below c₂
from those at least c₂. The upper group is unchanged. The best lower
profit in the new problem is (v−R)(f₀+f₁), at least the old best
max{(v−R)f₀,(v−c₁)(f₀+f₁)}. Lower bids win cross-group ties under
the adverse convention. Thus no previously missed cost of rank ≥2
becomes traded. Rank zero always trades when R<v. Consequently the
first-best loss satisfies

    L'_R(v) ≥ L_R(v) − f₁(v−c₁)₊.

For R≥v this also follows from E'(v)≥E(v). Meanwhile
W*' = W* − f₁ E[(c₁−V)₊]. Integrate and take infima over R.
Since inf_R L'_R ≤ (1−γ_{k−1})W*', rearrangement gives (1).

In particular for ρ<τ<γ_{k−1}, necessarily

    f₁ > (γ_{k−1}−τ) W* / E[(V−c₁)₊] ≥ γ_{k−1}−τ.

The denominator must be positive by (1). For V≤1, W*≥E[V]
and (v−c₁)₊≤(1−c₁)v when c₁<1, so f₁(1−c₁)=q a₁Y₁
is strictly greater than γ_{k−1}−τ. This last version requires the
bounded buyer normalization. The first bound does not. No raw-tree,
activity, order or attainment assumption enters the argument.
