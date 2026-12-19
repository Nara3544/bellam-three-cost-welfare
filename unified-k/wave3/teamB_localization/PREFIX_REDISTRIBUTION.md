# Deleting arbitrary positive ranks by proportional redistribution

Use the adverse-welfare convention of ../../../finite-support/THEOREM.md.
Let 0=c₀<…<c_{k−1}, fᵢ>0, Fᵢ=Σ_{h≤i}fₕ. Let V be independent
with finite mean, W*=E max(C,V)>0, and ρ=sup_R W_R/W*.
Choose any nonempty subset D of positive ranks. Write n=k−|D|,
g=γ_n. For each j in D put

    πᵢ = unit mass at cᵢ                                  if i∉D,
    πⱼ = Σ_{i<j} (fᵢ/F_{j−1}) πᵢ                        if j∈D,
    dⱼ(v) = max(v,cⱼ) − ∫ max(v,x) πⱼ(dx) ≥ 0.

For positive merged first best,

    (g−ρ)W* ≤ Σ_{j∈D} fⱼ E[(V−cⱼ)₊ − (1−g)dⱼ(V)].        (1)

**Proof.** Delete ranks in D in descending order. Each time distribute
the entire current mass of j proportionally over all lower ranks.
Earlier steps scale this lower prefix uniformly, so each original
mass labeled j ends with distribution πⱼ. Individual deletions multiply
the current acceptance function by Fⱼ/F_{j−1} below cⱼ and by
one at or above cⱼ. Consequently the total multiplier is positive
and nonincreasing in the bid price.

At R<v the old optimal profit is positive. The smallest old maximizing
bid p dominates every higher bid after multiplication, since the latter
either has nonpositive profit or receives a weakly smaller multiplier.
Adverse ties therefore give a new bid at most p. For R≥v both opt out.
Every originally missed retained rank stays missed. Counting only their
original masses and discarding additional nonnegative losses proves

    L'_R(v) ≥ L_R(v) − Σ_{j∈D} fⱼ(v−cⱼ)₊.

The merged first best is W*'=W*−Σ_{j∈D} fⱼ E dⱼ(V). Integrate,
take infima in R and use inf_R L'_R ≤ (1−g)W*' to obtain (1).
If V=0 almost surely the original ratio is one, so no strict
counterexample is lost by requiring positive merged first best.

**Stronger simultaneous bound.** Write p_R(v) for the old adverse bid
and use p=−∞ for opting out. For every R the decrement L_R−L'_R
is at most

    A_D(v,p) = Σ_{j∈D} fⱼ [1{p<cⱼ}(v−cⱼ)₊
                        − ∫_{x>p} (v−x)₊ πⱼ(dx)].

Indeed the new bid is at most p even when a deleted rank was the old
bid, so all redistributed portions above p remain missed. In (1)
one may replace Σ fⱼ E(V−cⱼ)₊ by sup_R E A_D(V,p_R(V)).
This follows by applying the pointwise comparison at a sequence
minimizing merged loss. For finite buyers this supremum needs only
the finitely many bid acceptance patterns. It cannot generally be
replaced by a sum evaluated at unrelated reserves without weakening it.

**Inductive filter.** If ρ<τ<γ_{k−1}, each singleton deletion forces
fⱼ E(V−cⱼ)₊ > (γ_{k−1}−τ)W*. Hence fⱼ>γ_{k−1}−τ for every j>0.
For V≤1 and cⱼ<1 put zⱼ=fⱼ(1−cⱼ)=q aⱼYⱼ. Sorting these z's
in increasing order gives, for every 1≤r≤k−1,

    z_(1)+…+z_(r) > γ_{k−r}−τ.

Indeed (V−cⱼ)₊≤(1−cⱼ)V and E V≤W*. For costs ≥1 use
zⱼ=fⱼ(1−cⱼ)₊, which rules them out already at r=1.
The inequalities constrain arbitrary sellers, including bypass cases.
They alone do not imply equality of the Y coordinates.

## A sharper seller-only test for separated deletions

For V≤1 set zⱼ=fⱼ(1−cⱼ)₊. For any nonempty D define

    C(D) = max_{i=0,…,k−1} Σ_{j∈D, j>i} zⱼ Π_{i<h<j, h∉D}(1−aₕ).

Then ρ<τ<γ_{k−1} implies C(D)>γ_{k−|D|}−τ.

Indeed, for j>i in D the probability that πⱼ lands at or below i
is the displayed product. Starting with all mass through i below
the cut, track the fraction of the original prefix through h ending
below the cut. At a retained h>i it is multiplied by F_{h−1}/Fₕ.
At a deleted h it stays unchanged by the recursion for πₕ.
For an old bid covering through i, each deleted j>i contributes at
most fⱼ(v−cⱼ)₊ times this probability to A_D, since a redistributed
portion still above i loses at least its original gain. For j≤i
the contribution is zero. Opt-out gives A_D≤0. Consequently
A_D≤v C(D), proving the assertion by (1) with the stronger bound.

For a pair j<l, writing P=Π_{j<h<l}(1−aₕ), this is simply
max(zⱼ+P z_l,z_l)>γ_{k−2}−τ. More generally compute C in one
backward scan starting from zero. At a deleted rank add zⱼ, and
at a retained positive rank multiply by 1−aⱼ. Keep the largest
intermediate value including the initial zero.

## Reproduction

Run python3 -B verify_redistribution.py. It enumerates every nonempty
deletion set on the stated grids, tests direct bids at all reserve
breakpoints and interval midpoints, and checks the mass transformation,
bid order and loss bounds. This is regression evidence, not the proof.

## Separation without enumerating subsets

Fix r and a certified lower bound b≤γ_{k−r}−τ. If b≥0, scan the
positive ranks backwards, retaining for each deletion count only
the smallest current sum among suffix choices never exceeding b.
Initially the only state is (0,0). At j send (d,u) to
(d,(1−aⱼ)u) and, if d<r and u+zⱼ≤b, to (d+1,u+zⱼ).
Both maps preserve order and the acceptance constraint is downward
closed, so a discarded larger state cannot enable any new continuation.
A final state at count r is equivalent to some C(D)≤b and excludes
the seller as a strict counterexample at τ. This uses O(kr) arithmetic
and O(r) memory for a fixed r. A missing state is inconclusive.

## Review clarification

Here R≥0, W_R=W*−E L_R(V) and γ_n takes the infimum over sellers
with **at most** n costs as in ../../prover/PREFIX_REDUCTION.md §0.
Those feasible classes are nested, giving γ_{n+1}≤γ_n without any
strict monotonicity assumption. Acceptance patterns are piecewise
constant in R for finite buyers, although the price itself can track R.
