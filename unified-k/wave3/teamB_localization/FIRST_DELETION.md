# First hazard deletion on the ordered cone

Use the threshold tree of ../../prover/DIAGONAL_TELESCOPING.md with
m ≥ 2 hazards, 1 > Y₁ ≥ … ≥ Yₘ > 0. Write t=a₁, s=1−Y₁.
Primes delete the first pair, leaving all later hazards and Y unchanged.
Let H be total nonroot weight, B=1+MH and L the sum of edge contributions.
Set R=(1+tY₁/s)^(m−1). Then

    H' ≤ R H,   B' ≤ 1+R(B−1),
    L ≤ (1−t)L' + q t Y₁(1+H).

Proof. Every word avoiding index 1 corresponds to a shortened-tree word
by decrementing its indices. Values and positive costs in this correspondence
transform by T(x)=t+(1−t)x, since T fixes the root and commutes with
the affine child construction. Matched seller masses are unchanged.
The original zero and first masses are (1−t)q' and tq', with c₁=T(s).
Thus M ≥ M' and

    E(T(x))/(1−t) = E'(x)+q't[1−x+(x−s)₊].

All shortened values x lie in [s,1]. Indeed a child of index i is
at least 1−P'_{i−1}Y'ᵢ by evaluating at parent 1. Hence E'(x) ≥ q's
and the bracket is Y₁. At each edge the original conditional weight
divided by its shortened counterpart is in [1/(1+tY₁/s),1].
Multiply along paths of length at most m−1 and sum to obtain the H
and B bounds. Matched edge contributions to L scale by 1−t times
the parent weight ratio. All unmatched edges end at 1 and each contributes
at most its parent weight times tq'(1−c₁)=qtY₁. This proves the claims.

Consequently if B ≤ KL and the shortened raw threshold B'/L' ≥ G,
then necessarily

    G [L−qtY₁(1+H)] ≤ (1−t)[1+R(KL−1)].

This is conditional on a raw lower bound G. Applying a welfare guarantee
directly to an unverified raw tree would leave a gap. The estimate also
deteriorates as s tends to zero. No uniform localization follows here.

## Exact regression

Run Python 3.12 with -B on ../verify_wave3.py. In all ten non-peak
Wave 2 cases deleting a minimum hazard raises B/L past the supplied K.
The normalized increase lies strictly between 3 and 13 on this sample.
Seven cases delete the first hazard and test the lemma. The other three
delete the second and only test the threshold change. The checker
cross-checks the affine identity at two K values with verify_unified.
These finite examples do not prove a universal bound or disprove H4.

## Removing the exponential dependence on the number of ranks

Put δ=tY₁/s and X=Σ_{i≥2} aᵢYᵢ/s. A stronger additive estimate is

    B' ≤ B + M δ X exp(X).

Indeed a shortened conditional edge weight for original index i is at
most aᵢYᵢ/s since its numerator is at most q'aᵢYᵢ and denominator
at least q's. Each length-d word is a decreasing subset, so the sum
of shortened weights at depth d is at most X^d/d! by multinomial
expansion. The fractional weight lost on each such path is at most
1−(1+δ)^(−d) ≤ dδ. Summing gives H'−H ≤ δ X exp(X), including
the favorable sign of unmatched edges. Multiply by M and use M' ≤ M.

In particular if G>K>0 and B≤KL, B'≥GL', then

    t ≥ (G−K)L / [GqY₁(1+H) + M(Y₁/s)X exp(X)].

This follows by substituting the L bound and discarding the favorable
factor 1−t on the upper bound for B'. The estimate has no explicit
rank count. It can still be weak when s is small.

For exact arithmetic replace X exp(X) throughout by the smaller bound
D = Π(1+xᵢ) Σ xᵢ/(1+xᵢ), xᵢ=aᵢYᵢ/s for i≥2. This is the derivative
at z=1 of Π(1+zxᵢ), hence bounds the depth-weighted sum directly.

## Resolving the zero-atom objection in DELETION_REVIEW

The shortened first positive cost is 1−(1−a₂)Y₂, not s. Only positive
costs with original index i≥2 are matched. For those Pᵢ=(1−t)P'ᵢ₋₁
and q=(1−t)q', so fᵢ=f'ᵢ₋₁ and cᵢ=T(c'ᵢ₋₁).
The root is the buyer value 1, never the seller cost zero.
The shortened zero atom contributes q'x to E'(x). Its two replacements
contribute, after division by 1−t,

    q'T(x) + tq'(x−s)₊ = q'x + tq'[1−x+(x−s)₊].

No affine matching of zero atoms is used. In H'−H each unmatched
original node enters with coefficient −1 and has positive weight.

## Inductive application

By ORDERED_BUYER.md the shortened B'/L' is at least
γ_{k−1}/(1−γ_{k−1}). Thus under the preceding H4 case take
G=K_D^(k−1) throughout. The original hypothesis B≤KL remains a
condition on the raw tree. A canonical violation alone need not imply it.
