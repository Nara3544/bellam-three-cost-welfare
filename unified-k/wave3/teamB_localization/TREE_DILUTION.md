# Deletion bounds for the canonical failure buyer

Use the normalized strict high violation from ../../prover/PREFIX_REDUCTION.md
at τ=K/(1+K)<γ_{k−1}, and the unnormalized buyer Q in (F) of
../../../finite-support/THEOREM.md, with root mass one at 1. Write
W(v)=M+E(v), m=k−1, zᵢ=fᵢ(1−cᵢ), θᵢ=θᵢ(1), and let I be the
positive ranks with n_K(θᵢ)>0. Equivalently θᵢ>M/(qK), since
the activation level lies below c₁. Put h=max_{i∈I} θᵢ<1.
The strict test forces I nonempty.

For each i∈I the first child has value uᵢ≤θᵢ and mass zᵢ/E(uᵢ).
Every descendant in that branch is no larger than θᵢ, because the
next threshold is at most the next cost, strictly below its parent.
Consequently the branch welfare Tᵢ obeys

    Tᵢ ≥ tᵢ := zᵢ(1+M/E(θᵢ)).

The total first best T=1+Σ Tᵢ also satisfies

    T > (K+1)/(K−M/E(h)).

Indeed at a reserve strictly between max(h,c_m) and 1 only the root
trades and all its costs trade. Hence the loss is the integral of E
over nonroot nodes, at most (T−1) E(h)/W(h), and strictly greater
than T/(K+1). This proves positivity of the denominator as well.

For any nonempty deletion set D define C_D(v) by the backward scan of
PREFIX_REDISTRIBUTION.md replacing zⱼ by fⱼ(v−cⱼ)₊. Set
r(v)=C_D(v)/W(v), b=γ_{k−|D|}−τ. Then necessarily

    b < r(h) + [C_D(1)−r(h) − Σ tᵢ(r(h)−r(θᵢ))] / T.      (2)

Indeed (v−c)₊/W(v) is nondecreasing for every c≥0, since W(v)/v
is nonincreasing on v>0. The scan is a maximum of nonnegative
linear combinations of these ratios after division by W(v).
The pointwise A_D bound in PREFIX_REDISTRIBUTION.md is C_D(v).
Drop the nonpositive first-best correction in (1) there to get
bT < C_D(1)+Σ Tᵢ r(θᵢ), which gives (2). A seller-only upper bound
on the right uses the positive part of the bracket and replaces T
by max(1+Σ tᵢ,(K+1)/(K−M/E(h))). This never exceeds C_D(1).

In particular D={m} gives r(h)=0, so

    z_m > (γ_{k−1}−τ) max(1+Σ tᵢ,(K+1)/(K−M/E(h))).

More generally this holds with z_m replaced by C_D(1) and the
corresponding gap whenever all deleted costs are ≥h. The buyer
normalization and the specific failure construction matter. No such
root-mass assertion is needed for the original redistribution lemma.

## Strict improvement example

Take k=3, a=(1/4,1/25), Y=(87/100,86/100), K=113/20.
Use the proved lower bounds γ₂≥67/77 and γ₁=1 from
../../prover/PREFIX_REDUCTION.md. All plain subset tests pass at
these bounds, but for D={2} the refined upper bound satisfies

    44272800/2423631329 < 30/1463 < 387/15625,

where the middle term is 67/77−τ and the last term is z₂.
This excludes a strict high violation at 1 for this seller and K.
It does not establish a new sharp value for k=3. Run Python 3.12
with -B on verify_dilution.py for the example and the 158 subset
checks on the ten ordered Wave 2 trees. Those checks compare against
the actual weighted scans on full trees, without assuming that the
full tree is the canonical failure tree.
