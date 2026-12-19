# Lowering the first positive cost

Under RECORD_MASS's hypotheses c<31/200. We use that note's
notation, in particular Q=q/F₁ and C=1/F₁. Put T=C(1+H)/Q.
Use J from INACTIVE_STATIONARY, including also suffix nonroots
with v=c as zero-gain parents. They add zero to all sums with
a factor ℓ. Write e_J=Σ_J wℓ, Z=R−uℓ and n₁=K−δ/Z.

## One-sided test with the higher costs fixed

Replace c by c−εQx with fixed probabilities, keeping qx as
the original unit. All suffix arguments v≥c can stay fixed.
At those reserves the feasible prices and acceptance probabilities
are unchanged. At all parents v>c the first cost remains the
best positive-cost bid when available. Thus a retained first
leaf follows its cutoff, whose velocity is −x. At v=c add
the newly available first edge with child at this same moving
cutoff (the limiting score is n(c)>0). Ignore discarded edges.

The normalized mean has velocity −u. The normalized denominator
and first edge gain at each suffix nonroot both have right
derivative u. The high first branch is discarded. The movement
of the leaf contributes −uℓδ/Z² locally, separate from mean
variation. By frozen unfolding, dividing by u, optimality yields

    0 ≥ H + Σ_suffix nonroot w(K−n_v) + Σ_J w(n₁−ℓδ/Z²)
      = T + Σ_J w n₁ − (1+u) Σ_J wℓδ/Z².

Here the radial identity subtracts the contribution of the
first leaves, u Σ_J wℓδ/Z². Fixed-R stationarity gives
R Σ_J wℓδ/Z²=K e_J−RT/Q. Since Q+1+u=2,

    K(1+u)e_J ≥ 2RT/Q + R Σ_J w n₁.                         (1)

## Charging the child scores

Put D=K−δR/Z². We have n₁≥D and n₁≥0. Wherever D>0,
uℓ/R<1−√b≤(1−b)/(1+b). Since ℓ≤1, in all cases
R n₁≥max(R,u(1+b)/(1−b)) ℓD. By stationarity Σ_J wℓD=RT/Q.
Define

    f=[2+max(R,u(1+b)/(1−b))]/(1+u).

By (1), K e_J≥f RT/Q. First leaves have total weight at
least u e_J/R. Inserting H≥Hs+u e_J/R shows that
1−u f C/(K Q²)>0 and, writing F*=f/(1−u f C/(K Q²)),

    e ≥ e_J ≥ F* RC(1+Hs)/(K Q²).

## Exact test

Run python3 -B verify_price.py: PASS 249. Use RECORD_CAP and
RECORD_MASS for the initial box and the preexisting tests.
The variable factor uses lower bounds on f and F* (upper u in
the denominator 1+u, lower u in the positive feedback term).
The 18 fixed refinement passes additionally reject an impossible
upper e and update a=R Hs+e using the new lower e. As before,
the variable H in the checker bounds Hs below. No limiting
iteration is assumed.
