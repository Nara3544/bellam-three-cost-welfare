# Excluding very small hazards at the eight-cost diagonal milestone

**Result.** In the equal-profit staircase family with eight seller costs (one at zero and seven positive hazards), every hypothetical interior minimizing point below `K*=204903/45097` in welfare odds, equivalently below 81.9612% in the welfare ratio, has each hazard strictly greater than **`1/4500`**. This improves the baseline floor `3/50000` by a factor `100/27`. This is a candidate-region exclusion within this family, not a proof of the full diagonal lower bound, an assertion that the hypothetical point exists, or a statement about unrestricted eight-cost sellers. The stronger preliminary width `1/3900` is not claimed.

Baseline: [`966b7b1`](https://github.com/Nara3544/bellam-three-cost-welfare/tree/966b7b1ff457a50235b5e0ed1ea742105c612660).
## Dependencies

At the putative minimum [DIAG_STATIONARY §10](../DIAG_STATIONARY.md#10-scalar-restrictions-using-the-tree-flow) bounds the seven-hazard sum by `177/512≤A≤403/512` and gives `r>19/1000`. [FAMILY-INTERIOR](../../../continuous/rate/FAMILY-INTERIOR.md) supplies strict activation at the interior minimizing point and the prefix gain bound. [DIAG_NEAR_FACE](../DIAG_NEAR_FACE.md) §§1–2 and §9 supply exact deletion and the derivative estimate, using [the seven-cost diagonal odds floor](../../../seven-cost/DIAGONAL-LOWER.md) `231/50`.

## Proof

Write q=∏(1−a_j), x=1/(1+r), M for seller mean, and d=(1+r)(1/q−1)−A, so M=qx d. Choose a fixed coordinate and let t increase from zero to its original value t1, keeping all other hazards and r fixed. Let A(t) be the varying sum. Put R(t)=B(t)−K*L(t), and let G be the normalized gain sum with L=qxG. By the arbitrary-index deletion identity at t=0 and the seven-cost odds floor,
    R(0) ≥ (231/50−K*) L(0)
         ≥ (231/50−K*) q(0)x (A(t1)−t1).
Only the root gain is used in the last inequality. The targeted small t1 guarantees at least one other positive hazard, since A(t1)≥177/512.

Cover the actual initial A=A(t1) with one of the adjacent closed slabs [A_lo,A_hi]=[j/512,(j+1)/512] for 177≤j<403. At that original point AM–GM gives 1/q≥P=(1−A_lo/7)^−7. Activation d<K*r, with K<K*, yields r≥R_lo=max{19/1000,(P−1−A_hi)/(K*+1−P)}. To check the substitution, rearrange d<K*r to (K*+1−1/q)r>1/q−1−A with positive numerator, and decrease 1/q to P and increase A to A_hi. Since r is fixed, this lower bound applies to the entire transport path. All actual A(t)≤A_hi along the path. The comparison denominator K*+1−P is positive because strict activation makes K*+1−1/q positive and P≤1/q. The rational checker also verifies it for each slab.

Set T=(1+A_hi/7)^7 and V=T(1+A_hi²/(2R_lo)). The path-weight derivative bound from DIAG_NEAR_FACE §9 gives ∑|W'_v|≤V and its denominator estimate gives |D'_v|≤1 for D_v=r+β_v≥r, where W_v is normalized incoming gain of a nonroot node. Also G=∑ W_v≤Gcap:=A_hi+(3/14)A_hi². Indeed, the prefix estimate at zero deficit gives G≤A+(A²−∑a_j²)/4; Cauchy's inequality gives ∑a_j²≥A²/7. By the binomial expansion, T−1 is no smaller than Gcap here. The bound extends to the zero-hazard endpoint by continuity. The derivative estimate for W_v is the established one, with no improvement of the individual path-factor derivatives.

For clarity, the residual derivative bound being reused is
    R'(t) ≥ Σ_v[(M/D_v−K*qx) W'_v − M W_v D'_v / D_v²].
Indeed q'≤0 and M'≥0 along the path. Activation at t1 gives M(t1)<K*r q(t1)x; as M is nondecreasing and q is nonincreasing, M(t)≤K*r q(t)x throughout. Thus 0≤M/D_v≤K*qx, and
    R'(t) ≥ −K* q(t)x [V + Gcap/R_lo]
           ≥ −K* q(0)x [V + Gcap/R_lo].
The last inequality has the correct direction because q(t)≤q(0) and the multiplier is negative. Combining with the boundary estimate and dividing by q(0)x>0 proves that if t1≤1/4500 then
    R(t1)/(q(0)x) ≥ (231/50−K*) (A_lo−1/4500)
                        − (K*/4500)(V+Gcap/R_lo).
The right-hand side is strictly positive on all 226 slabs by exact arithmetic, with minimum >61/100000. That contradicts K<K*. Every coordinate can be removed in this argument, so the bound applies uniformly to every rank.

## Reproduction

From this directory, run Python 3.12 (standard library only):

    python3 -B verify_near_face_4500.py
    python3 -B audit_near_face_4500.py

Both programs check all 226 closed slabs, with minimum normalized residual margin strictly greater than 61/100000, and exit nonzero on failure. The second uses the equivalent rational critical-width test. See [AUDIT.md](AUDIT.md) for the independent checks. The checker certifies the finite inequalities; the transport and the link to the older results are mathematical arguments, not claims of Lean verification.
