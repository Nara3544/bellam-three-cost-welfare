# Excluding a strict first record under full high activation

Take any attaining seller as in TERMINAL_GLOBAL with k≥8 and
n(θ₁(1))>0. Then Y₁≤max_{i>1}Yᵢ. The suffix may have arbitrary
gaps and bypasses. This does not rule out Y₁ strictly below the
maximum.

Suppose instead that x=Y₁ is strictly largest. Use r=1/x−1,
u=a₁, R=r+u, yᵢ=Yᵢ/x, A=Σaᵢ, a=Σ aᵢ yᵢ, C=(1+r)/q,
δ=C−1−r−a=M/(qx), K=γ_k/(1−γ_k)≤κ=91/20. The first
cutoff is s=1−x. Thus δ<Kr. Take the frozen maximizing tree of
TERMINAL_GLOBAL, using normalized denominators E/(qx), normalized
edge gains gᵢ=aᵢ(yᵢ−h/Pᵢ)₊ at v=1−xh and total nonroot weight H.

Every positive edge to rank i>1 can select a value ≥c₁:
the preceding first price beats every higher cost price at v≤1,
and the envelope is strictly increasing to c₁ from s. In fact no
maximizing value at this edge lies below c₁. Rank-one children
are leaves at their cutoffs since these lie in [s,c₁]. Thus
all positive-gain edges have a positive child. Write G=Σ w(r+β)
over nonroots with β=1−h+Σ gᵢ. Unfolding the high equality gives

    KG=C+δH,   Σ_nonroot w(1−h)=a−rH.

The second identity cancels edge flows. In particular u/r≤H≤A/r.
As in UNIFORM, activation implies exp A−1<K and A<9/5. Also
A≥1/(K+1)>1/8 by the high equality. We have r≥A²/(2κ)
and H≤2κ/A<128. The gain bound below gives r<4 as in FIRST_SIGN.

## Gain bound allowing arbitrary cutoffs

    G ≤ g=A+∫_u^A p²/[2(r+p)] dp.

Use the frozen recursion with K=1 and δ=0. The high sum in these
units is G. At a node selected by rank i let p=Σ_{l<i}a_l,
p_l=Σ_{j≤l}a_j. The first-level price coordinate h≥P_{i−1} yᵢ, since
missing i must beat bidding cᵢ at the parent value ≤1 with
acceptance ≤F_{i−1}. At the root parent this is immediate;
for lower parents v, the upper cutoff v−(v−cᵢ)/(1−aᵢ)
can be higher. Accordingly we use h≥P_{i−1}yᵢ only for
**first-level children**.

For every selected node of rank i the modified score is ≤1+p:
each child score is ≤1+p by induction and Σ g_l≤p(1−h).
This yields 1+(1+p)Σg_l/(r+1−h+Σg_l)≤1+p.
At a first-level child put h₀=P_{i−1} yᵢ. The normalized
intensities g_l/(r+1−h) for l<i are bounded by the ones at
h₀ with y_l replaced by 1, by monotonicity. Their weighted
sum with coefficients 1+p_{l−1}, divided by one plus their sum,
is therefore at most the corresponding full ratio provided that
full ratio is ≤1: removing intensity of coefficient ≥1 cannot
increase such a ratio. By the telescoping identities of LAST-SPLIT
§2 the full ratio is at most

    [p(1−yᵢ)+p²/2]/[r+p+1−yᵢ].

This is ≤1 for p≤1. For p>1 it suffices that p²/2≤r+1,
immediate for p≤7/5 and otherwise from
r≥(A²/2+A³/6)/(κ−A−A²/2) at A≥7/5.
Multiplying one plus this ratio by yᵢ gives at most
1+p²/[2(r+p)], since yᵢ p/(r+p+1−yᵢ)≤1.
Sum with weights aᵢ and integrate the increasing function,
omitting the first zero term. This proves the bound.

## Two stationarity identities and a one-sided variation

Call the tree without first-rank leaves the suffix. For each suffix
node, including the root, write ℓ=(v−c₁)/(1−c₁), z=R−uℓ.
Let e=Σ_nonroot suffix wℓ, W=Σ_suffix w. The removed children
have incoming gains uℓ and denominators z. Cancelling flows on
the suffix and bounding each nonroot outgoing gain by aᵢℓ gives

    R(W−1)+e=a−u,   G−a≤Ae,
    H=W−1+uΣ_suffix wℓ/z,
    (1−u−u²/r)e ≤ a−RH+u²/r ≤ (1−u)e.                        (1)

For the last display substitute W and use 1/R≤1/z≤1/r on
the nonroot terms. In the suffix the normalized denominator is
R+ℓ+Σ_{i>1}gᵢ.

Vary r with hazards and y fixed, then vary u keeping R and the
remaining hazards and y fixed. In both cases suffix coordinates
ℓ stay fixed. Indeed the prices and bids from c₁ upward transform
by the same increasing affine map fixing 1. Their acceptances
scale by a common factor (in fact unchanged for ranks ≥1).
The preceding first price dominates higher bids whenever feasible,
so the cutoff for every higher rank is determined at or above
c₁. The frozen arguments remain allowed under both variations.
Take the first leaves at their new cutoffs. The normalized high
sum is KG−δH≤C with equality initially. Radial differentiation
as in FIRST_IDENTITY gives, with T=(1+H)/q,

    T−H=Σ_nonroot w(K−n(v)) ≤ δ Σ_nonroot w/(r+β).          (2)

For fixed R the suffix weights and gains do not change, G'=1+e,
H'=RΣ wℓ/z², C'=δ'=R/[q(1−u)]. Hence

    K(1+e)=R T/(1−u)+δ R Σ_suffix wℓ/z².                     (3)

Finally raise c₁ alone, keeping other costs and masses fixed.
All suffix arguments can stay fixed. For any actual higher edge
its cutoff is strictly above c₁ by strict domination at c₁,
and its calculation above the new c₁ is unchanged. At a selected
value equal to c₁, use the smooth extension adding the signed
rank-one gap to both numerator and denominator as in the ordered
adjoint. This only lowers the first-order score: the added gap
is negative and its bracket tends to K−n(c₁)+n(c₁)=K>0.
Equivalently the derivative w.r.t. Y₁ from below of this extension
must be nonnegative. Dividing by q u, FIRST_IDENTITY's rank-one
calculation applies verbatim (higher arguments fixed; restore only
the missing first leaves via (2)). Thus

    0 ≤ J₁ = T + KW − δ Σ_suffix w(R+ℓ)/z².

Since R=z+uℓ and RΣ w/z=1+H, substitution from (1),(3) gives

    0 ≤ R J₁/K =
      (1+H)[2R/((1−u)q)−δ]/K + r+a−1−u−(2+u)e.                (4)

## Scalar contradiction

Run verify_first_global.cpp using the HYBRID_BOX interval protocol
(with the finer split cutoff 10⁻⁶, |k|≤26 for log reduction).
The four variables are A,r,u,H. The code uses t≤1/q≤th, c≤C,
d≤δ≤dh, kl≤K and G as a lower bound on the true G. These follow
from exp(A−u)/(1−u), δ≥A²/2, KG=C+δH and the gain integral.
The lower al on a uses δH≤κg−c and a≥rH. The e interval follows
from (1) including (1+A)e≥G−RH+u²/r. Apply (3) in both directions
using the root contribution 1/r² and the nonroot bounds
e/R²≤Σ_nonroot suffix wℓ/z²≤e/r². The upper dh from (3) uses
δ/R<K so replacing e by its upper bound on the RHS of
δ(R/r²+e/R)≤K(1+e)−RT/(1−u) is safe after rearrangement.
For (2) use the chord from FIRST_SIGN with β∈[u,A+1] on suffix
nonroots and correction u/(rR) on first leaves, whose mass is
at most u(1+e)/r. The final test strictly contradicts (4).

Observed PASS 11181047 including internal boxes after review.
For δ the subtraction uses A_upper. For the upper bound on δ
from δH≤κg−c the divisor must be H_lower (skip at zero),
since the numerator is nonnegative at every feasible point.
