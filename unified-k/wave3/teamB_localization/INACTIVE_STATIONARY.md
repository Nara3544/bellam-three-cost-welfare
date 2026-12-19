# Stationarity with a missing first high leaf

Assume an attaining seller with k≥8, first high rank inactive,
and Y₁≥max_{i>1}Yᵢ (ties allowed). Then l=1 in LIVE_BLOCK by
the least-acceptance convention. With that note's Q=q/F₁,
C=1/F₁, c=c₁, h=M/(qK), we have

    √[(1−Q)C/(KQ²)] + √(h/c) < 1,     Q>16/25.

This replaces the clean subcase suggested in INACTIVE_INSERT §9:
c≤h is already impossible by LIVE_BLOCK. We must keep low leaves.

Use FIRST_GLOBAL's x=Y₁, u=1−Q, R=c/x, so x=Q/(1−c)
and 1/x=1+R−u. Keep R, the later hazards and y_i=Yᵢ/x
fixed as u varies in both directions. Thus F₁ and later
cumulatives stay fixed, and all prices from c upward move by
the affine map fixing 1 and mapping c to its new value.
The first cost beats or ties every higher cost at every parent
value ≤1 when feasible. Thus each positive gain of rank i>1
has cutoff ≥c, and its selected argument is ≥c since the
envelope increases strictly up to c from h. Map all such
arguments affinely. Feasibility at their reserves follows by
conjugating prices ≥c, including ties. The first cost retains
its weak record. At a parent v≥c put ℓ=(v−c)/(1−c), fixed
under the map. A retained rank-one leaf must be at the cutoff
(c−uv)/Q=x(R−uℓ), strictly between h and c. Move it to the
new cutoff. Ignore all discarded leaves even at activation
equality, including the root's first branch. This gives a smooth
lower certificate touching the maximum from below on both sides.

Normalize by qx. Write δ=M/(qx), B=1/(qx)=C(1+R−u)/Q.
The normalized mean is B−1/x−u−Σ_{i>1}a_i y_i, hence
δ'=B'=RC/Q². Suffix nodes (all except first leaves) have
fixed weights w: at a nonroot their denominator is
R+ℓ+Σ_{i>1}g_i with normalized later gains g_i fixed,
because (1−c)/(qx)=1/F₁. The normalized first gain is uℓ.
Let J index parents of retained first leaves and Z=R−uℓ.
Each contributes w uℓ(K−δ/Z) to the unfolded high score.
All remaining nonroot local terms are w(K E(v)/(qx)−δ).
Subtract B to impose high equality. Differentiation gives

    RC(1+H)/Q² = Σ_J wℓ(K−δR/Z²),

where H includes the first leaves of weight w uℓ/Z. In
particular J cannot be empty. Put b=δ/(KR)=h/c and s=uℓ/R.
Since 0≤s<1,

    s(1−b/(1−s)²) ≤ s(1−b/(1−s)) ≤ (1−√b)²

by (1−s)+b/(1−s)≥2√b. Every parent in J is nonroot.
Thus Σ_J w≤H<1+H, proving the first assertion.

For the second, t=log C satisfies exp(t)≤(111/20)t(1−c)
by LIVE_BLOCK. Hence t>9/40 by monotonicity of exp(t)/t
below one and the cubic Taylor bound there, and C>5/4.
Also KQh=C−1−z+uc≥t²/2+(t+u)c. The rational check below
gives t+t²/(2c)>9/20. If Q≤16/25, the two square roots
are respectively greater than 49/100 and 52/100, impossible.
Run python3 -B verify_inactive_stationary.py.
