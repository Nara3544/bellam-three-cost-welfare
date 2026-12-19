# Three scalar tests sufficient for all intermediate switches

Fix a minimizing diagonal with k≥8. Use FIRST_SIGN and ADJACENT_MARGIN
notation. For each j<m put P=Σ_{i≤j} aᵢ, b=aⱼ₊₁, D=r+P,
L=log(D/r), t=A−P−b. Each test below is sufficient to rule out

    Σ_{i≤j} aᵢ Jᵢ ≥ 0  and  Jⱼ₊₁ ≤ 0.                      (*)

If every j passes at least one test, all proper prefix sums are
negative: otherwise the last nonnegative proper prefix has a
nonpositive next term since the total sum is zero. This argument
does not require one sign change. The first and last j can also
be omitted by FIRST_SIGN and LAST_SIGN.

### Early

Require DP≤r(1−P), δ≥KP²/2 and

    δ/(rD)+K(DL/P−1) > (1+H)[1/q+K−(δ−KP²/2)/D].

At a node of gain coordinate z≤P, the deficit K−n is at least
(δ−KP²/2)/D. Indeed LAST-SPLIT §2 gives the normalized child sum
at coordinate z=pᵢ+s at most K[pᵢ s+Σ_{l≤i}a_l p_{l−1}]≤Kz²/2
using n_{l−1}≤K(1+p_{l−1}) in our units. The same argument at
z≤A bounds n−K by max(0,(KA²/2−δ)/(r+A)), since the quotient
(Kz²/2−δ)/(r+z) increases.

For i≤j let Wᵢ include the root and the nonroots of last rank >i.
Then Wᵢ≤1+H−log(1+pᵢ/r) by the excluded root children.
Radial stationarity gives H+Σ_nonroot w(K−n)=(1+H)/q.
In (5) of PROJECTION_AND_VARIATION replace the partial deficit sum
by this full sum and subtract the excluded deficits. The excluded
nodes and the rank-i children of included parents all have gain
coordinate ≤pᵢ, with total coefficient weight 1+H (children are
counted with their parent weights). Keeping only the root slope gives

    Jᵢ ≤ (1+H)/q + K Wᵢ − (1+H)(δ−KP²/2)/D − δ/(r+pᵢ₋₁)².

The slope bound follows from PREFIX_INTEGRAL at the preceding
endpoint, then the scaled jump (1−aᵢ₋₁)p+aᵢ₋₁ K/(r+pᵢ₋₁)
and δ<Kr, with equality in the first segment at s. Average with
weights aᵢ/P and integrate the logarithm by right rectangles and
the inverse square by left rectangles. This gives the test.

### Middle

Require DP≤r(1−P) and

    δ [P²/(rD²)+2(L−P/D)] > K(1+G−rH)[2(P−rL)+bP/D].

This is the sharpened PREFIX_INTEGRAL test: the next J strictly
exceeds the prefix average.

### Late

Set N=K−δ/D, p=(K−max(0,1−P)N)/D,
z=N−max(0,(KA²/2−δ)/(r+A))−tp. Require

    H+N−p+min(zH,z log(1+t/(D+b))) > 0.

The cutoff at the root has score at least N. By (14) and
Pⱼ≥1−P its scaled slope is at most p (using the ordered right
derivative as in LAST_SIGN at the last switch). For every other
included parent the cutoff is higher within that segment and the
slope is no larger by concavity. The normalized gap
(v−cⱼ₊₁)/(1−cⱼ₊₁) is at most t since the node price coefficient
is ≥P_{m−1}, and 1−P_{m−1}/Pⱼ₊₁≤t for j+1<m.
Hence each nonroot bracket in (5) is ≥z. The bracket weights sum
to at most H and at least log(1+t/(D+b)) by root children.
This proves Jⱼ₊₁>0.

The scalar tests are sufficient. Uniform coverage of stationary
minimizers has not been established.

Run Python 3.12 -B verify_hybrid.py on both odds bracket ends of
the rational k=8,9,10 examples. For every index the largest of
the available scalar margins is ≥1 (middle normalized by P).
The code uses a degree-31 positive atanh truncation. In the late
test with negative z the smaller term is zH, so the log lower
bound does not reverse the conclusion. The examples need not be
stationary and these checks concern the scalar inequalities alone.

The radial and scale stationarity steps above are analytic at
minimizers only. The standalone uniform coverage argument is in
HYBRID_BOX.md and LOCAL_THEOREM.md.
