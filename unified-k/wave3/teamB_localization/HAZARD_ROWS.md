# Interior hazard stationarity and a bound on the next hazard

At a minimizing diagonal with k≥8 choose any rank j, b=aⱼ,
P=Σ_{i<j}aᵢ, D=r+P, U=D+b, t=A−P−b, Q=Pⱼ₋₁ (survival).
Use C=(1+r)/q, δ=C−1−r−A and the unscaled raw score n.
Take the root and every node v of last rank >j. At such a parent
put α=(1−v)/(xPⱼ), l=1−α, gᵢ=aᵢ(1−(1−v)/(xPᵢ)),
nᵢ=n(tᵢ(v)), pᵢ=xPᵢ₋₁ n'(tᵢ(v)) with ordered row slopes.
Then the exact identity is

    C(1+H)/(1−b) − H =
      Σ w [ 1_nonroot (K−n(v)) + l(nⱼ+bαpⱼ)
             + α Σ_{i<j} (aᵢ Q/Pᵢ)(nᵢ−gᵢpᵢ) ].               (1)

Indeed vary b at fixed r and other hazards. The normalized price
coordinates (1−v)/x of those parents scale with 1−b, hence α
is fixed. For nonroot parents E(v)/(qx) has derivative one by
the formula r+Σ_{i<last}aᵢ+1−(1−v)/(xP_{last−1}).
The edge gains above rank j stay fixed. At rank j the gain b l
has derivative l and the cutoff has derivative x Q α.
Below j the gain derivative is α aᵢ Q/Pᵢ and the cutoff is
Uᵢ+xPᵢ₋₁(aᵢ−gᵢ), where Uᵢ=1−xPᵢ₋₁. Once the path crosses
to rank ≤j the earlier recursion has only its argument and δ
varying. In every nonroot equation δ contributes −δ' after
multiplication by the normalized denominator. Unfolding gives
the displayed sum minus Hδ' for the derivative of S_raw/(qx).
Now δ'=C/(1−b)−1 and stationarity makes that derivative C/(1−b).
For b=a_m the sum reduces to the single root score of LAST_SIGN.

### Scalar consequence

Let N₀=n(Uⱼ), N=K−δ/D, q₀=max(0,1−P), p=(K−q₀N)/D.
Let W and e sum w and w l over the indicated nonroots only.
Then

    C(1+H)/(1−b)−H ≤ N₀ + K W − q₀N(W−e) + b p e,           (2)
    N ≤ N₀ ≤ K + (K P²/2−δ)/D.

Indeed nᵢ≤nⱼ≤n(v), all lower slopes are nonnegative, pⱼ≤p by
(14) and segment concavity, and Σ_{i<j}aᵢQ/Pᵢ=1−Q. Hence each
nonroot bracket is ≤K−Qα nⱼ+b p l. Use Q≥q₀, nⱼ≥N. The N₀
estimate is the child gain bound in HYBRID. This gives a stronger
lower N₀ for the late test or excludes an oversized b directly.

For scalar use the nonroots are precisely the suffix tree with
radial variable U and hazards after j: divide all price coordinates
by Pⱼ and subtract P+b from gain coordinates. Thus

    W ≤ min(t/U, H−Σ_{i≤j}aᵢ/(r+Σ_{l<i}a_l)),
    e ≤ t+t²/4−U log(1+t/U).

The second follows by summing suffix price complements, bounded
by suffix gain coordinates, and applying FAMILY-INTERIOR §1.
Both right-hand coefficients of W,e in (2) are nonnegative.

Python 3.12 -B verify_hazard_rows.py checks the differential identity
before stationarity against independent forward differentiation at
all 48 rank/bracket choices of the three rational witnesses.

### Direct lower bound on the adjoint

Subtract (1) from the ordered adjoint formula (5). The terms K−n(v)
cancel, giving exactly

    Jⱼ = C(1+H)/(1−b) − p_root
       + Σ_nonroot w { α[nⱼ−Σ_{i<j}(aᵢ Q/Pᵢ)(nᵢ−gᵢpᵢ)]
                        − l(1+bα)pⱼ }.

The same slope and score estimates as for (2) give

    Jⱼ ≥ C(1+H)/(1−b) − p + q₀N W − [q₀N+(1+b)p] e.          (3)

Here W≥log(1+t/U), and e can use the suffix upper bound above.
This is a fourth scalar test in HYBRID.md, with j here the
rank immediately after the prefix there. Unlike the late test,
it retains explicit dependence on b even at fixed prefix sum.

### Exact suffix moment

In fact e=t−U W. Indeed in the suffix tree the normalized
denominator at each nonroot is U+l plus the sum of its outgoing
edge gains. Multiply by its weight and sum: all deeper incoming
flows cancel their parent outgoing flows, leaving precisely t
from root edges. Consequently e≤t−U log(1+t/U) and
W−e≥(1+U)log(1+t/U)−t. This also holds for the full tree
with t=A, U=r. Use these improvements in (2) and (3).
