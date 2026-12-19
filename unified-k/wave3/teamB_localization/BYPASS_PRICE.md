# First price bound with arbitrary bypasses

In the inactive case of INACTIVE_BYPASS, c=c₁<1/5. Use that
note's notation, together with Q,C,z,μ,t from INACTIVE_MASS.
Put T=(1+H)/q and let Hs be the nonroot weight at values ≥c,
e the sum of wℓ there. Define

    f=max(1+u,Q₁(1/Q−1)),     A=c C(1+H).

## Which leaves move?

Use RECORD_PRICE's decrease of c at speed Q₁x with the original
qx as unit. At every argument ≥c keep the reserve fixed, since
all bids there and above have unchanged acceptance. For a
parent in J with j=1, even if tied, the first profit rises,
so its first leaf moves with velocity −x. For j>1 the first
profit is strictly lower, so the common cutoff stays fixed.
There are finitely many parents. Keep discarded edges absent,
including at the root. At a node equal to c include the newly
available first edge as in RECORD_PRICE. Denote these nodes
and J together by J', using ℓ=g=0,Z=R at equality.

The normalized mean decreases at speed u and each denominator
at v≥c increases at speed u. First gains there increase at
speed u. Thus dividing the frozen derivative by u, using the
radial identity to remove the terms at leaves below c, gives

    T + Σ_{J'} w n₁ ≤ Σ_J w (g+ℓ 1_{j=1}) δ/Z².

Indeed the removed radial terms net of their mean contributions
are w(g/Z)(K−n₁), with n₁=K−δ/Z. The extra ℓ term is the
movement of a first leaf. No derivative of a changing maximizer
is used.

The positive winning rank j is at most l because at one rank l
beats or ties all higher bids and has smaller slope. Hence
g≤(F_l−q)ℓ/F₁. When j=1 we have g=uℓ. Also g+Z≥R since
Q₁ℓ+g≥P by summing gains up through j at costs no higher
than c_j, counting the zero mass at cost c for this comparison.
Thus the right side is at most

    (f/R) Σ_J wℓ (g+Z)δ/Z² ≤ (f/R)(Ke−RT/Q₁)

by INACTIVE_BYPASS (2). Furthermore n₁≥0 and
n₁≥K−(g+Z)δ/Z², so Σ_{J'} w n₁≥RT/Q₁ by the same identity.
It follows that (Q₁+R+f)RT/Q₁≤fKe.

## Removing the first mass parameter

Cancellation at nodes ≥c gives R Hs+e≤z Q₁/[Q(1−c)].
Indeed only edges of ranks above one can feed these nodes,
and at the root only live gains contribute. Subtract the
outgoing gains above rank one from each denominator there.
Consequently, with E=z−Qc Hs,

    [1/Q₁+1/((1−c)f)] A ≤ K E,     A ≤ K E(1−b).

The latter follows from (2) of INACTIVE_BYPASS using Z≤R,
b=h/c and Q₁≤1. For f=2−Q₁ the bracket is at least
2+(50/63)c/(1−c) by reciprocal convexity and Q₁>37/50.
For the other choice it is at least 1+Q/((1−Q)(1−c)).

All live first-level children are at least c by strict increase
up to c. INACTIVE_MASS's first-level denominator bound gives
Σ z_i L_i≤z(1−μ+z/2−z/t), since Σ z_i p_i≤z²/2
and Σ z_i y_i≥z²/t. Hence Hs≥z/(1−μ+z/2−z/t)
by Cauchy. This increases in z on its positive domain.

Run python3 -B verify_bypass_price.py (PASS 22519, PASS price 629).
Assume c≥1/5. Coordinates t,Q,c have the UNIFORM_REENTRY ranges.
Use BLOCK_TRANSFER and INACTIVE_MASS for the initial tests and
lower H, and z≥C/L for lower Hs. Since t<2, a nonpositive
upper denominator at lower z is impossible. Bound b below
using d≥exp(t)−1−t+c(t+1−Q) and 1−c≥Q(1−h) by
inactivity. The latter bound (1−(1−Q)/c)/Q increases in Q,c.
Use upper E, lower A and lower bracket in the two tests above.
The rational subdivision aborts on unresolved boxes.

## Independent local difference check

Run python3 -B verify_price_motion.py. It recomputes bid profits,
the mean, and first-group gains before and after a decrease
of size s(1−c), with s=1/10000. Write G for the unnormalized
combined gain, t for the original cutoff, T' for the shifted
cutoff, and n' for the shifted leaf score. The exact difference
quotient for the combined term in units qx, divided by u, is

    n' + G/(q T') − 1_{j=1} ℓ M x/(q t T').

This follows by subtracting the two products, using the new
score on the gain increment. Its limit gives the gain, mean
and cutoff terms separately. The regression checks 1989 boundary
parents, 4424 strict first winners, 114 first-winner ties and
171 bypasses, counting only positive original leaf scores.
It tests local identities and does not assume the sampled
sellers attain the global optimum.
