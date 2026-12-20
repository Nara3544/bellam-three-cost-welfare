# Five active positions suffice regardless of the two low costs' ratio

Assume the inactive attaining eight-cost branch as in LOW_PAIR,
including the prefix score ceiling, l=2 and FIVE_CONTACT's first bound Q>3/4 (only Q≥3/4 is needed).
Only the seven-cost cone inequality of INACTIVE-ONE §§3–4 is needed
from the previous computation. No assumption on c/b is required.

Keep the notation of LOW_PAIR through the estimate for n(b).
Define R=u(b−c)n(c)/(b−w). Since b−w=Qb+u(b−c)≥(Q+u)(b−c), R≤ku/(Q+u).
For d=c,b define
g_d = T−H_aligned/(qa d), where a=1−w/first_live_cutoff. The first live cutoff is the first active block threshold, unchanged by alignment (INACTIVE-ONE §1). Only w<b is needed, and w may exceed c.
As Q≤1−w/b≤a and H_aligned≤H, we have

    0<n(c)≤g_c≤g_b<T,       n(b)≤g_b+R.

For any buyer value z>0 in the original prefix, the extra
contribution of R is at most vR. Indeed for z>b the denominator
E(z) is at least q(z−w), and the added numerator is qv(z−b)R.
For z≤b it is zero. This works before taking any running maximum.
Consequently the raw prefix is at most the fixed comparison

    T + [Σ f_j(z−c_j)₊ g_j − H]/E(z)

minus η=T−k−kuv/(Q+u), taking g_0=0 and g_j=T+1 for live costs.
Here the zero term uses the zero coefficient as in INACTIVE-ONE.
The comparison coefficients are ordered. Its gain-weighted average
increases with z because the logarithmic weight derivatives
1/(z−c_j) increase with cost on the positive terms, and −H/E(z)
also increases. A zero outside option costs no slack at a live
cutoff since the true prefix there is positive and hence the
supremum of the raw scores there is positive.

Put x=Q+u, so v=1−x. By AM–GM,

    uv/(Q+u) = 1+Q−x−Q/x ≤ (1−√Q)² ≤ 7/4−√3.

Since (173205/100000)²<3, we obtain

    η > T−k−k(7/4−173205/100000) = 413/2500000 > 0.

Thus verify_five_pair.cpp is unnecessary here. The Q cutoff only
uses SEPARATION and verify_five_general.cpp. The earlier audited
version used uv/Q for Q>49/64 and remains a separate sufficient test.

Lowering the live costs to their aligned values increases the
comparison at fixed z (new weight has maximal coefficient and
mean falls). Each aligned cutoff is at least its original value.
This follows by the same suffix block construction as INACTIVE-ONE
§1 since fixing the first three atoms preserves their cumulative
q and mean w. At aligned cutoffs the entire low prefix is present.
Its gain divided by q is z−w regardless of its split.

The direct calculation below supplies the cone comparison and strictness.

This excludes the remaining inactive case conditional on the
attaining reduction, prior live-count and Q bounds and the cone.
It does not certify global minimization of the diagonal family.
Run python3 -B check_pair_transfer.py for the scalar check.

## Direct two-atom calculation answering AUDIT_LOW_PAIR O1 and O2

The following replaces the appeal to LOW_PAIR's Jensen step above.
Use ξ=w/(1−w), z_i=(U_i+ξ)/(1+ξ), a=s/(s+ξ), and
H_aligned=(M+ξ)/(1+ξ) as in INACTIVE-ONE §1. Put p_c=u, p_b=v,
λ_d=p_d d/w, t_d=H_aligned/(Tqa d). Since n(c)>0 and
g_b≥g_c≥n(c), both t_d are strictly between zero and one.
In particular no truncation at 1 is needed. The weights sum to one.

First compute the denominator *once*. For every z≥b,

    Qz+u(z−c)+v(z−b)=z−w.

At z_i this equals U_i/(1+ξ). Adding aligned live gains gives
D_i/(1+ξ), in units of q. Now divide each low positive numerator
by q/(1+ξ), without changing this common denominator. Exactly,

    (1+ξ)p_d(z_i−d)g_d
      = λ_d ξ T(1−t_d) [z_i/d−1]
      = λ_d ξ T(1−t_d) [Tq t_d a(U_i+ξ)/(M+ξ)−1].

Since U_i≥s, a(U_i+ξ)≤U_i. Write B_i=Tq U_i/(M+ξ).
For t=Σλ_d t_d=H_aligned(u+v)/(Tqa w), the sum is therefore at most

    ξT [(1−t)(B_i t−1) − B_i λ_c λ_b (t_c−t_b)²].

This is a polynomial identity after the one inequality just given.
Dropping the nonpositive variance term gives exactly the single
parameter expression at all five positions. No fictitious change
of the denominator or of any seller mass is involved.

For strictness, let n_i>0 denote the original live scores and G_i
their original gains at 1. The raw slack η holds at every positive
argument, so passage to the supremum at a live cutoff gives
n_i+η≤H_i(t). Thus H_i(t)−η≥0 and G_i≤qW_i/(1+ξ) imply

    J = Σ G_i n_i ≤ q Σ W_i H_i(t)/(1+ξ) − η q S/(1+ξ)
      ≤ 1 − η q S/(1+ξ) < 1.

Here S=ΣW_i>0. The penultimate inequality uses only the non-strict
cone bound of INACTIVE-ONE §3 with this t. The one-inactive
multiplicative sharpening is unnecessary.
