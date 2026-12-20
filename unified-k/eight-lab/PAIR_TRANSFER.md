# Five active positions suffice regardless of the two low costs' ratio

Assume the inactive attaining eight-cost branch as in LOW_PAIR,
including the prefix score ceiling, l=2 and FIVE_CONTACT's Q>49/64.
Only the seven-cost cone inequality of INACTIVE-ONE §§3–4 is needed
from the previous computation. No assumption on c/b is required.

Keep the notation of LOW_PAIR through the estimate for n(b).
Define R=u(b−c)n(c)/(b−w). Thus R≤ku/Q since b−w≥Qb.
For d=c,b define
g_d = T−H_aligned/(qa d), where a=1−w/first_live_cutoff.
As Q≤1−w/b≤a and H_aligned≤H, we have

    0<n(c)≤g_c≤g_b<T,       n(b)≤g_b+R.

For any buyer value z>0 in the original prefix, the extra
contribution of R is at most vR. Indeed for z>b the denominator
E(z) is at least q(z−w), and the added numerator is qv(z−b)R.
For z≤b it is zero. This works before taking any running maximum.
Consequently the raw prefix is at most the fixed comparison

    T + [Σ f_j(z−c_j)₊ g_j − H]/E(z)

minus η=T−k−kuv/Q, taking g_0=0 and g_j=T+1 for live costs.
Here the zero term uses the zero coefficient as in INACTIVE-ONE.
The comparison coefficients are ordered. Its gain-weighted average
increases with z because the logarithmic weight derivatives
1/(z−c_j) increase with cost on the positive terms, and −H/E(z)
also increases. A zero outside option costs no slack at a live
cutoff since the true prefix there is positive and hence the
supremum of the raw scores there is positive.

By uv≤(1−Q)²/4 and monotonicity of (1−Q)²/Q on (0,1),

    η ≥ T−k−k·225/(4·64·49) > 0.

Lowering the live costs to their aligned values increases the
comparison at fixed z (new weight has maximal coefficient and
mean falls). Each aligned cutoff is at least its original value.
This follows by the same suffix block construction as INACTIVE-ONE
§1 since fixing the first three atoms preserves their cumulative
q and mean w. At aligned cutoffs the entire low prefix is present.
Its gain divided by q is z−w regardless of its split.

Now apply LOW_PAIR's Jensen argument with t_d=1−g_d/T and weights
uc/w, vb/w. Both parameters belong to (0,1) and are common across
all five evaluations. The resulting upper expressions H_i in
INACTIVE-ONE §2 dominate the original scores by at least η. Original
live gains are no greater than aligned gains. Inactive contributions
are zero, so J ≤ q Σ W_i (H_i−η)/(1+ξ) < 1 by the seven-cost
cone test, contradicting high equality.

This excludes the remaining inactive case conditional on the
attaining reduction, prior live-count and Q bounds and the cone.
It does not certify global minimization of the diagonal family.
Run python3 -B check_pair_transfer.py for the scalar check.
