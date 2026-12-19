# A common price for linear and pair terms

Use LIVE_JENSEN notation and number the live hazards starting
at one. Fix λ>0. At rank m≥2 let p be the sum of preceding
hazards, h=(m−2)/(2(m−1)), and d=1−y. Cauchy bounds the
preceding pair sum by hp². In THREE_GAIN's root-child excess,
replace R by any positive lower bound r *before* separating
terms. After subtracting λd the excess per unit hazard in
A units is at most

    (1−d)(pd+hp²)/(r+p+d) − λd ≤ p α_m.

Indeed subtract hp²/(r+p) from the middle expression. The
remaining numerator over r+p+d is

    p[1−λ(1+r/p)−hp(1+1/(r+p))]d − (p+λ)d².

Maximize this quadratic for d≥0, then bound the denominator
below by r+p for a nonnegative numerator. Thus α_m can be
the supremum over 0<p≤a of

    h/q + [1−λq−hp(1+1/(r+p))]₊²/[4(p+λ)q],   q=1+r/p.

At p=0 the original excess vanishes. For an upper bound use
twelve subintervals of [0,a_upper], right endpoint for q,
left endpoint for p+λ and p+p/(r+p), both increasing.
The first rank costs at most zero after subtracting λd.

Set c₁=0. If α_m>2c_{m−1} take c_m=α_m²/[4(α_m−c_{m−1})],
otherwise keep c_m=c_{m−1}. These are the exact maxima on
[0,1] of c_{m−1}x²+α_m x(1−x). Using upper endpoints for
both coefficients is safe before maximizing. Inducting with
x the preceding fraction of the first m hazards gives

    G ≤ z + λΔ + A c_n a².

Here Σ A a_i d_i≤Δ. In contrast to separate maximization,
the charge for d applies even at nodes with large pair sums.

The four-rank checker takes λ=3/8, keeps the LIVE_JENSEN
bound as well, and applies CONTACT_MEAN with its stronger
upper H and the PREFIX_FLOW upper bound on QY. The latter
is valid because J is a subset of the nonroot parents.

## Exclusion of four live ranks

Run clang++ -O3 -std=c++17 -ffp-contract=off verify_four_joint.cpp
-o /tmp/joint4 && /tmp/joint4. PASS 6324993 for 29/32≤Q≤1.
LIVE_JENSEN and its dependencies exclude Q≤29/32. Thus under
the inherited attaining and inactive assumptions for k≥8, exactly
four live ranks are impossible. Together with THREE_LIVE the
number is at least five.

At k=8 there are seven positive costs. Consequently l≤2.
WEIGHTED_PENALTY excludes l=1, so in the inactive case l=2
and the second positive cost strictly beats the first at one.
This does not exclude ties between the second and later bids.

Replacing lo and hi by nextafter toward the corresponding infinity
reproduced PASS 6324993.

## Clarifications after review

The comparison top.l > 2*old.h is a comparison of raw double
endpoints. Neither operand is an interval. Multiplication by
two is exact here, with finite bounded coefficients. Only the
subsequent evaluation of the quadratic maximum uses padded
interval arithmetic. The arbitrary-length numerator identity
is LAST-SPLIT §2 applied to the preceding list as in PREFIX_SPREAD.
For k=8 use LIVE_BLOCK's identification of l as the first positive
maximizer when inactive, then INACTIVE_STATIONARY and
WEIGHTED_PENALTY to rule out l=1. Thus l=2 follows from the
live count and the inactivity hypothesis together.
