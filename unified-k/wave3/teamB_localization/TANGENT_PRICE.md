# A variable lower bound for the first cost

Assume the setting of COUPLED_PRICE and use its notation.
The next two improvements do not require a bound on the live count.
Keep the GEOMETRIC_WEIGHT correction of FINITE_PRICE, writing
R for the lower bound on C/Q and M for the lower bound on H.
Let W be the HARMONIC lower bound on first-level mass, now used
on every band. All tests below are restricted to D=L_hi≤1.

## Iteration

Set x₀=0. For any proven lower bound x₀≤x=c/h−1, the tangent
proof before using the last inactive bid gives

    R(1+M) ≤ K x/(1+x)² · E,    E=J_hi−M−x₀ W.

Indeed the retained cutoff has 0<u≤x≤1, so u/(1+u)²≤x/(1+x)².
The bound on the sum of T=(t−x₀)₊ uses the same first-level
weight argument as COUPLED_PRICE. Thus E must be positive
and R(1+M)≤κ E for κ≥K. Set

    x₀ ← R(1+M)(1+x₀)²/(κ E)

rounded down, rejecting if this exceeds D, and recompute E.
Four such updates suffice for the implementation. No convergence
assumption or fixed-point identification is needed.

## Shifted tangent

At every retained parent t=T+x₀. The last bid bound now gives
u≤D−(D/P)(T+x₀−D) for T+x₀≥D by COUPLED_PRICE, and u≤D
otherwise. Use the tangent of u/(1+u)² at D, then T²≥8T−16.
With a=min(1/24,(1−D)/((1+D)P)) rounded down, this bounds the
parent contribution in units D/(1+D)² by

    [1−a(8+x₀−D)]T+16a.

Where T+x₀<D the constant bound suffices before the square
estimate. Since x₀≤D, the coefficient of T is at least 16a,
so the bound is nonnegative even at omitted nodes and replacing
H by M after summation is valid. Taking also a=0 gives

    R(1+M)(1+D)² ≤ κD [E−a max(0,(8+x₀−D)E−16M)].

The checker rounds the saving down before subtraction. A
rounded-down x₀ is used both in E and in the saving factor.

## Application to 301 through 328 costs

Use UPPER406 for S<54. As in FINITE_PRICE the witness at
m=300 gives excess ≥1584431/10¹² with e=.012, so K<4.05.
Take κ=4.05, n=328, and optional errors .042, .048, .032,
.023, .014 then zeros. The PROJECTED minimum margin is
299932590/10¹². Use the same local error on [24,30] with
e=.012, omitted integral bounds .033 and .030 for the two
shift coefficients. Below 24 use .051 for S≤20 and .0314
for S≥20, reduced to .0308 when r_lo≥.009, which forces Δ≥δ.
All other bounds are as in FINITE_PRICE.

    python3 -B verify_upper406.py
    python3 -B verify_cap4050.py
    python3 -B verify_tangent_price.py
    python3 -B verify_tangent_price.py --python

C++ box counts in increasing band order

    6129 11727 168911 35525 14963 9249 13785 17121 21085
