# Keep the reserve displacement in the buyer budget

Use continuous/global/BRIDGE §5. For an open low buyer at level
u>z=1+s put w=K(z,u). The projected profit equals p on [1,z].
Consequently

    1−K(1,u)=exp(−s/p)(1−w),
    1+q K(1,u)=1+q b+q(1−b)w,   b=1−exp(−s/p).

Divide the pointwise deficit bound min(gw,h(1−w)) in (6) by
this last positive quantity. The first quotient increases and
the second decreases, so their minimum is maximized at w=h/(g+h).
The zero cases follow by continuity. Closed buyers contribute
nothing positive. Integrate using the original budget at 1.
With β=J/(1+q), the total deficit is bounded by

    J hg/((1+qb)g+(1+q)h) = β dg/(d+g),
    d=(1+q)h/(1+qb).

This preserves the joint concavity used in STARTUP. In each cell
s≥a, p≤P, hence b≥a/(P+a). For fixed b in [0,1] the multiplier
(1+q)/(1+qb) is increasing in q. Replace q by qhi in BOTH places
after the lower substitution for b. This leaves a constant times
h throughout the cell, so the same weighted chord bound for mean
h applies. kernel_price.py rounds the numerator up and denominator
down before upward division. This modifies only the first estimate
in the cell minimum. The WINDOW estimate is independent.

Run python3 -B verify_kernel_price.py for 4050 rational checks.
The 110 and 113 drivers apply this to the generated integral engines
after PROJECTED_MASS and CLIPPED_GAP. The projection check for
110–112 gives a positive minimum of 592479 trillionths over
534 records and 144024 cells. The projection and scalar checks
are separate from the nine integral bands.
