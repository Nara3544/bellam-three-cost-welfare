# Eliminating the inactive mass ratio from the length test

Keep FINITE_GAP notation and assume K≤501/124. Write κ=501/124,
B=1+κ, t=log C. In LIVE_BLOCK put Z=z−μ, y=Qh.
The identity for the mean gives

    Z=Sy−1=C−1−Ky.

We have 0<Z≤1.1 since z≥C/B, μ≤(1−Q)b, Q>9/20,
b<.31 (LIVE_GAIN), and z≤t. For S≤U, therefore,

    max((1+Z)/U,(C−1−Z)/κ) ≤ y ≤ (C−1−Z)/4.

Suppose L≤u and let v be the previous lower bound on x=c/h−1
from BANDED_STARTUP (using the smallest floor for S≤U).
Since E(b)/F=b−μ=(1+L)y and μ≤(1−Q)b,

    b≤(1+u)h,   b≥(1+v)y,   μ≤(1−Q)(1+u)h,
    μ≤(1+u)y since Q>1/2 by QUADRATIC.

Use z≤A t with A=1−b and z≥C/B. In the radial estimate
of INACTIVE_MASS, the upper denominator is exactly
1+Z−C/(2B)−C/(Bt). For the first-level weight W₀,
Cauchy as in INACTIVE_MASS, now with weights z_i, gives

    W₀ ≥ z/(1−μ+z/2−z/t) ≥ Z/(1+Z/2−Z/t).

For a second bound apply PREFIX_FLOW with the upper A
from b≥(1+v)y, upper b−μ=(1+u)y or less, and shift
s rounded up from √(2 A (At−Z)). Indeed the actual gap
is bounded above by At−Z and A is an upper bound throughout.
Only use this if s<Z, using Z in place of z for the
integral endpoint and dropping the finite rectangle term.
Bound H below by both W₀ and the radial estimate.

Finally the E in QUADRATIC satisfies

    E/h ≤ Q(Z/y−H−vW₀)+(1−Q)(1+u)
        ≤ max(Z/y−H−vW₀,1+u).

The price test requires C(1+H)≤κ(E/h)u/(1+u)² since
x≤L≤u<1. Run python3 -B verify_step_length.py. All boxes
in t,Z are bisected at exact midpoints. In the code h,H
are bounds on y, mass is the lower bound on nonroot H,
and z,Z are the two endpoints for the variable Z.
The new strict floors for U=20,24,29,30 are .33,.23,.17,.16,
respectively, with 141,173,231,213 boxes.

## Separating the base price at a positive initial profit gap

For 2401≤k≤3600 use the chord witness with 2400 positive costs
and odds g/(1−g)+.0015. Its certified root exceeds one by
1955738/10^12 or more. Thus δ≤.0015, still within K≤501/124.
Since μ_b≤2.63/4.05<.65, whenever Δ≥δ the base error is
at most (30/16+.65)·.0015<.0038 on S≤30. In particular
BRIDGE (9) gives Δ≥r exp(k')≥δ when r≥.0015.

Otherwise allow .006. To check this for Δ<δ use FINITE_GAP
with the original x floors, since the stronger floors above
are for L only. In [24,30] use

    d₀=.135²/48+(1+1/4.05)·5.5²/(48·3600),
    error ≤ (30/16)·.0015 + 3(.0015−d₀)+.65d₀ < .006.

On S≤24 use the same calculation with 24 in place of 30
and d₀=.185²/48. For S≥30 retain the projected rows.
The verifier uses .0038 only for the base price on boxes
in [24,30] with lower r at least .0015. Elsewhere it pays
.006 on the base price. No change to the optional errors.

Run python3 -B verify_step_price.py or add --python to use
the second integral implementation. The C++ integral counts
are 9899 11407 222893 3961 4561 7467 17199 21987 28473.
Together with FINITE_GAP this gives full activation for
k≥2401 under the inherited hypotheses.

The independent Python integral implementation matched the C++
box and cell counts for all nine bands (maximum scaled sum
2348604283144). The x-floor constants in the scalar check were
corrected separately to .135 and .185 before the final C++
replay. This change does not affect either integral source.
