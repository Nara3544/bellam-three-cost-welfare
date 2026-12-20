# Further joint reciprocal parameters

Use JOINT_RECIPROCAL with t>0 replacing 2. Set
A=1+2t(1−c), B'=t²+2tc. This gives the additional lower bound

    A [j+1.55 λ f²/(2(1−λ))] + B' j₀ − t² a

on Σ w_i/ℓ_i. Require α_i≥.20 via the pre-trial lower score
floor. Instead of bounding S and V_i separately, use the exact
SV_i≥S−J=1+p+L. The rows in mixed_trials.py list the lower
bound on this product in hundredths, c and λ in hundredths and
t in eighths. The bound on the triangle's denominator mean is
.78+.07·7/27, since λ≤.64 and (λ/(1−λ)−1)/3≤7/27.
The verifier checks that the corresponding reciprocal square
exceeds 1.55.

On a bin [g,h] below λ it suffices to check both endpoints:
the residual in the pointwise inequality is affine in α for
fixed u. With d computed from the common product floor, minimize
α/u+t²/(1−u) over 0<u≤d using the endpoint d or the unrestricted
value (√α+t)². The latter is rounded down by integer square root.
For α≥λ use the same chord on √α. Multiply through by z_i/V_i
as before. The checker uses integer coefficients 1600(A,B',t²)
and divides only the positive net, rounding down. Like the original
three trials each new bound competes by maximum with earlier bounds.
No trial changes the pre-existing second-level correction.

Run python3 -B mixed_trials.py. The six checks cover 370,420,370,
440,420,440 bins and are repeated when generating either engine.

## Parameters

Apply these additional trials in verify_98.py using FINITE_MASS
and in verify_91.py for 91–97 with N=97, κ=4.078, e=.040.
Both use UPPER408 above 54 and JOINT_RECIPROCAL below.
For 91–97 use 90 chord steps (excess 64207420 trillionths),
shift allowances .110 and .100, coefficient caps 1.11 and 1.12,
local denominator 4.037·4.077, legacy .120, error .170 below 20,
.1049 below 24 reduced to .1027 for r≥.0317. Initial projected
totals are 9142,10893,10219,9444,7464,4503 in the ROOT_REFRESH
convention. The projection margin was 18195 trillionths at
534 intervals and 144024 cells. Mass checks used 321 and 1187
boxes. The six moment checks used 2863,1267,1339,1211,407,173.
These preliminary checks require separate integral verification.

The initial 98–109 run passed eight bands but reached depth 68
on [30,32] at lower coordinates (20969373267,430612371,0,388389314)
in billionths. This is a subdivision failure, not a counterexample.
For the previous 113–116 window, replay_activation.py 113 matched
both implementations on all nine bands (498431 boxes, 6783221 cells).
