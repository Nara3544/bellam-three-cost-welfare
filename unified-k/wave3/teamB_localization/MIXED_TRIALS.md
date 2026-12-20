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

### Conventions and dependencies for reproduction

In the 91–97 window the six initial additions in verify_91.py
are 6142,7893,9219,9444,7464,4503 in units of 10⁻⁵. Add the
base eps entries of continuous/global/verify_projected.py BANDS
in hundredths, i.e. 3000,3000,1000,0,0,0 in the same units.
This gives the six totals above. For 98–109 the additions
5457,7112,8396,8595,6560,3473 similarly give initial totals
8457,10112,9396,8595,6560,3473. Later threshold adjustments
use the same units.

The parameter m=90 in verify_chord.witness(m,K) is the number
of hazards (one interpolation interval per positive cost); the
ten iterations in the integral's bound refinement are unrelated.
The FINITE_MASS substitutions are in scale() in both drivers.
Run python3 -B verify_upper408.py separately for the upper tail.
The lower endpoint 4.037 in d is inherited from WINDOW and FAMILY:
the unrestricted odds exceed 4.037 by the rational comparison
in verify_window.py, and the finite infimum is at least the
unrestricted one. The upper endpoint κ enters B=1+κ separately.
For α≥λ there is no compensation term. Writing y=√α gives
y−(1−c)y²−c=(1−y)((1−c)y−c)≥0 by the row's chord condition,
so the entire remaining interval is covered without binning.

The independent 134–143 integral comparison via replay_activation.py
134 matched all nine rows (2331067 boxes and 56910378 cells).
