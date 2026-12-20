# Feeding the first-cost lower bound back into the hazard estimate

Use COUPLED_PRICE and TANGENT_PRICE for L≤1. In the 134–143
window the independent mass floors are M=1.43 for the two
bands covering [24,30] and M=1.2 elsewhere. The global mass
test and verify_band_mass.py with the window's substitutions
precede the integrals. Thus M is available before HARMONIC.

With J=z/y and 0<R≤C/Q let T denote the weighted sum of
retained parent excesses in TANGENT_PRICE before subtracting
any first-cost floor. By flow cancellation,
T≤J−H≤J−M≤J_hi−M=:E. Thus necessity gives

    0 < R(1+M) ≤ κ x T/(1+x)² ≤ κ x E/(1+x)²,     x=c₁/h−1.

Use E=J_hi−M, discard E≤0, and iterate the TANGENT_PRICE
update six times with the same E. Start at zero. Each step
gives a certified lower bound x₀ on x since (1+x)² increases.
Discard x₀>L_hi. The inactive positive costs are all at
least h(1+x₀), so

    1−(p+1+L)y = μ ≥ (1−Q)h(1+x₀) = (h−y)(1+x₀).

Consequently whenever p_lo+L_lo>x₀,

    C ≤ (S_hi+κ) [1−h_lo(1+x₀)] / (p_lo+L_lo−x₀).

The numerator bracket is necessarily positive on a feasible
box. Round the product subtracted from one down, the final
product and quotient up. Take the minimum with earlier C
ceilings. The later ten-step test starts afresh with the new
hazard upper bound. There is no fixed-point assumption.

## Projected rows

In verify_134.py the steps dictionary gives (4S threshold,
total error in hundred-thousandths) in increasing order for
bands ending at 32 and 36. Every threshold must coincide with
a mesh boundary, checked in refine(). A box uses the last
threshold it reaches with 4(1+floor_grid(p_lo(1+k′_lo))).
Both error lists decrease. The mesh verifier checks each
record using its exact left endpoint, so crossing any number
of thresholds with the box's larger error is safe. The
two bands have zero original epsilon. This supersedes the
coarser two splits of LOCAL_DENSITY for this window.
The projected margin is now 683700 trillionths over 534
records and 144024 cells. This projection alone needs
coverage of the startup bands, supplied below.

## Extension through 143

Take the same chord with 133 steps, κ=4.065 and δ≤.027,
but allow N=143 throughout the harmonic, AM-GM and finite
gap bounds. This covers 134 through 143 in one run. For the
optional price .84 on [29,30] use total errors in units of 10⁻⁵

    6803 6704 6599 6489 6374 6254 6129 5999

on successive eighths. Each internal endpoint belongs to the
refined mesh. The projection dictionary subtracts the existing
1000 from each entry. The integral uses the total directly
and changes only the optional comparison. The same lower
endpoint argument as for the quarters applies. Minimum
projected margin remains 683700 trillionths. The separate
verify_139.py is unnecessary for this test.

## Complete C++ check

Run python3 -B verify_upper407.py for S≥54, then
python3 -B verify_134.py. The latter checks the projected
records, chord excess 42845030 trillionths, mass and length
floors, and the complete startup integral. The nine box counts
in order are

    6921 10329 795531 493547 515039 467327 11871 13951 16551

with 2331067 boxes and 56910378 cells, maximum depth 53.
Thus the inactive case is excluded for 134–143 under the
inherited assumptions of LOCAL_DENSITY, SLOPE_TRIALS and
the earlier startup reductions. For independent arithmetic
use python3 -B replay_activation.py 134.
