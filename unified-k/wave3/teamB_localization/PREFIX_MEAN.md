# Feeding the first-cost lower bound back into the hazard estimate

Use COUPLED_PRICE and TANGENT_PRICE for L≤1. In the 134–138
window the independent mass floors are M=1.43 for the two
bands covering [24,30] and M=1.2 elsewhere. The global mass
test and verify_band_mass.py with the window's substitutions
precede the integrals. Thus M is available before HARMONIC.

With J=z/y, R≤C/Q and E≥J−M, necessity gives

    0 < R(1+M) ≤ κ x E/(1+x)²,     x=c₁/h−1.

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
records and 144024 cells. This is a partial check pending
coverage of the startup bands.
