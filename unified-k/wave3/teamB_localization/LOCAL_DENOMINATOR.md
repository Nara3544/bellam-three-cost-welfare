# A joint bound on the startup error

Follow INTERIOR_TANGENT. Use A for unrestricted odds, K for
the finite odds and δ=K−A∈[0,e]. The WINDOW budget term
has a sharper upper bound

    Sδ/(AK) ≤ S_hi e/[A₀(A₀+e)],     A₀=4.037.

Indeed δ/(A+δ) increases with δ, then the expression decreases
with A. In the remaining term Fδ−(F−price)min(δ,Δ_lo) both
slopes are nonnegative by construction, so replacing δ by e
there too is valid. No lower bound K≥A₀+e is needed.

## Parameters for 157–163

Take e=.023, κ=4.061, B=5.061. CUBIC_CHORD with 156 steps
at the lower FAMILY odds plus e gives excess 32996122
trillionths. Use UPPER407 above 54. The outer startup
rectangle of WINDOW is checked at κ, including exp(1.63)>B.
All remaining applications of the common cap in the
projection, length, moment and integral tests use κ.

Use n=163 and ten iterations of TANGENT_PRICE, each a valid
lower bound independently. In MOMENT_PRICE's band mass
calculation take (1+4.037/S_hi)/B for the lower score ratio
since K≥A≥4.037. The 1.43 floor on [24,30] takes 541 boxes.
Relative to INTERIOR_TANGENT change the coarse length at 54
to .066 and the moment floors at 29 and 36 to .234 and .164.

The omitted shifts are bounded by 11e/4=.06325 and
10e/4=.0575. Use .0633 in the scalar check and .06325
in the integral. The legacy linear assertion uses .069.
Below 20 use .098, then .0601 below 24, with the .059
alternative at r_lo≥.0181. Projected prices are unchanged.
Total errors through 36 are .06284, .07137, .05759, .04884,
.03979. At S≥31 reduce the fourth to .043 and at S≥33
reduce the fifth to .02045. Both are exact mesh boundaries.
Use each reduction only when the lower endpoint of its
record, or the rounded-down box lower 1+p(1+k'), reaches
that threshold. Later projected rows retain zero error.
The 534 records and 144024 cells give minimum margin
905159 trillionths.

Run python3 -B verify_157.py for the C++ integral path
or add --python for the alternative implementation.

The C++ replay passed all nine startup bands with box counts

    5957 8891 1645335 610379 107995 33387 12109 14505 17261

Thus the inactive branch is excluded on this window under
the same assumptions as INTERIOR_TANGENT and UPPER407.
Independent integral replay and review are separate checks.

Use python3 -B verify_upper407.py for the separate large-S
input. The two reduced error values are trial parameters
for the strict PROJECTED inequalities, checked record by
record with the changed cap. In particular the .02045
error is larger than .018 in INTERIOR_TANGENT because the
window here uses the higher odds cap. The 11e/4 allowance
enters the local coefficient for 24≤S≤30, while 10e/4
enters the scalar check of 1.11 for 20≤S≤24.

The Python and C++ integral implementations agreed on every
band's box count, cell count and depth. replay_activation.py
157 reports MATCH with 2455819 boxes and 91527035 cells.
