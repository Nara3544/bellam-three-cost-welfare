# Substitution at 6001 costs

This addresses the seam in the original audit. Retain the analytic
dependencies of BANDED_STARTUP, including S54, BRIDGE, PROJECTED,
the inactive mass inequalities and the attaining canonical normalization.
Let A be the unrestricted limiting odds. FAMILY brackets A between
the odds of .8015037351341863 and .801504. The 6001-cost CHORD_WITNESS
at the lower odds plus .0006 has strictly positive excess (842286
trillionths). Nesting the feasible seller classes gives for every k≥6001

    0 ≤ K_k − A < .0006,   4 < A ≤ K_k < 501/124.

This supplies precisely the input of BANDED_STARTUP instead of its
11600-cell buyer rounding. To see why the substitution persists,
S54 reduces the inactive case to S≤54 at this cap. In a band ending
at U the length calculation uses Qh=C/(S+K)≥C/(U+501/124) and
the count-free SHORT_STARTUP §1 moment inequalities. None uses
a grid size. Below S=30 the resulting u≥.135 and p<24 give the
same mean debit d₀=.135²/(2(24+.135)). For Δ≥δ the base error
is bounded by (30/16+1)·.0006. For Δ<δ it is bounded by
(30/16)·.0006+(15/4)(.0006−d₀)+d₀. Both are below .0024.
The optional rows and the sole rows above 30 are evaluated at K
with the original PROJECTED errors. Their hypotheses use the odds
cap and band, with no buyer approximation. The closed bands overlap
at 30. Thus the original inactive contradiction follows for this tail.

Run python3 -B verify_activation_bridge.py for the chord and
python3 -B verify_tail.py for the remaining calculation. The latter
removes only the isolated buyer-grid exec from verify_bands.py.
All nine C++ box counts match BANDED_STARTUP. This does not replay
the other windows or prove exclusion of strict drops.
