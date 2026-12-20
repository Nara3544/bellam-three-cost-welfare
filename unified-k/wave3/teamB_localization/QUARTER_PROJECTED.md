# Activation for 191–201 costs

Apply REFINED_PROJECTED with four equal S subintervals
instead of two through 36 (internal boundaries rounded down).
The reference cells are still split in two, so the distinguished
index still doubles. Use κ=4.057, δ≤.019, n=201 and chord
m=190 with excess 5387025 trillionths. The errors below 24
are .081 below 20 and .0496 above 20, reduced to .0489
for r_lo≥.0149. Shift allowances are .0523 and .0475.

| Band end | Added error | Total error |
|---|---|---|
|24|.02415|.05415|
|29|.03124|.06124|
|30|.03714|.04714|
|32|.03804|.03804|
|36|.02826|.02826|

The minimum margin is 1480799 trillionths on 534 intervals
and 144024 cells. Use explicit prefixes for the old .009
r-threshold substitutions, so they cannot match the new
.019 error budget. Other assumptions as in REFINED_PROJECTED.

    python3 -B verify_191.py
    python3 -B verify_191.py --python

C++ box counts in band order are

    5655 9273 574367 121921 85667 26323 12771 15493 18593

The startup rectangle still uses the common outer cap 4.06
of WINDOW. The witness cap 4.057 is used for the projected
records, mass and tangent tests. The .0560 assertion in
the wrapper is the legacy linear estimate of
verify_tangent_price.py. The integral uses the local
box expression of WINDOW and OVERLAP instead.

Independent Python replay matched all nine C++ box, cell and depth
triples (870063 boxes, 20468437 cells).
