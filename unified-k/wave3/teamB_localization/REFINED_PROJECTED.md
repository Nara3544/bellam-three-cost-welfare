# Activation on 202–213 costs

Use DUAL_GAP's sharper proof with κ=4.056, δ≤.018,
n=213, chord m=201 (excess 20495068 trillionths).
Use .0495 and .045 for the two shift allowances. Below 24
use .077 below 20 and .047 above, reduced to .0463 at
r_lo≥.0141. All these substitutions retain the rational
checks inherited from verify_tangent_price.py.

## Projected records

Use the original continuous/global/projected.json.gz. For
each record ending at U≤36 split its S interval in half,
rounding the internal boundary down to trillionths. For each
of the resulting records keep the original reference price
and restrict the original step function to the new upper
endpoint. Split each surviving cell in half by the same
rounding rule, repeating its X. Double the distinguished
index so that it still points to the same left endpoint.

For every original trial root truncate at the distance to the
new lower S endpoint and decrease it by a factor .9999 rounded
down until accepted or zero. At inserted points following a
positive trial root use 16 bisections, retaining a positive
trial only if the exact polynomial check accepts it.
The bisection need not maximize the root. After construction
verify_projected.py checks all hypotheses again, including
positivity wherever needed, the price floor and coverage,
with the 4056/1000 cap and the following errors.

| Band end | Added error | Total error |
|---|---|---|
|24|.02200|.05200|
|29|.02872|.05872|
|30|.03452|.04452|
|32|.03534|.03534|
|36|.02540|.02540|

Above 36 use the original mesh and zero error. Both scales
10^12 and 10^9 are divisible by 100000, so the additions in
the projected and startup checks agree exactly. The projected
check gives minimum margin 169362 trillionths over 278
intervals and 73112 cells. UPPER406 is unchanged.

## Replay

    python3 -B verify_202.py
    python3 -B verify_202.py --python

C++ box counts in band order are

    5501 8737 325417 56383 41123 16775 12917 15745 19015

Both integral implementations matched in each band, including
depth, with 501613 boxes and 9360080 cells in total.
