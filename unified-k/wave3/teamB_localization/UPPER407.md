# Rescaled upper comparison through odds 4.07

Assume the hypotheses of UPPER406 with K≤407/100. The same
S≥1200 argument applies since the degree-five Taylor sum at
1.7 exceeds 5.07 and 2·2.7²·4.07³<1200.

For each remaining interval [L,u] use a trial record with
endpoint U, either the original record or a neighbor. Rescale
each mesh point v to 1+(v−1)(u−1)/(U−1), rounded down on the
grid of step 10⁻¹². Keep the original reference values and
multiplier. At a new endpoint v' clip the weight to the
remaining allowance 1−1/v' minus the cumulative previous
weight, rounded down. Recompute each profit floor by integer
bisection using the new u and K cap. This only proposes data.
Accept a record if the original S54 checker at cap 4.07
validates every condition, otherwise try the next candidate
and bisect if needed. A depth limit aborts unresolved runs.
Recheck the entire assembled cover from 54 to 1200.

    python3 -B verify_upper407.py

The replay covers 25 intervals and 7080 cells. Its least
scaled margin is 1123303365 trillionths. This extends only
the S≥54 comparison. Startup and projected inequalities
need their own checks at any increased cap.
