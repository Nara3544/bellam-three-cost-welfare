# Finer harmonic tests for 134–143 costs

Both verify_134.py and verify_139.py apply LOCAL_DENSITY and
the finite hazard correction in DENSITY_PRICE with N equal to
the upper endpoint of the cost window. After the hazard change
alone the 139 window still reached the depth guard on [29,30].
The checks below replace the two fixed tests in SHORTER_FLOOR.

Use ADAPTIVE_BINS at the following pairs (100λ,100f_max).

    (68,5) (66,7) (65,7) (64,8) (62,10) (60,13)
    (58,16) (56,16) (54,16) (52,16) (50,16)

For each pair, c=(1−λ)/λ≤1. The generator checks exactly that

    (31/20) [39/50 + f_max (1/c−1)/3]² < 1.

Hence the same triangle factor 1.55 applies whenever the used
lower fraction f≤f_max. Each trial starts from the original
unboosted j. Recompute both the trial and its complement using
this λ. The starting lower score g is in [.10,.40) in the
guarded case by SHORTER_FLOOR. Visit grid endpoints in steps
of .01 from .11 through λ, skipping those ≤g, then taking
each successful endpoint as the next lower score. Thus the
tested bins cover [g,λ] without gaps, including off-grid g.
All length denominators are positive since .68·5.065<4.037.
A failure leaves the starting score unchanged for the next
trial. Use the first successful λ or retain the original
OVERLAP bound. Only a success can produce a value ≥.50.
No compatibility between trials is required since each
certifies a bound for the entire box.
