# Full activation from 329 costs

Use COUPLED_PRICE under its existing hypotheses. The two
remaining windows for this assertion are [361,400] and
[329,360]. Denote the upper count of the current window by n
and the upper bound on δ by e. CHORD_WITNESS gives the following
lower bounds on the excess in trillionths, evaluated at the
lower unrestricted odds plus e.

| m | n | e | excess | cap | S54 margin | PROJECTED margin |
|---|---|---|---|---|---|---|
|360|400|.010|3555288|4.048|10384675330|62953691|
|328|360|.011|10875594|4.049|1659500904|464463332|

Both margins use trillionths. The caps satisfy 18 cap³<1200
and are below 4.05. Run the same strict root and mesh checks
as WIDER_PRICE, with the first five optional errors respectively

    .037 .043 .027 .017 .008
    .040 .045 .030 .020 .011

and the remaining ones zero. Use the cap in the length and
mass tests throughout and B=1+cap for the coupled test.

## Count-dependent bounds

In SHIFT_PRICE's tail term use J²/(2np), and use n in d as
well. Keep the 1.10 and 1.11 shift coefficients. In the
second window the omitted losses are at most 11e/4≤.0303
and 10e/4≤.0275, with log 12<2.49 and log 11<2.4.
The first window uses .0275 and .025. Before S=20 the error
bounds are .043 and .047. Between 20 and 24 use .0261
and .0288. For S<24 in the 361–400 cost window, use .0257 once
the lower r reaches .0074. For S<24 in the 329–360 cost
window, use .0283 once it reaches .0082. Both substitutions
follow because the lower decrement exceeds e.

On 24≤S≤30 in the first window use
max(.0257,.0288−.5r), exactly as in COUPLED_PRICE.
In the second window retain the actual rounded-down price μ
used by the integral and set

    D₀=exp(k'_lo) [r_lo+(p_lo k'_lo−L_hi)₊²/(2n p_hi)].

This is a lower bound on Δ by SHIFT_PRICE. If Δ≥δ the
base-price error is at most (S_hi/16+μ)δ. If Δ<δ it is
at most (S_hi/16+1.10)δ−(1.10−μ)Δ. Thus in both cases use

    (S_hi/16+1.10)e − (1.10−μ) min(e,D₀).

The first case uses min(e,D₀)≤e, and the
second uses min(e,D₀)≤Δ and δ≤e. The code
rounds the subtracted product down. The integral keeps the
separate tail debit on the left of BRIDGE (11), as before.

## Prefix weight in the second window

Use GEOMETRIC_WEIGHT in the radial identity underlying
COUPLED_PRICE. Its additional prefix children are disjoint
from the first-level nodes used for the HARMONIC bound.
The proof there works with the current B≥1+K in the
source bound. In particular the coefficient of 1+H is at least

    (C/Q) [1+(1−Q)h/(b−μ)] ≥ (C/Q) [1+(1−Q)/(1+L)].

Since (1−Q)/Q≥L/p, a lower bound is
R₀=R[1+L_lo/((P+L_lo)(1+L_hi))], with P the upper p.
Use R₀ in both places of the radial mass bound only.
The final tangent comparison retains the original R.

## Reproduction

Run with Python 3.12, from this directory, assertions enabled.

    python3 -B verify_cap4048.py
    python3 -B verify_finite_price.py
    python3 -B verify_finite_price.py --python
    python3 -B verify_cap4049.py
    python3 -B verify_local_price.py
    python3 -B verify_local_price.py --python

C++ startup box counts in band order

    6907 13411 335855 43627 7607 7547 14195 17689 22037
    6831 16643 250241 185341 13937 8175 13993 17393 21545
