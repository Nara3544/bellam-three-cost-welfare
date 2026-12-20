# Local price on the two bands covering [24,30]

Use DENSITY_PRICE with u=1+a. In the centered kernel bound retain

    2v/(2+v) − 2v/u + (v+v²/2)/u².

This lower estimate increases in u for u≥1+v, since its derivative
is 2v(u−1−v/2)/u³. Evaluate at the same lower span as before and
round the positive correction down. The price uses the intersection
of the band with the outward enclosure of S=1+p(1+k′) for c, the
increasing factor S/(S+κ) and the gain multiplier S. In the square
use K≥4.037 from FAMILY. All denominators involving an upper
odds still use κ. The cap .85 is unchanged.

Run python3 -B verify_local_density.py for 3150 rational checks
of the centered increment. This does not check the startup integral.

## Current application

Use PREFIX_MEAN and verify_134.py for the complete 134–143
window with N=143. The earlier N=138 trial is superseded.
