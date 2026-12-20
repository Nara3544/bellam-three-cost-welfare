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

## Trial for 134–138 costs

Run python3 -B verify_134.py. Use κ=4.065, e=.027, N=138 in
the finite hazard correction, denominator 4.037·4.064, and
133 chord steps. Base allowances below 20 and 24 are .115
and .0705, reduced to .0693 at r_lo≥.0213. Shift allowances
are .07425 and .0675. The legacy linear check uses .081.
The projected totals through band 42 are .07152, .08149,
.06803, .05963, .05130 and .00051. On [31,32] and [33,36]
the totals reduce to .05290 and .03230. See SHORTER_FLOOR
for the accounting convention. The 534 projection records
(144024 cells) gave minimum margin 1583675 trillionths and
the chord excess was 42845030 trillionths. Integral coverage
must be verified separately before using this window.
