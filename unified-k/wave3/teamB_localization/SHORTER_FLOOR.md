# Parameters for 144–149 costs

Use ADAPTIVE_BINS with n=149, 143 cubic chord steps, e=.025,
κ=4.063, B=5.063. The local denominator uses 4.037·4.062.
In the band ending at 30 lower the coarse length bound to
.133. Use this same bound for the moment check, the scalar
gap check and the initial interval in the finite decrement,
including the maximum with the iterated x floor.

The shift allowances are .06875 (rounded up to .0688 in
the scalar check) and .0625. For the latter coefficient
use A≥4.037 in SHIFT_PRICE instead of A≥4. The upper
numerator 1+2.4+(12·2.4−20)/9+.0625 is below 1.11·4.037.
The legacy linear check uses .075. Use .107 below 20 and
.0653 up to 24, reduced to .0642 at r_lo≥.0197.

The total projected errors through 36 are .06719, .07643,
.06281, .05423, .04554. On [31,32] and [33,36] they are
reduced to .04732 and .02637 under the previous lower
endpoint tests. Prices and later zero errors are unchanged.
The chord excess is 4357780 trillionths and the minimum
projected margin is 217164 trillionths over 534 records
and 144024 cells.

Run python3 -B verify_144.py or add --python for the
alternative integral checker. These scalar results alone
do not exclude inactive sellers.

## Second harmonic trial

When the same lower unused fraction f used in ADAPTIVE_BINS
is at most .08, first try λ=.64. Here (1/c−1)/3=7/27,
so the mean denominator is at most .78+.08·7/27, whose
inverse square exceeds 1.55. This bound needs only f≤.08
because the triangle is formed from the lower fraction f,
not the true unused fraction. Extend the .02 bins through
.64 and use 1−λ=.36 in both gain and debit. On failure,
use ADAPTIVE_BINS unmodified. Both trials still require
the actual dual parameter test on every bin.

The one-trial version reached the depth limit on [29,30]
near (p,k',r,L)=(20.149850875,.439142130,0,.369560877).
This is inconclusive. The two-trial version rejects the
branch containing that point before depth 48.

The two-trial C++ check passed all nine bands with box counts

    6463 9385 1329249 944611 266749 116705 11853 14117 16731

Consequently this window excludes inactive extremizers under
the standing hypotheses of ADAPTIVE_BINS.

## Projected error accounting for this window and DENSITY_PRICE

The table gives totals. In continuous/global/verify_projected.py,
BANDS supplies eps = 3,3,1,0,0 in hundredths. The patch inherited
from verify_cap4050.py retains eps*(Q//100) and adds the window
dictionary entry times Q//100000. The generated startup code
does the same via err*U//100 plus the dictionary in Python and
the initial Band.error plus u.error+= in C++. Thus in units of
10⁻⁵ the first five unsplit totals are

    144: (3000,3000,1000,0,0) + (3719,4643,5281,5423,4554)
       = (6719,7643,6281,5423,4554)
    139: (3000,3000,1000,0,0) + (3935,4896,5542,5693,4842)
       = (6935,7896,6542,5693,4842).

The two split rows have zero base error. Their S thresholds
31 and 33 correspond to p(1+k′) thresholds 30 and 32 because
S=1+p(1+k′). Rounding the latter product down delays a reduction.
The projection mesh has both boundaries. At a shared endpoint
use the certificate on the right. The ordinary lambda is at
most (4.037/B) times L/(1+L), with L here the running lower
endpoint. The initial bound L≤20 alone would not separate the
sentinels. For the sentinel logic see the restriction below.

The generated harmonic block runs only for upper endpoint L≤1.
Hence the initial lambda is below .4 (4.037 < .8 B). Only a
successful bin test can set it to .58 or .64.

The C++ and Python band counts agreed in replay_activation.py 144
over all nine bands, 2715863 boxes and 90715123 cells.
