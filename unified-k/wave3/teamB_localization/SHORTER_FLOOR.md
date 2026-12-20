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
