# Two additional reciprocal inequalities

Use the pointwise proof in MIXED_TRIALS with α≥.22, rat≥.222,
f=min(frac,.056), t=19/8 and c=.44. Here rat is a lower
bound on Z in DUAL_GAP's normalized triangle calculation.
For SV≥22.30 use λ=.65, and for SV≥21.40 use λ=.64.
Indeed the upper bound on the denominator mean is now

    .778 + .056 (λ/(1−λ)−1)/3 ≤ .794,

whose inverse square exceeds 1.55. The cap applies both to the
gain and to the compensation term. Run python3 -B high_trials.py
for 430 and 420 exact bin checks. These pointwise checks alone
do not certify any window.

## Preliminary 87 through 90

Use verify_87.py with N=90, κ=4.080, e=.042 and UPPER408.
The band mass floor is reduced to 1.41 in both the proof and
the integral. The shifts are .1155 and .105, the local denominator
is 4.037·4.079, and the legacy error is .126. Below 20 use .179,
below 24 use .1101 reduced to .1078 for r≥.0332.
Initial total errors in units of 1e−5 are 9599,11424,10767,
10010,8066,5190. The projection check on 534 intervals and
144024 cells returned minimum margin 242499 trillionths.
The 86-step chord excess was 107521890 trillionths.
The integral is still open. The baseline driver uses MIXED_TRIALS
without the two additional rows above.
