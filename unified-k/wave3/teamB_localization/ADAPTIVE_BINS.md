# Keeping the actual tangent parameter in the harmonic gap

Use DUAL_GAP with λ=29/50 and the same hypotheses on the
triangle, b≤.78 and 0≤f≤.16. For c=(1−λ)/λ=21/29 and
h=(f−e/λ)₊ the mean denominator is bounded by

    b + h(1/c−1)/3 ≤ 39/50 + (4/25)(8/63).

The inverse square of the right side exceeds 31/20. Thus the
same factor 1.55 applies to the triangle gain and the linear
debit. As before λz≤Z+eD follows by summing the individual
deficits, so the support of the positive triangle fits.

Use the actual downward-rounded trial j* and the upper
hazard budget a of the box. When j*<a choose t=j*/(a−j*).
Then 1/(1+t)=1−j*/a, so use the rounded-down value
u=1−ceil_grid(j*/a) instead of a universal 5/18.
This is a choice of dual parameter, not a statement that
a lower bound on the true j* bounds its complement below.
Indeed HARMONIC is valid for every t≥0. With the chosen
parameter, the DUAL_GAP proof gives the lower bound

    (1+t)² j* − t² a = a j*/(a−j*)

provided that each bin [g,h] passes

    (u−d/v)₊²/d ≥ (31/20) f (λ−g)₊/[(1−λ)g].

Here d is the upper length bound for h and v the lower
denominator bound. The test uses a floor on the left and
a ceiling on the right. The first bin starts at the OVERLAP
floor (at least .10) and ends at .20. The rest advance by
.02 through .58. When the starting floor exceeds .20 the
first check is redundant and the remaining bins still cover
all necessary scores. A failed check simply retains OVERLAP.
The previous floor cannot collide with the new sentinel .58
because L≤1 gives a floor at most .5.

## Parameters for 150–156

Use LOCAL_DENOMINATOR with n=156, 149 cubic chord steps,
e=.024, κ=4.062, B=5.062. The local denominator uses
4.037·4.061. Shift allowances are .066 and .060. The
legacy linear assertion uses .072. Use .102 below 20,
then .0627 below 24, reduced to .0616 at r_lo≥.0189.
Projected total errors through 36 are .06501, .07390,
.06020, .05154 and .04267, reduced on [31,32] and
[33,36] to .04454 and .02341 respectively. Use the same
mesh, prices, later zero errors and length floors as before.

Run python3 -B verify_150.py and optionally add --python
for the independent integral path.

## Two exact normalizations

In COUPLED_PRICE units the HARMONIC debit satisfies

    (z−C/B)/(1−b) = [J−(S+K)/B]/p.

Use B=1+κ fixed, as in the score weights n_i/B. The
numerator is nonnegative by high equality. Use lower J,
upper S and κ, clamp to zero and divide by upper p.
This eliminates the loss from bounding y and b separately.

For the mass test HARMONIC gives the logarithm
log(1+z/(1−μ)). Since 1−μ=(1+p+L)y=(S−J)y,
its atanh argument is J/(2S−J). In particular J<S.
Reject if lower J≥upper S, otherwise maximize the original
lower argument with lower J divided by twice upper S minus
lower J. Both operations are monotone in the required
directions. The AM-GM correction continues to apply because
the original harmonic product used exactly 1−μ.

The chord excess is 7130150 trillionths. The projected check
covers 534 records and 144024 cells with minimum margin
109647 trillionths. The C++ box counts are

    6163 8959 1224811 695397 159417 57067 11989 14349 17015

This excludes the inactive case in this window conditional on
the inherited results. The paired replay and analytic review
are separate checks.

As in LOCAL_DENOMINATOR the first-cost lower bound uses ten
iterations. The redundant first bin can only prevent use of
the stronger correction, never exclude a box by itself.

The Python and C++ startup replays matched all nine bands via
replay_activation.py 150 (2195167 boxes, 72983532 cells).
