# Recovering the harmonic slack at low scores

Use OVERLAP notation. Normalize all denominator and gain units
by D, writing l_i=L_i/D, r_i=Y_i/D, z'_i=z_i/D,
α_i=n_i/B, w'_i=α_i z'_i, u'_i=Σ_{h<i}w'_h.
Let f be any lower bound on (z−Z)/D, and a the upper budget
on Σ w'_i/r_i in HARMONIC. Write j for the old reciprocal
bound *including* the AM-GM correction but before the triangle.

Take λ=.55, even if some α_i<λ. Define
e_i=z'_i(λ−α_i)₊ and e=Σ e_i. Then l_i+r_i≤V_i where

    V_i=min(1−Z/D+u'_i,1−z/D+(u'_i+e)/λ).

The second bound follows by summing λz'_h≤w'_h+e_h.
Both candidates are ≥v=1−z/D. As in OVERLAP, the extra
reciprocal triangle has height at least (f−e/λ)₊ at zero
and ends by Z/D since λz≤Z+eD. Hence

    Σ w'_i/V_i ≥ j + λ f²/[2(1−λ)] − fe/(1−λ).

This uses the tangent of the positive-part square at f.
Put j*=j+λf²/[2(1−λ)], using a downward rounded addition.
Require 4j*≤3a and put t=j*/(a−j*), so 1/(1+t)≥1/4.
For each rank the normalized gap satisfies

    (1/l_i+t²/r_i)/(1+t)² − 1/V_i
      ≥ (1/(1+t)−l_i/V_i)² / [l_i(1−l_i/V_i)].

Indeed replace r_i by V_i−l_i and expand. Thus the gap is
nonnegative, and at least (1/4−d/v)₊²/d whenever l_i≤d.
For α_i in [g,h] with h≤.55 the frozen recursion implies
Bα_i≥K(1−1/(S l_i)), so d=1/[S(1−hB/4.037)] suffices.
For each of the bins cut at .25, .40, .55, starting at the
OVERLAP score floor (at least .10 here), test

    (1/4−d/v)₊²/d ≥ [f/(1−λ)] (λ−g)₊/g.

Empty bins can be tested harmlessly. Use upper d, lower v,
and the same fixed rounded-down f on both sides of the argument.
Multiplying by w'_i and summing pays for fe/(1−λ). Thus
Σ w'_i/l_i≥(1+t)²j*−t²a=aj*/(a−j*). This proves exactly
the score bound needed by the verifier. It makes no claim
that .55 is an actual lower bound for α_i. If any check
fails, retain OVERLAP's original triangle instead.

## Sharper integral for the triangle

In verify_mean_gap.py additionally require 1−Z/D≤.78 and f≤.16.
Write b=1−Z/D, h=(f−e/λ)₊, c=(1−λ)/λ, T(u)=(h−cu)₊.
The extra reciprocal at u is at least
T(u)/[(b+u)(b+u−T(u))]. This is decreasing and the interval
of positive T is covered by the rectangles as before.
Take the integral against the normalized triangular density
proportional to T when h>0. The two denominators are positive.
By arithmetic-geometric means and convexity of inverse square,
the average of their reciprocal product is at least

    [b+h/(3c)−h/3]^(−2) ≥ [.78+.16·(2/27)]^(−2) > 1.55.

Here the means of u and T are h/(3c) and 2h/3.
Thus multiply both the triangle increment and its deficit
charge by 1.55. Require 18j*≤13a, use 5/18 in place of 1/4,
and use bins cut at .25, .35, .45, .50 and .55.

## Trial parameters

The scripts test 214 through 226 costs, using m_chord=213,
κ=4.055, δ≤.017, n=226, and PROJECTED errors .053, .060,
.046, .037, .029 then zero. Shift allowances are .047 and
.0425, using 4.037 in the first coefficient denominator.
The errors below 24 are .073 below 20 and .0444 above,
reduced to .0437 when r_lo≥.0133.
The original verify_dual_gap.py reaches its depth limit in
[29,30] at p_lo=19.073305867 and passes the other eight bands.
That outcome does not certify this range.

With the sharper triangle, run

    python3 -B verify_mean_gap.py
    python3 -B verify_mean_gap.py --python

The C++ run covers all nine bands with box counts

    5363 9077 236983 116519 94997 49669 13073 15999 19359

The chord excess is 25967453 trillionths, and the minimum
PROJECTED margin is 107141499 trillionths.

## Verifier details

The first proof alone is the experiment `python3 -B verify_dual_gap.py`
(expected to report an unresolved box). The successful script
verify_mean_gap.py uses the sharper integral or the original
OVERLAP triangle, never the intermediate experiment.
Its extra test requires the computed floor lam≥.10 and s≥24.
Here rat is a lower bound on Z/D, frac is f, vlow bounds v
below and length bounds d above. The frozen score inequality
uses y=D/S in K(1−y/L_i). In the trial addition the quotient
λ/(1−λ), f², its product with 1.55, the combined product
and division by two all round down. This same rounded addition
is used on success. The Python replay matches C++ in every
band for box count, cell count and depth (561039 boxes,
10221003 cells).
