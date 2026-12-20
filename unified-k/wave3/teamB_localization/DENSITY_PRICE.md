# Recovering the initial density decrease in the price

In WIDER_PRICE's case Δ≥δ use its normalized projected
inverse acceptance f. Write g=G(1), c=(1+p)/(S+K) and
let f* equal 1 up to 1+a and c afterwards, where

    1+a = K(1+p)/(K+g).

This is the same comparison function as in WIDER_PRICE.
Its integral equals that of f, so

    ∫(f*−f)/z² = ∫(f*−f)(1/z²−1/(1+a)²).

The right integrand is nonnegative. Moreover P=p on
[1,1+L], so f(1+t)=exp(−t/p) there. For any length
0≤v≤min(a,L), monotonicity after v and exp(u)≥1+u give

    1−f(1+t) ≥ min(t,v)/(p+v)     for 0≤t≤a.

Integrating against the centered kernel gives a gain of
at least

    [log(1+v)−v/(1+a)−(av−v²/2)/(1+a)²]/(p+v)
    ≥ [2v/(2+v)−2v/(1+a)]₊/(p+v).

In the last line use the already proved nonnegativity and
the first term of the atanh series. By WIDER_PRICE's
identity ∫G f/z²=S∫f/z²−p, multiply this gain by S/A
to obtain an additive lower bound on the price.

The code takes a lower span for 1+a using K≥4.037,
lower p and upper g. It sets v equal to the smaller of
the lower L and the positive part of span−1. It rounds the
first fraction down and the second up, uses upper p and
upper odds for the final denominator and lower S in the
numerator. Clip the strengthened price at .85. This is
only used on [24,30] with the local error formula, which
takes F at least the chosen price even for Δ<δ. The
older .69 scalar check is not used to justify that formula.

Run python3 -B verify_density_price.py for the two exact
triangle constants and 3150 rational cases of the generated
Python increment. The C++ insertion is checked for presence
only by this regression. The argument above, not the sampled
cases, establishes the estimate.

## Trial for 139–143 costs

Follow SHORTER_FLOOR with e=.026, n=143, κ=4.064 and
138 cubic chord steps. The local denominator is 4.037·4.063.
The two omitted shifts are .0715 and .065. The legacy
linear check uses .078. The errors below 20 and 24 are
.111 and .0679, the latter reduced to .0667 at r_lo≥.0205.
Raise the base price on the two bands from 24 to 30 as above.
For the optional projected prices use total errors .06935,
.07896, .06542, .05693 and .04842, reduced on [31,32]
and [33,36] to .05011 and .02934. Later rows are unchanged.
The chord excess is 35068508 trillionths. The 534 projected
records and 144024 cells give minimum margin 603915 trillionths.

Run python3 -B verify_139.py for the complete check. The
projection and chord comparisons alone are insufficient.

For the exact distinction between total and added errors see
SHORTER_FLOOR, Projected error accounting. In the initial run
the band [29,30] hit the depth guard at 68. This is inconclusive.

## Finite hazard correction

Set N=143. For live hazards a_i pad to N entries with zeros.
Their survival product is 1/C. Thus for t≥log C, AM-GM gives

    Σ a_i ≤ N(1−exp(−t/N)) ≤ t−t²/(2N)+t³/(6N²).

The last inequality follows from Taylor's theorem with positive
fourth-order remainder for exp(−t/N). In finite_hazard.py take
t=logone(c1−U) in fixed-point units. Round the subtracted square
down and the cubic up. Use this bound in HARMONIC both before
the unused-gain debit and for the full first level, and in
SECOND_LAYER for Σ_live(a_i−z_i/A). These three uses require
only an upper bound on Σ a_i. The former quadratic debit on the
log bound is replaced, not accumulated. Both lower atanh sums
also retain the fifth and seventh powers with downward rounding.
