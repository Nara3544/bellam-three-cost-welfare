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
