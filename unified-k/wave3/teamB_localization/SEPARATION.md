# Variance forced by the prefix children

Use CONTACT_MEAN and GEOMETRIC_WEIGHT. Put
λ=(P−C/Q)/n(b), with P the exact radial factor.
The incoming prefix children have weight H−W≥λ(1+H)
by the weighted score argument for P. Therefore

    H≥(W+λ)/(1−λ),    α=(H−W)/H≥λ(1+1/H).

Consider the probability w/H on all nonroot nodes. Give nodes
in J the value X=v−c, and all others zero. Its mean m=Y/H
is positive. On the incoming prefix children X≤b−c. The
conditional means on this group and its complement therefore
give, by total variance,

    ȳ = E[X²]/m ≥ m + α (m−b+c)₊² / [(1−α)m].

Indeed if the prefix mean is m₀, the between-group variance
is α(m−m₀)²/(1−α). The expression increases with m and α
since (m−s)₊²/m is increasing for s≥0. Thus the lower bound
for m in CONTACT_MEAN can be improved when used to bound ȳ.
No independence between the child group and J is assumed.

## Interval substitutions

Use verify_separation.py with the coordinates of CONTACT_MEAN.
The script takes twelve passes. The variable Z bounds z below,
initially by C/L. The first-level argument in THREE_LIVE yields
W≥Z/(1−μ+Z/2−Z/t) for t=log C, using the unrestricted
triangular sum. Round W down to millionths. Bound n(b) above
by min(L,K(b−μ−Qh)/(Qb)), then use the explicit lower P
in QUADRATIC with the C/Q term removed algebraically for λ.
The quadratic constraint gives

    z≥(C−1+μ)/(1+K²Q/[4C(1+H)+KQH])

by substituting h=(C−1+μ−z)/(KQ) and dropping the W term.
Round down as for W. The fraction added to one increases
with K,Q. For lower h₀,c₀ use h₀H+(c₀−h₀)₊W in the flow
deduction, valid because H≥W. This gives the upper H used
in both m and α after rearranging the quadratic constraint.
The code's E includes K. The upper price used for the cutoff
loss is E(1+√(1−4r))/(2C(1+H)), capped at b. Square roots
and remaining roundings follow CONTACT_MEAN.

Run python3 -B verify_separation.py. PASS 22519 followed by
PASS separation 28023 excludes Q≤117/200 at all live counts
under the inactive hypotheses. This is a conditional mass
bound and does not exclude inactivity.
