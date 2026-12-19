# Raising the cap and retaining the effect of shifted activation

## Global inputs

Throughout this note and SHIFT_PRICE, continuous/global/FAMILY.md
and the unrestricted theorem give Γ>.8015037351341863>.8.
Thus A=Γ/(1−Γ)>4, as in EFFECTIVE_STARTUP. This justifies
both the divisor 4 and b−1≤δ/4 in the shifted estimate.

Run python3.12 -B verify_cap4042.py. The proof of S54 with
K≤4.042 uses the same large-S comparison (18·4.042³<1200).
The PROJECTED proof uses the new cap in the initial budget,
the target and the exponential root inequalities. In both
integer verifiers replace the ratio 501/124 by 2021/500,
keeping every reference mesh and price unchanged. To construct
valid trial roots, decrease any failing original integer root
by the factor 9999/10000 rounded down until it passes. The
unmodified strict checks with the new constants run again on
the complete resulting data, including every root test.
For S54 the least margin is at least .049493441613 over
4360 cells, for PROJECTED at least .000478639946 over 19928.
This makes no change to the unrestricted optimum itself.

## A second base price for Δ≥δ

Write X=bar x, Y=bar Y and f=X/X(1). On [1,S],
∫f=p, c≤f≤1 with c=(1+p)/(S+K) because
X(1)=(S+K−Δ)/(1+p). Put G₁=G(1)=S−1−p.
Using G=S−z−Y/X and integrating (Y/z)' gives

    ∫ G f/z² = S∫ f/z² − p.

The largest possible last integral of f/z² is obtained by
putting 1 on [1,1+a] and c thereafter, where
a=(p−c(S−1))/(1−c). Indeed the difference from f has
integral zero and changes sign from positive to negative.
Thus the coefficient of Δ−δ from BRIDGE (4) is at least

    [1+G₁−∫ G f/z²]/A ≥ [c+S(1−c)/(1+a)]/A
      = [c+S(G₁+K)²/((S+K)K(1+p))]/A.

Here A is the unrestricted odds. In the fixed-point test
use lower p in c, upper band S and 4.05 in its denominator,
lower band S in S/(S+4.05), lower pk'+4 in the square,
upper p elsewhere and 4.05 for both remaining odds divisors.
Cap this price at .69 and take the larger of this and the
previous raised price. This applies only in the two bands
from 24 to 30 when the lower r proves Δ≥δ.

## The other direction of the activation shift

When Δ<δ the projected activation is b=1+(δ−Δ)/A.
Above b the real posting density divided by Γ exceeds the
artificial D by X(z)/z² times ∫₁ᵇ 1/X, at least (b−1)f(z)/z².
Below b the missing integral is at most (b−1)G₁. Thus in
SHORT_STARTUP §2 replace the coefficient (1+G₁)/A by

    [1+G₁−∫_b^S G f/z²]/A.

For S≥24, G₁≤11, δ≤.004, we have c≥13/28.05
since (S−11)/(S+4.05) is increasing. Also G(z)≥G₁−(z−1)
by the slope bound. Integrating the positive part from 1,
then losing at most .011 below b, gives the upper coefficient

    [1+G₁−(13/28.05)(G₁−log(1+G₁)−.011)]/4 ≤ 2.03.

The numerator increases in G₁ and log 12<2.5.

## Full activation from 901 costs

MOMENT_PRICE leaves 901≤k≤1500 for this step. At
g/(1−g)+.004 the 900-positive-cost CHORD_WITNESS score exceeds
one by at least 4100907/10^12, so K≤4.042. The same moment,
length and buyer-mass checks run with 2021/500 throughout.
BRIDGE uses the unchanged 4.05 outer bound and LEVEL uses 4.1.
The S54 and PROJECTED inputs are the enlarged ones above.

Use the lower bounds on Δ of MOMENT_PRICE with 1500 replacing
2400, so Δ≥(1+1/4.05)r+d. For r≥.0026 this is at least δ.
In that case pay .0103 since (30/16+.69)·.004<.0103,
using the improved price on the two bands starting at 24
and 29. On boxes crossing the r threshold use the lower-r
test. For S≤24 use the original price with error .017
at small r, by the same formula as MOMENT_PRICE.

For 24≤S≤30 and smaller r use the original base price with
error max(.0103,.0145−1.7r). Indeed if Δ<δ the bound is

    (30/16)·.004 + 2.03(.004−Δ) + .65Δ
    ≤ .0145−1.7r

by the preceding lower bound on Δ. The other case uses
.0103. Round the debit down and use lower r. For S≥30
the unchanged projected rows alone suffice.

Run python3.12 -B verify_wider_price.py and again with --python
after verify_cap4042.py. The C++ startup box counts were
8583 7933 24175 2905 4561 7467 17199 21987 28473.
The Python implementation matched all box and cell counts and had maximum scaled sum 2238958613967.
