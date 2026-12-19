# Full activation from 1501 costs

Only 1501≤k≤2400 remains for this claim by STEP_LENGTH.
The CHORD_WITNESS construction with 1500 positive costs gives
a root excess of at least 2888600/10^12 at odds
g/(1−g)+.0024. Thus δ≤.0024 and still K≤501/124.

## First-level and deeper contributions

In STEP_LENGTH notation let B=1+501/124. For the radial
bound apply HARMONIC to weights s_i/B of sum C/B. Take

    a=t−(Z−C/B)₊/(1−b),  j=−log(1−C/[B(1+Z)]).

This is a valid upper hazard budget since z≥Z and unused
gain is nonnegative. Then a>j and

    H ≥ [C+Baj/(a−j)]/(B−C).

Use this simultaneously with STEP_LENGTH. Further, by the
exact LIVE_BLOCK sum, Σw L_v=C/K+yH. The first level
contributes exactly z≤(1−b)t, and each deeper denominator
is at most E(1)/F=1+Z. Thus also

    H ≥ W₀ + (C/K+yH−(1−b)t)₊/(1+Z).

This is evaluated once with the previously established lower
H on the right. In verify_step_moment.py use the upper
1−b and upper C to reduce the debit, the lower C and upper
Z for j, and three positive terms of twice atanh. The four
new lower bounds on L (not x) are .46,.32,.225,.215 at
S≤20,24,29,30, using 165,329,495,607 boxes respectively.

On 24≤S≤30 one also has H>1.43. Substitute
Z=CS/(S+K)−1 and C/[B(1+Z)]=(1+K/S)/B in the first
bound. Use 1−b≤1−y and lower y=C/(S+K).
The check verify_band_mass.py takes lower C, lower S and
upper K for C[S/(S+K)−1/B]−1 in the debit, and upper S
and K≥4 in j. It uses 235 rational boxes. Thus the low
mass test of FINITE_GAP can use 1.43 on these two bands.

## Charging the decrease of projected loss

Keep the BRIDGE notation k',p,r and Δ. For S≤30,
FINITE_GAP with the r term retained gives

    Δ ≥ exp(k') [r+(1+p)(u²+J²/k)/(2p²)].

Indeed H≥(1+1/q)Y(1), and subtracting bar H first gives
(1/q−1/p)bar Y(1)≥r exp(k') separately. Use u=.135
in [24,30] and u=.185 below 24 as in STEP_LENGTH.
This gives Δ≥(1+1/4.05)r+d where

    d=(1+1/4.05)(.135²/48+5.5²/(48·2400)) on [24,30],
    d=(1+1/4.05)·.185²/48 on [1,24].

Thus r≥.0015 implies Δ≥δ. For smaller r use the base
error .010. Indeed for Δ<δ the STEP_LENGTH bound is
(S/16)·.0024+3(.0024−d)+.65d, and for Δ≥δ the old
(S/16+.65)·.0024 also suffices.

For r≥.0015 on [24,30] raise the base price by .04.
In BRIDGE (4) the function bar x(z)/bar x(1) is at most
one and has integral p. Since G(z)/z² decreases, placing
this entire mass first on [1,1+p] gives an upper bound
on the subtracted integral. Moreover with v=.215 we have
G(1)−G(z)≥min(z−1,v) because L≥v. Thus the bracket in
that proof is at least

    G(1)/(1+p)+log(1+v)−v/(1+p).

Here p≥23/2.63>8, so the additional term exceeds
2v/(2+v)−v/9>.04·4.05. Apply the improved coefficient
to Δ−δ≥0 in EFFECTIVE_STARTUP §3. The enlarged price
is at most .69, hence error (30/16+.69)·.0024<.0062
suffices. For S≤24 and r≥.0015 use this same error but
keep the old price. Each threshold on r uses the lower
box endpoint. The optional projected rows are unchanged.

## Replay

Run python3 -B verify_moment_price.py and repeat with --python.
The C++ box counts are 7761 7031 86411 2905 4561 7467
17199 21987 28473. The band mass and length subroutines are
executed on import, with assertions mandatory.
The Python replay matched all nine box and cell counts (maximum scaled sum 2238958613967).
