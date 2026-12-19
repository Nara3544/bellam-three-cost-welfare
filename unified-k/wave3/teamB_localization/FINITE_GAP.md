# Full activation from 3601 costs by charging the finite steps

Use BANDED_STARTUP and BRIDGE notation, writing k' for the
profit parameter and k for support size. By CHORD_WITNESS
only 3601≤k≤6000 needs attention. Its same construction
with m=3600 and odds g/(1−g)+.001 gives root score above
one by at least 1359445/10^12. Thus δ≤.001 and K≤501/124.
The length floors of BANDED_STARTUP continue to hold.

## Finite projection decrement

Write P₀=Y/x and p=P(1) as in BRIDGE, with d=1+L.
On each inter-cost level interval P₀ has slope −1 and
P is the maximum of P₀ and a constant (the best future
cost bid). Hence noncontact parts have slope zero for P,
and G=S−z−P falls at speed one there and is constant on
the contact parts. Beyond d the total noncontact length
is therefore G(d)=J. There are at most k such inter-cost
noncontact pieces, even splitting a hole at intervening
cost atoms: d is itself a cost level and the terminal
interval is all contact. On a piece of length v the gap
P−P₀ is at least distance from the left endpoint. Thus

    ∫_d^S (1/P₀−1/P) ≥ Σ v²/(2p²) ≥ J²/(2kp²).

The integrand is interpreted as zero in the terminal
contact interval. On the initial constant-slope segment
of length u=.135 for S≤30, the same estimate gives
u²/(2p²) in addition. Since H≥(1+1/p)Y(1),
bar H=(1+1/p)bar Y(1)≥(1+p)exp(k'), BRIDGE (1) gives

    Δ ≥ (1+p)exp(k') [u²+J²/k]/(2p²).

For 24≤S≤30, p<24, J≥(S+K)/(1+K)>5.5, k'>1/4.05.
Consequently Δ≥d₀=.135²/48+(1+1/4.05)·5.5²/(48·6000).

## Base error

For S≤30 one has pk'<11. Otherwise p≤18 and k'≥11/18.
The first budget in BRIDGE (10) gives
4.05≥k'+(1+p)(k'²/2+k'³/6), impossible since at fixed
pk' the right side increases in k' and its minimum under
these constraints is at pk'=11, k'=11/18. Also μ_b<.66.
For Δ<δ use the proof of BANDED_STARTUP with coefficient
(1+G(1))/A≤3. On [24,30] the error is bounded by

    (30/16)·.001 + 3(.001−d₀) + .66d₀ < .0038.

For S≤24 use (24/16+3)·.001<.006 instead. When Δ≥δ
the earlier (S/16+1)·.001 bound suffices. Optional rows
are unchanged and from S=30 onward are used alone.

## A second upper bound on each startup cell

The low buyer mass b in BRIDGE is exactly the nonroot mass
of LIVE_BLOCK (one unit high). It exceeds 6/5. Indeed use
the lower bound (C+C/D)/(1+κ−C) in SHORT_STARTUP §1 with
the same lower Qh and upper z. The exact one-dimensional
subdivision checks this assertion without a length condition.

By the startup budget b+q∫K(1,u)dQ(u)≤J in BRIDGE §5,
the low deficit at 1+s is at most g(1+s)(J−6/5)/q.
Here q denotes P₀(1), not the original seller zero mass.
This and BRIDGE (7) bound the same low term independently.
In STARTUP cell notation a second bound on the normalized
integrand after charging the price is

    g [(J−6/5)/q − m₀/p₊].

Use J≤p₊k'₊−L₋, 1/q≤(1+r₊)/p₋, and floor the
coefficient at zero before multiplying by the existing
upper cap on weighted mean g. Take the minimum of this
cell bound and the existing one before summing.

Run python3 -B verify_finite_gap.py and repeat with --python.
The C++ run checked 79 mass boxes and the nine integral
counts were 11621 15751 239935 6179 4561 7467 17199 21987 28473.
The Python integral replay matched every box and cell count.
Its maximum scaled sum was 2419636640193.
