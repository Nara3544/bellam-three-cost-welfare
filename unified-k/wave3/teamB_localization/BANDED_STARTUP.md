# Full activation for k≥11601

Use the same dependencies as SHORT_STARTUP, and let δ=K−A.
It suffices that δ≤.0006. This still ensures K≤501/124 by
the FAMILY upper bound. In BUYER_GRID take 11600 intervals,
using the harmless extra factor 1+1/10000 instead of 1+1/50000.
The rational odds check in verify_bands.py yields δ<.0006
for this seller budget and all larger ones.

## Localizing the initial gap

In each closed band with upper endpoint U, use Qh=C/(S+K)
≥C/(U+501/124) in SHORT_STARTUP §1. With x=(c−h)/h, the
same calculation gives x/(1+x)²>u/(1+u)² with the following
u, hence x>u because the function increases through 1.

    U      20    24    29    30    32    36    42    48    54
    1000u 250   185   140   135   120   105    87    75    67

This gives both L≥x>u and a constant original inverse slope
through level 1+u. In particular for S≤30 we may take u=.135.
BRIDGE gives p(1+k')=S−1 and k'>1/4.05, so p<24 here.
As in EFFECTIVE_STARTUP §2, the projected slope through this
segment equals its initial value times exp(−s/p), with initial
value at least one and no larger than the original slope.
Hence the projected mean decrement satisfies

    Δ ≥ ∫₀ᵘ s/(p+s) ds ≥ u²/[2(24+u)] = d₀.

## Keeping the projected estimates separate

For S≥30 use only the corresponding PROJECTED row at K.
It requires no global feasibility argument and pays zero
additional error. For 20≤S≤30 the optional PROJECTED row
is also used unchanged, with its original error.

For S≤30 the base price μ_b needs error at most .0024.
Indeed when Δ≥δ the bound of EFFECTIVE_STARTUP §3 costs
at most (30/16+1)δ. Otherwise SHORT_STARTUP §2 gives

    J_bar + μ_b Δ − 1 − S/K
    ≤ Sδ/16 + (1+G(1))(δ−Δ)/A + μ_b Δ
    ≤ (30/16)·.0006 + (15/4)(.0006−d₀) + d₀ < .0024.

Here G(1)≤√(2p·4.05)<14 and μ_b≤1. The last substitution
uses the negative coefficient of Δ after bounding μ_b by one.
This covers the upper endpoint 30 in either neighboring band.

## Reproduction

Run python3 -B verify_bands.py and python3 -B verify_bands.py
--python. They use the existing STARTUP integral implementations,
disable all beta shortcuts, insert each length floor and test
the applicable pairs separately. A box is rejected if either
available inequality is impossible. Length subdivisions in
band order are 83 97 91 139 57 83 59 47 45. The C++ integral
counts are 10133 9877 72829 3995 4561 7467 17199 21987 28477.
The Python run matched all nine box counts and cell counts.
Its maximum scaled sum was 2419636640193.
