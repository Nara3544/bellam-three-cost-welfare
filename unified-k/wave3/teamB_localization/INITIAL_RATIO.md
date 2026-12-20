# Retaining the initial profit ratio

Use BRIDGE §5 and WINDOW notation. Let x₀≤c₁/h−1 be the
validated box lower bound from TANGENT_PRICE. On a cell
with upper s endpoint b<x₀, every first-level occurrence
has level u≥1+x₀. Throughout 0≤a<x₀ the unprojected
profit P₀(1+a)=q−a and the projected profit is p. In
particular q≤p, g(1+a)≥a. By BRIDGE (1), for z=1+s,

    ∫_z^u (1/P₀−1/P) ≥ ∫_s^x₀ a/p² da
                      ≥ t=(x₀²−b²)/(2p_hi²).

The true posting profit P₀(z)(1−Y(u)/Y(z)) therefore exceeds
or equals

    P₀(z) K(z,u) + P₀(z)(1−K(z,u)) t/(1+t)

by exp(t)≥1+t. Actual profit is at least posting profit,
and seller surplus is at least z. Thus in addition to
WINDOW's bound on g Z(s) we may subtract

    V = (q_lo−b)₊ (W−B₀)₊ t/(1+t)

from the aggregate low deficit, since 1−K(z,u)≥1−K(1,u).
Here B₀ bounds Z(0) and W bounds first-level mass from
below. The first WINDOW subtraction bounds the projected
kernel, while the present one compares the actual ratio
to the projected ratio at z.

For a fixed cell g≤d+b, with d an upper bound on p−q.
When d+b>0 reduce WINDOW's slope by V/(d+b). This is
conservative since g is nonnegative. If the reduced slope
is negative, zero is already a valid upper bound on the
low term after subtracting the price. Otherwise the usual
STARTUP cell normalization applies. The separate BRIDGE (7)
cell bound is unchanged. The checker stores spare before
either slope subtraction and rounds both savings down.

## Trial for 182 to 190 costs

Use QUARTER_PROJECTED with κ=4.058, δ≤.020, n=190, m=181.
Use .086 and .074 for the floors ending at 42 and 48.
The floor ending at 54 remains .067. The two shift allowances
are .055 and .0501. Below 24 use .085 below 20 and .0522
above, reduced to .0514 at r_lo≥.0157. The optional errors
through 36 are .05633, .06378, .04975, .04074, .03114 then
zero. Minimum PROJECTED margin 2046888 trillionths, chord
excess 22041217 trillionths.

    python3 -B verify_182.py
    python3 -B verify_182.py --python

C++ box counts in band order are

    5809 9817 1061389 387393 301981 62959 12603 15215 18247

The Python replay matched all nine C++ box, cell and depth
triples (1875413 boxes, 59894326 cells). The legacy linear
assertion uses .059, and B=5.058 is the cap plus one.
