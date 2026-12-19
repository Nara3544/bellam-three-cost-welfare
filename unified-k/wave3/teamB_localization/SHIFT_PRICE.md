# Full activation from 601 costs

Assume the unrestricted result and the same attaining-pair
hypotheses as WIDER_PRICE. By that result only 601≤k≤900
needs proof. Use k' for the scalar of BRIDGE and k for cost
count. CHORD_WITNESS at m=600 gives excess ≥4812777/10^12
at lower unrestricted odds plus .006. Hence 0≤δ=K−A≤.006,
K≤4.044. Repeat WIDER_PRICE's S54 and PROJECTED construction
at 1011/250 (18·4.044³<1200), increasing the errors in the
rows ending at 29,30,32 to .033,.016,.005 respectively.
The least margins are 35074299301 and 118024515 in trillionths.

## A lower bound on the shifted density

For 24≤S≤30 put g=G(1)≤11 by FINITE_GAP, p=S−1−g≥12.
In WIDER_PRICE notation Y(1)=p X(1), X≤X(1) and P≤p.
Thus f(1+t)=Y(1+t)/(P(1+t)X(1))≥1−t/p for 0≤t≤g.
When Δ<δ the omitted segment up to b costs at most
11·.006/4=.0165. Integrate (g−t)(1−t/p)/(1+t)² on
[0,g] to bound the WIDER_PRICE shift coefficient above by

    [1+log(1+g)+((g+2)log(1+g)−2g)/p+.0165]/4 < 1.10.

The correction numerator is the integral of t(g−t)/(1+t)²,
nonnegative and increasing. Use log 12<2.5.

Choose the raised base price μ of WIDER_PRICE throughout
[24,30]. For Δ≥δ its proof gives error ≤(30/16+.69)δ≤.0154.
For Δ<δ we are free to add μΔ on both sides of the shifted
bound, paying at most .69Δ in the error. By MOMENT_PRICE
with 900 in place of 2400, Δ≥(1+1/4.05)r+d, where
d=(1+1/4.05)(.135²+5.5²/900)/48. Thus the error is at most

    (30/16)·.006+1.10(.006−Δ)+.69Δ ≤ .0173−.5r.

Use the maximum of these two errors. Below 24 retain the old
price and pay .025 by (24/16)·.006+3(.006−e)+.65e,
e=(1+1/4.05)·.185²/48. For r≥.0042 both d and e suffice
to force Δ≥δ and .0154 works. The length and mass tests
are repeated with enlarged cap, including STEP_LENGTH with
(U,u,v)=(32,.195,.120),(36,.165,.105),(29,.235,.140).

## Keep the tail term in BRIDGE (9)

In the exponential ratio Y_original(1)/Y_projected(1),
the integral after d_level=1+L adds at least J²/(2kp²)
by FINITE_GAP. Using exp(v)≥1+v on the entire exponent,
this adds at least exp(k') (1+1/q) J²/(2kp) to the
lower bound (9). Hence in (12) replace just the isolated
r after −μ exp(k') by r+J²/(1800p), for every price.
The error estimate above bounds the right side of (11)
using Δ, whereas this step lower-bounds the left side's μΔ.
Both inequalities hold simultaneously for the same Δ.
The startup integral itself still uses only [1,1+L].
Round J down from max(0,p_lo k'_lo−L_hi) and divide
its rounded-down square by 1800 p_hi.

Run with Python 3.12 and assertions enabled

    python3 -B verify_cap4044.py
    python3 -B verify_shift_price.py
    python3 -B verify_shift_price.py --python

Box counts in increasing band order are
9707 8091 35353 3763 4679 6787 15545 19613 25017.
