# Reusing the projected mass in the capped error

Use LOCAL_DENOMINATOR on the bands from 24 to 30. Write e for
the odds allowance and Δ for the projection decrement. The error
subtracts (factor−price) min(e,Δ) with a nonnegative coefficient.
Only a lower bound on min(e,Δ) is needed.

For Δ≤e use PROJECTED_MASS with D=e, without its limit test.
Set X to the rounded lower mass and t to the nonnegative log
floor there. If the tail pieces have length v_i and constant
profit P_i, put a_i=v_i/P_i. On each piece the integral T_i
is at least a_i²/2+a_i³/3 by the LIVE_GAP pointwise estimate
using P_i in place of p. Since Σa_i≥t, Jensen with m=N−2
gives pT≥p t²/(2m) (1+2t/(3m)). By SHORTER_FLOOR and
PREFIX_MEAN, x=max(.133,box_x) is a certified initial length.
On this initial piece g(1+s)≥s, hence
I≥x²/(2p) (1+2x/(3p)) by the same two-term bound. Thus

    Δ ≥ X [r+(1+1/p)(x²/(2p)(1+2x/(3p))
                           +p t²/(2m)(1+2t/(3m)))] = B.

For Δ>e the bound min(e,Δ)≥min(e,B) is automatic. Take
the maximum with the older floor before clipping. The estimate
enters only the LOCAL_DENOMINATOR error term. In particular
it is independent of the choice of D in the main integral.

clipped_gap.py uses lower p in the tail coefficient, upper P
in the initial denominator and the multiplier, and the same four
atanh terms and rounding directions as PROJECTED_MASS.
