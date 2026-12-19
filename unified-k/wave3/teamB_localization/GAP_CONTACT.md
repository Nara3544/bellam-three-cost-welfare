# The first rank after the top plateau must be a contact

Use TOP_FLOOR's hypotheses, notation and bounds (attainment, full
activation, k≥8, first strict drop after b). Write j=b+1, Q=P_b,
D=r+p, y=max_{i≥j}Y_i and U=1−Qy. Then

    Y_j=y, and n has strictly positive left slope at U.

This does not exclude a strict drop. It rules out a hole starting
immediately after the initial plateau, however large the drop.

## The one-sided test

Suppose Y_j<y, or Y_j=y with zero left slope at U. Use the same
maximizing tree for both this test and TOP_FLOOR (1). For clarity
a cutoff ≥U need not force a maximizing argument ≥U if the
envelope is flat. It suffices throughout that every tail argument
be strictly above c_b. Indeed posting U matches or beats every
tail bid for v≤1 whenever a positive tail gain exists. The score
increases immediately right of c_b by the positive derivative jump
there and strict prefix increase. Thus a maximum up to such a
cutoff is strictly above c_b. This also suffices in TOP_FLOOR:
the prefix motion keeps all these finitely many reserves above
the moving c_b and all comparisons there are unchanged.

Increase Y_j alone at unit speed. The mean falls at speed q a_j.
At each fixed parent v>c_j, the j cutoff is obtained by matching
the largest tail bid profit with acceptance F_b below c_j.
It is in [U,c_j), and moves left at speed at most Q, since only
the bid c_j gains profit, at speed q. At the high parent the
cutoff is fixed in the strict bypass case. In the other case
the high score loss is o(step) by hypothesis.

Earlier cutoffs are unchanged by the strict profit gap, since
c_b dominates all tail bids whenever missing an earlier rank is
possible. A later edge can keep its maximizing argument. At a
fixed reserve below c_j the only new competitor is the cheaper
bid covering j, which misses the later rank. At or above c_j the
acceptance function on feasible prices is unchanged. At v=c_j
one may ignore the new positive gain in the numerator while
retaining its denominator contribution only if that contribution
is counted. Instead use the new j child at its cutoff tending to
c_j, so its limiting bracket K−n(v)+n(c_j) is positive.
All moving j children remain strictly below c_j and use only
prefix recursion. If an argument is strictly below its cutoff
keep it fixed. Otherwise use the envelope at the new cutoff.

Put ν=1−δ/(KD)>0. Throughout [c_b,c_j] we have n≥Kν by the
prefix equation at c_b. The left slope cost in units xQ is at most

    K S,     S=(1−(1−p)₊ν)/D.

Indeed on this gap the raw equation uses only earlier children,
with nonincreasing arguments. Where it sets the envelope,
differentiation as in DIAGONAL_TELESCOPING (14) yields
xQ n' ≤ (K−Q n)/(E/(qx)), with E/(qx)≥D and Q≥1−p.
On flat parts the derivative is zero. This also bounds finite
decrements by integration (the running maximum of the smooth
gap formula is absolutely continuous). The one-sided slope exists
by piecewise rationality. For a mean change use the original
maximizing subtree at fixed or moving argument, whose prefix
children are at their affine cutoffs. At a moving argument the
mean contribution converges to that of the original subtree
by continuity of these weights. Thus the same H is used below.

Let V be the weight of nonroot parents v>c_j and put
L=Σ_{such parents} w(v−c_j)/(xP_j). Unfold the one-sided
variation as in TOP_FLOOR, dividing by q a_j K. The mean
contributes H/K, the root contributes at least ν, and each
included low parent contributes at least
ν−1/K−S(v−c_j)/(xP_j), using n(v)≤K+1. Since the high
sum cannot increase,

    H/K+ν+(ν−1/K)V ≤ S L.                               (1)

Here P_j=Q(1−a_j) accounts for the cutoff velocity Q.

## The common moment

The excluded root children through b weigh at least log(D/r)
by left rectangles. Write W=H−log(D/r), so V≤W. For v>c_j,

    (v−c_j)/(xP_j) ≤ (v−c_b)/(1−c_b) ≤ (v−s)/x,

using Y_j≤x and s=1−x. Consequently L≤A−rH by flow.
Also L≤CV where

    C=1−(1+H)(1+r)exp(p)/(K+1+H),

since v≤T, (1+H)T≤K(1−T) by ../../../continuous/RATE §1
and Q≤exp(−p). Here C>0 since T≥c_j>c_b.
Hence with m=H/K+ν−(1/K−ν)₊W and B=[S−(ν−1/K)₊/C]₊,
we need m≤BL.

For every i≤b the multiplier (v−c_i)/(1−c_i) in TOP_FLOOR
is at least (v−c_b)/(1−c_b) on these same parents.
Thus when Dp≤r(1−p), TOP_FLOOR (2) divided by K holds
with L replacing (a−DH)₊. The checker uses L≥m/B when
m,B>0. This use of the same moment avoids optimizing unrelated
bounds for the two motions.

## Replay

Run clang++ -O3 -std=c++17 -ffp-contract=off verify_gap.cpp
-o /tmp/gap && /tmp/gap. The four-dimensional outer test is
FIRST_GLOBAL through its chord test. Split the possible p range
from max(u_lower,.03(1+r_lower)) to .17(1+r) into sixteen
intervals (outward operations, using TOP_FLOOR). For δ/K use
FIRST_GLOBAL (3) as in TOP_FLOOR for the lower bound dn.
For the upper bound used in nn≤ν divide the dh estimate from
(3) by K before replacing K by κ. Substitution of the upper
e is valid since δ/(KR)<1. The code uses upper W, C, B and
lower m, ν. Each slice must contradict a necessary condition.

Observed PASS 11382787, including internal boxes. Replacing lo
and hi by nextafter toward negative and positive infinity
respectively gives the same count (logR padding retained).
