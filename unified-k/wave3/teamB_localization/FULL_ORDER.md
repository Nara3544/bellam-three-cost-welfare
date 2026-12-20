# Full activation forces ordered positive profits

For an attaining seller as in TERMINAL_GLOBAL, k≥8, assume
n(θ₁(1))>0. Then

    x=Y₁≥Y₂≥...≥Y_m>17x/20.

In particular all high cutoffs are the adjacent affine cutoffs,
and the raw recursion agrees with the envelope on [1−x,U_m],
where U_m=1−P_{m−1}Y_m=c_{m−1} by the terminal tie.
Equality of all profits remains a separate question.

## 1. Bound the final decline before ruling out holes

Use TOP_CONTACT §§1–4 and TOP_FLOOR. If there is no strict
suffix-record split, TOP_CONTACT suffices. Otherwise write
g=1−Y_m/x, p=t/x for the gain before the last strict split,
and p₀=.03(1+r). In FIRST_GLOBAL units

    p₀ < p < .17(1+r),   a=Σ a_i Y_i/x,   C=(1+r)/q.

The first plateau contributes at least p₀. The prefix through
the last split consumes at least p hazards in sum. All remaining
profits are at most Y_m. Suppose g≥ε=3/20. Then
a≤A−ε(A−p)₊. Write D=r+p+ε and ν=1−δ/(KD).
TAIL_MOTION (1), divided by xK, implies

    g ≤ 1−D(H+C/a)/K−(1−p−ε)ν.                            (1)

Indeed the exact left side of its test before replacing the
decline is (r+p+g)(H+n̄)+(1−p−g)n₀ in units x. Decreasing g
to ε here only decreases it since n̄≥n₀. Now 1−p−ε≥0 by
r<4. High equality gives n̄≥C/a by monotonicity, and the
cutoff equation gives n₀≥K−δ/D.

The root rectangles of TERMINAL_GLOBAL give

    H ≥ log(1+p₀/r)+log(1+(a−p₀)/(r+p₀+g)).                (2)

At cumulative normalized gain z each block denominator in qx
units is at most r+z+g, and at most r+z on the top plateau.
Split the rectangle crossing p₀ and integrate these decreasing
minorants of the weight per unit gain.

Run clang++ -O3 -std=c++17 -ffp-contract=off verify_decline.cpp
-o /tmp/decline && /tmp/decline. PASS 10255577 including internal
boxes, identical with nextafter replacing lo and hi toward
negative and positive infinity (logR padding retained).
The outer tests through the chord are FIRST_GLOBAL as extended
in TOP_FLOOR. Four passes use the TOP_FLOOR lower δ, C=1+r+a+δ,
K≥(C+δH)/G_upper and a≥C/(κ+1). Split the p interval into
eight parts. The upper a also uses a=C−1−r−δ. Apply TOP_FLOOR
(2) at this larger p when Dp≤r(1−p), a stronger guard than needed.
The lower ν uses activation and the divided upper δ/K from
GAP_CONTACT. Five passes alternate (1) and (2), beginning with
g≤1 and the box lower H. No convergence is presumed. Every
slice contradicts a bound. Thus g<3/20.

## 2. Slopes for an ordered completion

To repair the first nonsingleton block as in TOP_CONTACT §5,
write y for its profit in Y units and η=1−y/x. Complete every
later rank with profit y as well. Use the actual repaired mean,
which dominates the completed mean. For the original ordered
seller after exclusion, take y=Y_m with no change in costs.
In either use, all ranks strictly above the terminal profit
level have normalized gain at most .17(1+r) in total by
SPLIT_JOINT. Indeed the block algorithm ends each block at
the first maximum of its remaining suffix. Before the first
nonsingleton block every rank is therefore a suffix maximum.
In particular if that block starts after the last strict drop,
all intervening ranks tie Y_m. Any earlier rank strictly below
its suffix maximum would itself have begun a nonsingleton
block. The completion is thus ordered. Only the ranks strictly
above y need to be charged to the prefix before the last drop.
The ranks already tied at y have the same deficit η as the
completed tail. If η=0 use
UNIFORM directly. Otherwise 0<η≤3/20 by §1.

Use the notation B,t,u,h,C,R of UNIFORM (C now denotes its
exponential lower bound minus one). The total hazard A exceeds
.26 since exp(A)≤κ(A+A²/4) by FIRST_GLOBAL on the original
seller, impossible for A≤.26 since
1+A+A²/2−κ(A+A²/4) is decreasing there and equals
.033905 at .26. Hence B>.26.
For η in [l,e], set J=.17/(1−e). The hazards preceding the
terminal level sum to at most J(1+r), since each such gain
per hazard is at least 1−e. Therefore

    δ ≥ (1+r)C−B+l[B−J(1+r)].

Indeed the normalized gain sum is at most
(1−l)A+lJ(1+r)≤(1−l)B+lJ(1+r). Consequently both r and
δ/κ are at least B² times

    max(R, [(C−B)/B²+l(B−J)/B²]/[κ−C+lJ]).

For δ/κ this follows by evaluating the increasing affine
mean bound at the resulting lower r (C>lJ).

Two improvements to UNIFORM's ordered strip test suffice.

* Keep the weights a_j[1−(1−e)P_m/P_j]. They dominate the
  normalized positive gaps. Their sum is A−(1−e)(1−P_m)
  by telescoping, at most B−(1−e)(1−exp(−B)) since
  P_m≤exp(−A) and the resulting function increases. Thus
  the factor 1−t²+2e/B in UNIFORM can also be capped at
  2e/B+(1−e)(1−B/3+B²/12) by Taylor's theorem.
* Retain the covariance pair (0,j) for each negative derivative
  term as in PREFIX_INTEGRAL. At endpoint i put H_j=P_{i−1}/P_j,
  a=a_j, h=P_m/P_j, V=E(t_j)/(qx). This pair contributes
  a H_j(c_j/x)n(t_j) in normalized units. Here c_j/x≥r+a
  and n(t_j)≥K(V−r)/V≥Ka h(1−e)/V. The negative term before
  division by δ is at most
  (r+B+e)a² H_j(1−h+e)K/V by (14). Hence the positive
  part of the net debit is bounded by the original UNIFORM
  upper estimate times (1−f)₊, where

      f=(r/B+t)h(1−e)/[(1−h+e)(1+r/B+e/B)].

  This works even if UNIFORM's refined derivative estimate is
  smaller than K/V, since the pair covers at least f times
  the actual debit. Maximize the remaining factor per unit
  weight only after this subtraction.

Run python3 -B verify_wide.py. The rational subdivisions for
[0,.10], [.10,.125], [.125,.15] visit 3007, 2283, 5085 boxes.
The lower ratio update using B−J is skipped unless its lower
endpoint is positive. For f use lower r/B,t,h and upper e/B
(the quotient increases in r/B). The Taylor cap decreases
for B≤9/5. Remaining interval directions are UNIFORM's.
This proves positive slopes by the same segment induction.

## 3. Finish the comparison

If a first nonsingleton block exists, apply TOP_CONTACT §§2–5
with these slopes. The repaired prefix through the block agrees
with the completion, including the denominators and arguments
needed for the slope induction. The later actual costs matter
there only through the mean. The strict original low moment
is unchanged because the original buyer is fixed. Thus the
strict high credit dominates all low debits, a contradiction.
Every block is a singleton. Applying §2 once more to the original
seller gives the asserted raw agreement.


## Review clarification

The .27 cutoff of the initial version was invalid. The .26
cutoff and counts above supersede it. FIRST_PROOF C10 is
not a dependency.

For the transfer, let r* be the last index of the repaired
block. For v≤c_{r*}, ranks beyond r* have no positive gain.
They cannot affect E(v), feasible positive bids, or arguments
of children. Induction on the cost cells therefore identifies
the prefix with the completed recursion using the repaired
mean. At larger low buyer values only the block cutoffs
are differentiated in TOP_CONTACT §3. For each moved cost,
the varying argument t lies between its repaired cutoff
and its original cost, hence never exceeds c_{r*}. Earlier
positive ranks have Y_j≤x, so the jump payment uses
(1−t)(1/P_j−1)≤Y_j(1−P_j)≤t−s. With l=1−P_previous y,
the high increments telescope from l, and the low charge
uses the same factor qy by the repaired spacings. The
moment Σ w(v−s)/(1−v) concerns the original buyer throughout,
so it remains strictly below one. The comparison remains
strict since the repaired cells have positive increments.

### Endpoint needed by the block repair and active reduction

TERMINAL_GLOBAL gives Y_{m−1}=Y_m before the repair. A
nonsingleton block [p,r] cannot end at m, since the first
maximizer would occur at m−1 or earlier. Thus r≤m−1. The ordered
completion keeps the repaired end cost c_r and fixes profit
y from rank r through m. Its last cutoff is therefore its
penultimate cost and is at least c_r. The slope induction with
the repaired mean only needs to reach c_r for TOP_CONTACT's
debit. The unchanged higher original costs affect this induction
only through that mean, as above.

After ordering, the whole high-score tree uses the interval
[1−x,U_m] below its root: every first cutoff is at most U_m
and subsequent cutoffs decrease along edges. Thus raw agreement
through U_m gives the high-score equality. The ORDER_ROWS child
slopes are taken on this prefix. A zero-gap term at U_m has
zero gain, and the structural zero gap stays zero in the hazard
motion, so no slope beyond U_m is needed there.
The comparison for perturbed ordered sellers is one-sided:
the canonical high score dominates the raw high score because
the canonical running maximum includes evaluation at the actual
cutoff at each edge. Hence at fixed attained odds the raw score
is bounded by one after variation and equals one at the base
seller. These arguments require slopes only on the stated
interval at the base seller.
