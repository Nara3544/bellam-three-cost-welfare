# Eight-cost lower bound experiment

Target: prove a universal lower bound for independent buyers and at most
eight seller costs, with explicit treatment of adverse ties. A sufficient
milestone is 819612/1000000. The strict upper bound
819612280863820576/10^18 is for a single witness. The milestone would
leave a gap below 0.000028087 percentage points and would not imply H4.

## Baseline

Run from seven-cost using Python 3.12, assertions enabled:

    python3 -B verify_sources.py
    python3 -B upper.py
    python3 -B audit_upper.py

Replayed 55 hashes, 33 values, 35 cuts and 70 probes. The audit prints
0.822245276868055691... for the witness. The seven-cost theorem encloses
the optimum near 0.822245276868055537... . This is a smoke test only.

## Debate and acceptance

A1 global diagonal and A2 local curvature must specify the common domain.
B2 challenges their thresholds and C3's treatment of ties. B1 challenges
C1 (two inactive) and C2 (one inactive). Give objections by file and
equation and answer with a proof, a reproducible test or an explicit gap.
Record whether each exclusion requires attainment or stationarity.
Counterexamples to projection are not counterexamples to H4. No numerical
minimum can serve as a rigorous lower endpoint.

Budget in agent-hours: 20 for reproduction and transfer maps, 60 for
three research groups and 20 reserved for independent review. Initial
seven assignments request at most two hours each, not a usage report.
Independent review follows the actual proofs, checking denominators,
outward rounding, seams, missing boxes and the adverse tie convention.

The additional seven-cost global family test
`uv run --offline --with numpy --python 3.12 python -B verify_diagonal_lower.py`
in seven-cost passed with 64633 polynomial terms, tensor dimensions
(9,8,7,6,5,4,8), 1036 leaves and depth 47 for odds 4.620.

Run `python3 -B a2_hessian.py` here for the eight-cost local test.
The displayed endpoints differ by 3/2^18 per coordinate. The center
gradient and Hessian checks constrain only this box. No conclusion
about sellers outside the box follows from strong convexity there.

## High-test coverage at eight costs

The seven-cost guarantee rules out failure on the prefix up to the
largest seller cost. The canonical test reduces any remaining strict
failure to a high buyer value, scaled to 1. Count the positive seller
ranks with zero canonical score at their high cutoffs. By nesting,
these ranks form an initial segment of the indices.

| Number of inactive positive ranks | Coverage at odds K≤4.54362 |
| --- | --- |
| 7 | The high score is zero |
| 3–6 | Four full-cube certificates and the map in MAP_R5 §11 |
| 2 | The three combined five-live computations and the same map |
| 1 | Excluded at a minimizing pair by the wave3 weak-record results assembled in ONE_INACTIVE |
| 0 | Remaining branch includes bypasses and the ordered domain |

The [map and coverage proof](MAP_R5.md) applies at each high buyer
value, without an assumption of global attainment. The four smaller
arithmetic checks replayed with 8, 34, 608 and 7560 leaves. The
five-live records cover the whole cube, and the combined fresh
arithmetic replay is specified separately in MAP_R5 §10.

For the one-inactive row, existence and high equality at a minimizing
pair follow from [ADJACENT §§1–2](../../continuous/ADJACENT.md).
[ATTAINMENT.md](ATTAINMENT.md) gives the corresponding
finite-counterexample proof, including a uniform positive benchmark.
If the milestone fails, these reductions give a fully active
minimizing pair at odds below 204903/45097, subject to the
one-inactive dependencies in [ONE_INACTIVE.md](ONE_INACTIVE.md).

The [two-low-cost comparison](PAIR_TRANSFER.md) gives a second route
for the two-inactive case under its attaining-seller hypotheses. It
uses the seven-cost cone for Q≥3/4 and the wave3 interval checks for
the complementary range. The direct five-live cube proof above
covers all admissible Q through the physical map.

## Exact limitation of the forced majorant

Run `python3 -B forced_limit.py`. Round each A2 center coordinate to
four decimal places. At that rational point, compute
R(K) = 1 − q Σ W_i h(U_i) by the recurrence in
../../seven-cost/DIAGONAL-LOWER.md. A and L start constant and every
update is affine in K with K-independent denominators. Thus R is affine.
It is positive at 0 and negative at 227/50, and its only zero lies in
(4.538525597, 4.538525598). All D_i are positive. Consequently no
subdivision depth can certify nonnegativity of this cleared polynomial
on the whole cube at 4.54 or at the milestone odds 819612/180388.
The actual tree ratio at this same point exceeds 819612/1000000.
This resolves the depth-limit ambiguity in A1 §4 for 4.54. It places
no upper limit on what a tighter comparison could prove.

## Global bound within the diagonal family

Run `python3 -B a1_diagonal_lower.py 907 200 80` with NumPy.
The full cube passed with 1328 leaves and maximum depth 48.
The odds floor 907/200 gives welfare at least 907/1107 within this
family. AUDIT_A1.md reviewed the earlier 453/100 case. A fresh replay with NumPy reproduced the 1328 leaves and depth 48.

## Direct tree certificate at the milestone

Run `python3 -B direct_box.py`. On the closed box of radius 1/3000
in each coordinate about A2's rational CENTER, the actual diagonal
tree satisfies 180388 B − 819612 L > 183/1000. Here SG is L in
A2's tree recurrence. Dividing by the positive 1000000(B+L) proves
welfare above 819612/1000000. This uses the centered Hessian estimate
of SLACK §8 on the residual directly. The center Hessian passes the
congruence test and the dyadic intervals enclose the Hessian change
on every segment in the box. The printed floor is in trillionths
of the scaled residual, not welfare. No exterior claim follows.

## Orthant check for a larger box

Run `python3 -B curvature.py`. For r=1/1200 around the same CENTER
the direct tree residual stays strictly positive. This check uses
the full Hessian enclosure from direct_box, without splitting off
the forced expression as in INNER.md.

Work in units of 1/SCALE. For each displacement d with |d_i|≤r,
choose the symmetric matrix M from the upper triangle of the interval
Hessian, using lower endpoints for d_i d_j ≥ 0 and upper endpoints
otherwise. Zero components can take either sign. Then along the
segment dᵀH d ≥ dᵀM d term by term. Simultaneous sign reversal leaves
M invariant, so the 128 sign patterns exhaust the possibilities.
Let b be the center value lower endpoint minus r times the sum of
absolute gradient bounds. Put h=floor(9b/(40r²)) > 0.
Every M+hI is positive definite by Sylvester's criterion, with
leading determinants computed by exact Bareiss elimination.
Taylor's inequality gives residual ≥ (b−4hr²)/SCALE > 0 since
‖d‖² ≤ 8r². The result covers this closed box only.

After AUDIT_CURVATURE the replay checks B+SG positivity, interval
Hessian symmetry and the actual count of successful orthants.
The smaller shift leaves a certified scaled residual of at least
45019931503/10¹² at radius 1/1200. This is a residual, not a
welfare increment. The same test was inconclusive at 1/1100 and
1/1050. The audit concerns the earlier shift.

## Full activation and the last strict split

The attaining reduction supplies the hypotheses at the start of
wave3's [ACTIVE_REDUCTION](../wave3/teamB_localization/ACTIVE_REDUCTION.md),
once the inactive cases are excluded. Its computation reports
coverage of all 30 first-drop slices. The derivations and interval
implementation of the active reduction still require review.

For the gain cap in
[FULL_ORDER §2](../wave3/teamB_localization/FULL_ORDER.md), write
Z_i=max_{h≥i} Y_h. A strict split at j is exactly Z_{j−1}>Z_j,
since Z_{j−1}=max(Y_{j−1},Z_j). If j_* is the last such j, then
Z_i=Y_m for every i≥j_*, including j_* itself. If p is the start
of the first nonsingleton block, each i<p was a singleton and
satisfies Y_i=Z_i. The completed seller has profits y=Z_p≥Y_m
at every rank i≥p. Thus an index with completed profit above y
has i<p and i<j_*. The completed prefix is weakly decreasing
and ends at height at least y. Its gain above y uses only ranks
strictly before j_*, exactly the range of the SPLIT_JOINT cap.
When there is no strict split, every suffix maximum equals Y_m
and the set of ranks to charge is empty. This argument includes
ties across consecutive singleton blocks.

The current verify_wide.py replays give 3007, 2283 and 5085
boxes for gap caps 1/10, 1/8 and 3/20, respectively.

The [independent audit](AUDIT_ACTIVATION_ORDER_EIGHT.md) reproduces
the split accounting and the debit transfer through the repaired
block's end cost. It identified excess scope in the claimed
raw/envelope agreement. The certified interval ends at the last
high cutoff, which is the penultimate cost by the terminal tie.
The block repair and the raw high-score tree fit in that interval.
FULL_ORDER and ACTIVE_REDUCTION now use that endpoint.

If the dependencies of ACTIVE_REDUCTION and ONE_INACTIVE are
accepted along with the multiple-inactive certificates, the
attaining seller at eight costs has equal positive profits and
γ₈ equals the diagonal infimum. Under that chain, the diagonal
floor already gives γ₈≥907/1107. Reaching the stated milestone
by the same route requires a stronger diagonal certificate, or
a certificate restricted to the possible attaining diagonals.

## Exterior pilot at the milestone

The [diagonal bridge pilot](DIAG_BRIDGE.md) gives a direct
orthant certificate at radius 1/1173. The
[pattern-specific shift check](diag_bridge_orthant_load.py)
extends it to radius 1/1160. Its coordinate-axis forced
residual crossings do not bound the full eight-dimensional
negative region. An exact mixed-direction point has radius
greater than .02, negative forced residual and positive
two-generation corrected residual. The corrected residual's
point scan is a diagnostic for a future global proof. The
exterior of the certified centered box remains open at the
milestone odds.

The [reduced one-generation polynomial](DIAG_LOW_DEGREE.md) has
about 37.8 million tensor entries after denominator cancellation.
At the milestone its margin is negative at CENTER. The
[two-generation moment bound](DIAG_CUT2_MOMENTS.md) avoids new cutoff
denominators and retains the full correction at its reference point.
It certifies one additional box of radius 1/750 about the rational
mixed-direction probe.
The [candidate search](DIAG_MARGIN_SEARCH.md) replayed 115 rational
points with positive corrected and true residuals. These tests leave
the global sign of the two-generation bound open.

## Latest exact checks

The fresh combined five-live replay reached
`PASS r=5 arithmetic replay`. It recomputed the initial batch
of 599 root controls, the remaining 238 controls and the 14
half-interval controls of the exceptional suffix. The index
check reported 595 usable controls from the initial batch
and no missing controls in the union. This verifies the
arithmetic of the multiple-inactive exclusion.

The [axis-wise Bernstein converter](BERNSTEIN_AXIS.md) avoids
the global binomial product guard and certifies several
low-dimensional tangent restrictions. The
[stationary domain check](DIAG_STATIONARY.md) and its finite
hazard refinement give A∈[647/2048,959/1024],
31/2000<r<2/5 and a_i<37/100 for a hypothetical minimizing
diagonal below the milestone. Neither check covers the
remaining eight-dimensional candidate domain.

The [centered polynomial certificate](DIAG_TAYLOR_DAG.md) proves
the milestone for the full eight-coordinate box of radius 1/550
around rounded CENTER. It bounds the higher-order remainder
directly in the polynomial graph and verifies a separate
quadratic lower bound for each orthant.

The [flow refinement](DIAG_STATIONARY.md#10-scalar-restrictions-using-the-tree-flow)
now reduces the candidate domain to A∈[177/512,403/512],
19/1000<r≤15/64 and a_i<3/10. It uses the root weights and the
additional gain on deeper branches separately.

[Zero-hazard face transport](DIAG_NEAR_FACE.md#9-uniform-transport-bound-using-strict-activation)
also shows that every hazard of a hypothetical minimizing diagonal
below the milestone is above `3/50000`. Deleting a zero hazard
identifies the seven-cost tree, and the derivative of the eight-cost
tree controls the loss of its certified margin.

The [sparse Bernstein pilot](TANGENT_STREAM.md) independently
reproduces exact coefficient identities for small slices and
rechecks the local guard inequalities. Its direct products
remain too costly for the full eight-coordinate coefficient set.

## Two hazard boxes valid at every scale

For every x in (0,1), diagonal welfare exceeds 204903/250000
when the seven hazards lie in either of these closed sup-norm boxes.

* Radius 1/2000 about the rounded center of DIAG_TAYLOR_DAG.
* Radius 1/10000 about the mixed probe of DIAG_CUT2_MOMENTS.

Use the respective existing eight-coordinate certificates with widths
1/550 and 1/750. The first uses s=1−x, so its x radius is identical.
For each smaller hazard box, [the endpoint check](diag_scale_extension.py)
evaluates X=G²K′ from [the radial bracket](DIAG_RADIAL_BRACKET.md)
at both x endpoints of the original certificate. The larger x gives
negative X at smaller r=(1−x)/x. The smaller x gives positive X at
larger r. By [TRUE-RADIAL §4](../../continuous/rate/TRUE-RADIAL.md)
the global minimum for these fixed hazards lies between the endpoints.
The original certificate thus bounds that minimum, and hence every
interior scale. No interpolation between the two hazard boxes is used.

Replay from eight-lab with assertions enabled.

    python3 -B diag_taylor_dag.py --order 5 1/550
    python3 -B diag_cut2_moments.py
    python3 -B diag_scale_extension.py

## A continuous neighborhood joining the two probes

The [moving Taylor boxes](DIAG_TAYLOR_COVER.md) also give a uniform
closed tube of sup-norm radius 1/10000 around the entire segment
between the two eight-coordinate centers in (a,s), where s=1−x.
Run B starts at t=35309281/469071900. Up to that point the distance
from the segment to the boundary of the centered radius-1/550 box
is at least 426429/2000000000 > 1/10000. From there the five closed
boxes of run B cover every parameter through 1 with at least the
required thickness. This joins the neighborhoods at the interpolated
scale. The all-scale argument above applies at the endpoint hazard boxes.

Run `python3 -B diag_taylor_cover_verify.py` after the centered
order-five certificate to check the moving boxes and the join.

For a separate check run `python3 -B audit_tube_scale_check.py`.
It independently computes the quadratic sign tests and interval joins,
checks the polynomial identity at two off-center points per box and
replays the radial signs. It shares the Taylor expansion and relies on
the original centered and mixed box certificates and TRUE-RADIAL.
The [audit](AUDIT_TUBE_SCALE.md) describes the pre-repair snapshot.
The main verifier now requires both recorded runs, exact adjacency,
positive interval lengths and the specified thickness in every box.

## All scales along the seven-hazard segment

The [radial tube certificate](RADIAL_TUBE.md) gives welfare strictly
above 0.819612 for every x in (0,1) when the seven hazards lie within
sup-norm distance 1/100000 of the segment joining the two hazard
vectors above. Each of ten closed parameter intervals has its own
scale bracket. The radial signs place the minimizing scale inside
the corresponding Taylor box. Run `python3 -B radial_tube_verify.py`
to recompute the ten bounds. The earlier 1/10000 tube constrains the
eighth coordinate too.

## Adjacent hazards

[Equal-pair counterexamples](EQUAL_ADJACENT.md) rule out extending
the proposed derivative signs to arbitrary hazards. The seven-hazard
example has sum 6.3 and violates both the individual cap and sum
bound in DIAG_STATIONARY §10. The sign question on the restricted
domain remains open. Run `python3 -B equal_adjacent_replay.py`.
[The first-pair exchange](SWAP_ORDER.md#9-strict-gain-improvement-for-the-first-pair)
proves a strict gain improvement for that pair alone.

[First-pair ordering](FIRST_PAIR_WEIGHT.md#10-aggregate-proof-via-the-outgoing-flow)
now proves that the first hazard is strictly smaller than the second
at any hypothetical sub-milestone minimizing diagonal. The proof uses
outgoing flow cancellation and a four-variable polynomial certificate.
