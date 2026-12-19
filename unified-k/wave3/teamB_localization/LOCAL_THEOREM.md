# Local high-score theorem for every finite k ≥ 8

Status: computer-assisted proof. See HYBRID_REVIEW, HYBRID_BOX_REVIEW
and the response at the end of HYBRID_BOX for the audit of the
intermediate switch bounds. No claim of global H4.

Fix k≥8 and K=K_D^(k). Around the compact set of all minimizing
diagonal sellers there is an open neighborhood in the normalized
seller parameters in which the canonical high score S is ≤1.
Equality in that neighborhood occurs exactly at minimizing diagonals.
This holds for ordered and unordered perturbations. The size of
the neighborhood may depend on k.

**Proof chain.** FAMILY-INTERIOR in continuous/rate gives attainment,
compactness and strict activation, and the k=8 witness plus strict
decrease give K≤91/20. Use UNIFORM and ENDPOINT to establish strict
increase of the raw score function of buyer value on the low prefix,
and its equality to the envelope there. On the diagonal telescoping
gives S_raw≤1, with equality at every minimizer. Thus all hazard
derivatives vanish there, and scale stationarity gives Σ aᵢJᵢ=0.

For each proper prefix, apply HYBRID with the strengthened tests of
PREFIX_INTEGRAL and HAZARD_ROWS. HYBRID_BOX and its standalone checker
cover every feasible box by one of the tests or an incompatibility
with stationarity. Hence no nonnegative proper prefix sum can have
a nonpositive next adjoint. The last nonnegative proper prefix,
if any, contradicts this since the total is zero. Thus all proper
suffix sums are strictly positive. By (7) of PROJECTION_AND_VARIATION
every ordered transverse derivative is positive. FIRST_SIGN and
LAST_SIGN give separate end checks and are not required as sign
inputs to the box run, which uses the first stationarity estimates.

Apply the ordered neighborhood argument in ENDPOINT: every strict
drop gives strictly smaller high score than the diagonal at the
same hazards and initial scale. Equality on the diagonal requires
attaining K by telescoping. For unordered sellers use condition (A)
of LOCAL_BARRIER, now satisfied by strict increase and telescoping.
Every adjacent inversion gives a strict limiting loss at the high
type. Take the union of the resulting open neighborhoods and, by
compactness, a finite subcover of the minimizing set.

This argument leaves open the exclusion of high violations outside
this neighborhood. It makes no assertion about a uniform radius
in k or a uniform lower bound on the margin of a single switch.
