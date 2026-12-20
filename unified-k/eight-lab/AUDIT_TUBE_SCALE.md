# AUDIT_TUBE_SCALE

## Verdict and limits

**Conditional pass; no counterexample found in the recorded order-two boxes,
joins, or radial endpoint signs.** The short independent check reproduced all
nine recorded order-two floors, the exact chain and tube thicknesses, and the
four radial endpoint sign certificates. It also checked 512 hazard corners
and made off-center polynomial-identity and remainder probes.

This is not a standalone proof of the two README results. The all-scale
argument inherits the earlier radius-`1/550` order-five certificate, the
radius-`1/750` cut2-moment certificate, the canonical-tree theorem, and
`TRUE-RADIAL` §4. Those earlier certificates and the full 373-second cover
verifier were **not** replayed for this audit. The moving tube is a certificate
at the milestone odds, not an all-scale certificate along the segment. Nothing
here extends the diagonal-family claim to off-diagonal sellers or to H4.

Sources: [README.md:252-290](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/README.md:252),
[diag_scale_extension.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/diag_scale_extension.py),
[DIAG_TAYLOR_COVER.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/DIAG_TAYLOR_COVER.md),
[diag_taylor_cover_verify.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/diag_taylor_cover_verify.py).
The reproducible checks are in [audit_tube_scale_check.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/audit_tube_scale_check.py).

Run from `eight-lab`:

```sh
python3 -B audit_tube_scale_check.py
```

The observed run took 33.57 seconds, used exact `Fraction` verdicts, and
printed `AUDIT_TUBE_SCALE PASS`. Decimal displays below are diagnostics only;
the comparisons and signs in the script are exact.

## 1. Taylor sign tests

For an order-two expansion on `|u_i|<=1`, write

```
q(u) = c0 + g·u + (1/2)uᵀhu.
```

The extraction in `base_hessian` has the right factors: a diagonal power
coefficient is multiplied by two, while an off-diagonal coefficient is used
once because `q` contains `h_ij u_i u_j` after the two symmetric terms are
combined. The four bounds are sound for the following reasons.

| test | exact bound on `min q` | hypothesis and challenge result |
|---|---|---|
| (a) crude | `c0 − Σ|g_i| − (1/2)Σ_ij|h_ij|` | Valid for every symmetric `h`; `|u_i u_j|<=1`. |
| (b) DD relaxation | `c0 + Σ_i min_(|u_i|<=1)(g_i u_i + d_i u_i²/2)`, `d_i=h_ii−Σ_(j≠i)|h_ij|` | Valid without PD. The pairwise inequality and the ordered-pair sum give the stated `d_i`; the endpoint branch is `d_i/2−|g_i|`, and the vertex branch is `−g_i²/(2d_i)`. |
| (c) PD-linear | `c0 − Σ|g_i|` | Valid when `h` is PD (PSD would suffice), since the quadratic part is nonnegative. |
| (d) R^8 exact | `c0 − (1/2)gᵀh⁻¹g` | Valid as a **lower** bound on the cube when `h` is PD, even if the unconstrained minimizer lies outside the cube. It is not an exact cube minimum in that case. |

Taking the maximum of applicable lower bounds and subtracting one uniform
remainder bound is valid. In particular, the PD failure on the last boxes does
not invalidate tests (a) or (b).

**Objection V1 — the verifier is not independent of the producer.**
`diag_taylor_cover_verify.py:38-40` imports `order2_tests`, `covered_interval`,
`gamma`, and `is_pd` from `diag_taylor_cover.py`; it also imports
`evaluate_dag` and `quadratic_floor` from the same DAG implementation. Its
regression against `completed_square` therefore checks consistency, not an
independent derivation. **Repair:** use a separate exact PD test and linear
solve, and separately derive the join formulas. The audit script does this for
the sign tests: Sylvester determinants with row pivoting and a full-pivoting
fraction solve replace `is_pd`/`completed_square`.

The independent recomputation matched every recorded test value and every
recorded floor exactly:

| run | boxes | recorded floors reproduced (decimal display) |
|---|---:|---|
| `eps=1/1048576` | 4 | `+2.135e-9`, `+1.083e-8`, `+3.881e-8`, `+4.036e-7` |
| `eps=1/10000` | 5 | `+1.996e-9`, `+6.785e-9`, `+9.607e-9`, `+1.708e-7`, `+3.776e-7` |

The script still imports `evaluate_dag` for the expansion; thus this is an
independent check of the quadratic sign arithmetic, not a second implementation
of the whole Taylor DAG.

## 2. Remainder, fixed tangent, and center identities

### Remainder review

For retained polynomials `P,Q` with uniform errors `e,f`, the product error
bound in `diag_taylor_dag.py:40-55` is the expected one:

```
omitted(PQ) + e·||Q||₁ + f·||P||₁ + e·f.
```

The omitted-term sum uses degree-grouped absolute coefficient norms, and all
operations are outward exact rational arithmetic. Addition, negation, and
variable/constant nodes preserve the stated invariant. I found no factor or
sign error in this induction. The exact probes in the audit script evaluate the
original DAG and the truncated expansion at two off-center points per box (18
points total), and every discrepancy is within the computed error bound.
Those probes are sanity checks, not a replacement for the induction.

### Center identities checked exactly

The coordinate conversion is consistent in the current files. For the rounded
center, the radial/(a,x) last coordinate is `x=9167/10000`, while the
Taylor/(a,s) last coordinate is `s=833/10000`, so `x+s=1`. For the mixed
probe, the corresponding coordinates are `x=91693281/10^8` and
`s=8306719/10^8`, again with `x+s=1`. The script asserts all three identities

```
cover_c     = profile.a + (profile.s,)
cover_probe = mixed[:7] + (1 - mixed[7],)
radial_c    = profile.a + (profile.x,)
```

and also checks the mixed probe against the literal cut2-certificate center.
Thus the endpoint calculation is not silently mixing `x` and `s` in the
current revision. This is a current-identity check, not a guard against future
duplicated constants drifting apart; V5 recommends shared constants.

### Objection V2 — center identity checks do not prove the box identity

The verifier checks `N=Q·residual` at each box center
(`diag_taylor_cover_verify.py:128`), while its random points check only
`N>=floor` (`:140-145`). Center equality plus sampled positivity does not by
itself prove the rational identity throughout a box. **Repair:** assert the
identity at every deterministic off-center sample and at off-ray points, or
prove the division-free DAG identity symbolically once and cite that proof.
The audit script adds two exact off-center identity checks per box; all 18
passed. This closes the gap for those probes, but the source verifier should
still be repaired.

### Objection V3 — sampled tangent error is not a uniform safety proof

`DIAG_TAYLOR_COVER.md:44-55` uses sampled tangent errors to explain why one
fixed anchor map is safe. Sampling alone cannot establish a uniform bound.
The actual sound reason is the global convexity inequality in
`DIAG_TANGENT_CUT2` §2.2: for positive `E,E0`, nonnegative `A,B`, the tangent
error is `A B (E−E0)²/(E E0²) >= 0`; together with `Q>0`, this gives the
required implication. **Repair:** state that algebraic proof as the safety
argument and relegate the sampled errors to diagnostics. Also retain explicit
box-interior and denominator-positive gates. No off-center identity
counterexample was found in this audit.

The order-five B0 certificate and the higher-order orthant-debit fallback were
not independently replayed here. Their claims remain dependencies, not results
established by the nine order-two checks above.

## 3. Joins and the uniform tube

For `gamma(t)=c+t·Delta`, the exact parameter interval contained in a box is
obtained by intersecting, over coordinates with `Delta_i!=0`, the two rational
endpoint inequalities

```
(center_i−r_i−c_i)/Delta_i <= t <= (center_i+r_i−c_i)/Delta_i
```

with the endpoints swapped when `Delta_i<0`. Zero-`Delta` coordinates impose
only their constant containment condition. This is the formula independently
reimplemented in the audit script.

For a claimed interval `[l,h]`, define
`dev_i=max(|gamma(l)_i−center_i|,|gamma(h)_i−center_i|)`. Since the deviation
is affine in `t`, its maximum occurs at an endpoint. Consequently
`min_i(r_i−dev_i)` is exactly the uniform sup-norm thickness around that
claimed subsegment. The audit checks this value, not merely its positivity.

Exact results:

* `max_i|Delta_i| = 426429/20000000` and
  `t_exit = 400000/4690719`.
* The first run-B claim starts at
  `join = 35309281/469071900 = t_exit−1/100`.
* The initial B0 tube slack is exactly
  `1/550 − join·max|Delta| = 426429/2000000000 > 1/10000`.
* Run A has four boxes, exact touching claims from `join` to `1`, and minimum
  thickness `1/1048576 = 2^-20`.
* Run B has five boxes, exact touching claims from `join` to `1`, and minimum
  thickness `1/10000`.
* Every recorded box is strictly inside `(0,1)^8`; every claimed interval is
  contained in its independently recomputed exact interval.

**Objection V4 — the source verifier's chain assertions are weaker than the
claim.** At `diag_taylor_cover_verify.py:77-81` it accepts `<=` overlaps without
asserting ordered, nonempty claims or the exact expected start; at `:155-160`
only run B is required to have `min_thickness>=tube`, while run A is required
only to have positive thickness. The recorded data pass the stronger checks,
so this is a verifier robustness objection, not an observed coverage gap.
**Repair:** assert `claim_lo==previous`, `claim_lo<claim_hi`,
`previous` initially `t_exit−1/100` and finally `1`, and
`thickness>=eps` for both runs; derive the expected join from sector constants
rather than from the JSON claim.

The geometry supports the README's **milestone** tube around the segment. It
does not interpolate the two all-scale hazard boxes or prove an all-scale tube
at intermediate parameters.

## 4. Radial theorem and the all-scale endpoint argument

`diag_radial_bracket.py` computes `X=N'G−NG'=G²K'`; `G>0`, so the sign of `X`
is the sign of `K'`. `TRUE-RADIAL` §4 gives a unique fixed-hazard radial
minimum, with `K'<0` before it and `K'>0` after it. At the larger `x` endpoint
(the smaller `r`), the certified negative sign puts the minimizer to the right;
at the smaller `x` endpoint (the larger `r`), the positive sign puts it to the
left. Thus the minimizer lies between the two scale endpoints. If the original
closed eight-coordinate certificate covers that whole interval and hazard box,
it covers the fixed-hazard minimum; monotonicity on either side then covers
every other interior scale. This is a valid conditional argument, and it uses
no interpolation between the two hazard boxes.

The exact endpoint identities and signs reproduced by the audit are:

| center | endpoint | `x` | `r=(1−x)/x` | certified sign of `X` |
|---|---|---|---|---|
| rounded | larger `x` | `101037/110000` | `8963/101037` | negative |
| rounded | smaller `x` | `100637/110000` | `9363/100637` | positive |
| mixed | larger `x` | `275479843/300000000` | `24520157/275479843` | negative |
| mixed | smaller `x` | `274679843/300000000` | `25320157/274679843` | positive |

For diagnostics, the corresponding outward `X` intervals were respectively
`[-0.0668037,-0.0175731]`, `[0.0173197,0.0611248]`,
`[-0.0596071,-0.0512541]`, and `[0.00281253,0.0104182]`; the script asserts
the exact rational endpoints, not these rounded displays.

### Hypotheses checked and hypotheses still inherited

* The seven-hazard boxes have strict `0<l_i<=u_i<1`, and both `x` endpoints
  satisfy `0<x<1`, hence `r>0`. The theorem is applied at fixed hazards; no
  hazard-stationarity assumption is needed.
* `d0=1/q−1−A>0` is automatic on the open hazard cube. Indeed
  `1+A<=∏(1+a_i)` and `q∏(1+a_i)=∏(1−a_i²)<1`, so `q(1+A)<1`.
  The audit also evaluated `d0>0` exactly at all 512 hazard corners.
* All 512 corner values of `point_flow` lie inside their claimed outward `X`
  interval and have the required strict sign. At eight center/corner points,
  an independent forward-AD evaluation of the older `components` recursion
  matched `point_flow` exactly.
* The canonical 65-node topology, its positive flow denominators, and the
  analytic unique-minimum theorem are still imported dependencies. This audit
  did not reprove `DIAGONAL_TELESCOPING` Theorem 1 or all of `TRUE-RADIAL`.
  The earlier B0 and cut2-moment box certificates are likewise inherited.

**Objection V5 — the scale script does not make all of these dependencies
explicit.** `diag_scale_extension.py:21-24` checks the rounded-center
conversion but not the mixed probe against the cut2 certificate's center, and
the widths are repeated literals. It also lacks the `if not __debug__` guard
used by the other proof scripts. **Repair:** export shared center/radius
constants from the two certificate modules, assert both `(a,x)`/`(a,s)`
conversions and both width identities, record the exact endpoint intervals,
and reject optimized-mode execution. Keep the theorem and earlier-certificate
dependencies in the README's claim statement.

## 5. Exact arithmetic and disposition

No float-to-rational verdict path was found in the checked code: centers are
built from exact `Fraction` values, JSON rationals are parsed with `Fraction`,
and floats in the inspected scripts are confined to displays, timing, or the
assertion message in `diag_scale_extension.py`. Random points in the cover
verifier are empirical validation only. The audit script likewise uses exact
rationals for every pass/fail decision.

| objection | disposition | recommended source repair |
|---|---|---|
| V1 producer code reused by verifier | Independent sign arithmetic passed; source verifier unchanged | Separate PD/solve and join implementations |
| V2 center-only polynomial identity | 18 off-center identity probes passed | Check identity off-center or prove it symbolically |
| V3 sampled fixed-tangent safety wording | Algebraic convexity proof identified | Make the global inequality, not sampling, the proof |
| V4 weak chain/thickness assertions | Stronger exact join checks passed | Assert exact ordered chain and `thickness>=eps` in both runs |
| V5 implicit radial/center dependencies | Endpoint signs and hypotheses checked; earlier proofs inherited | Share constants, add guards, state dependencies explicitly |

No producer file was modified. The only files written for this audit are this
report and `audit_tube_scale_check.py`.
