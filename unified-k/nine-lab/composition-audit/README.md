# Independent audit of `nine-lab/composition/README.md`

**Auditor role.** Review sub-agent. Task: try to break the composition. Do not
re-audit the interval programs themselves. For each row j of the §3 table,
check that the cited source's hypotheses hold for the single attaining pair of
§2, that the conclusion matches, and that nothing is circular.

**What I did not check.** I did not run any C++ cover, did not re-derive any
interval arithmetic, did not verify the eight-cost cubes, and did not
independently prove any inherited lemma. I read the cited sources and checked
the logical links between them. All verdicts are about the *composition*
(hypotheses → conclusion), not about the truth of the sources themselves.

**Target.** `nine-lab/composition/README.md` (83 lines) and `check.py`.
`python3 check.py` passes (21 links, exact rational comparisons).

---

## Row-by-row verdicts

### j=8 (0 live ranks) — verdict: HOLDS

**Source:** `nine-lab/general-inactive-transfer/README.md:3` (Scope):
> "At nine seller costs this transfer rules out four to seven inactive
> positive ranks at a minimizing seller; eight inactive ranks give zero score."

**Check.** If all 8 positive ranks are inactive (zero canonical score), the
high score is 0. The attaining pair of §2 has high score exactly 1 (high
equality). Contradiction. This is a definitional consequence, not a deep
theorem. The cap column says "none" — correct, no cap is needed.

**Circularity.** None. The source does not assume γ_9 = diagonal minimum.

---

### j=4–7 (1–4 live ranks) — verdict: HOLDS

**Source:** `nine-lab/general-inactive-transfer/README.md` §2, specifically
the table at lines 60–66 and the conclusion at line 68:
> "Thus a positive T₁−K debit excludes j₁=4,5,6,7 at any candidate to which
> this normalization applies."

The transfer reuses eight-cost r≤4 cubes at T₀=454362/100000, j₀=7−r, and
transfers to T₁=448146/100000, j₁=8−r. The sign criteria (e₁, d−e₂) are
verified exactly in the accompanying AUDIT.md.

**Hypotheses check.**
- Cap: T₁ = 448146/100000 ≥ K. The composition §2 establishes K < T₁ via
  γ_9 < U₉ < T₁/(1+T₁). **Satisfied.**
- Live ranks: j=4→r=4, j=5→r=3, j=6→r=2, j=7→r=1. The source table (lines
  60–66) matches: r=1→j₁=7, r=2→j₁=6, r=3→j₁=5, r=4→j₁=4. **Correct.**
- Stationarity: The source §1 (line 40) explicitly states "This does not
  require inactivity, stationarity, or monotonicity of the cleared polynomial
  at a different odds." **Not needed.**
- Full activation: Not needed; the transfer works for any candidate with the
  stated number of inactive ranks.
- The source requires "a physical active seller" (line 56) for the second
  sign criterion. The attaining pair has high score 1, so at least one rank
  is live. **Satisfied.**

**Circularity.** None identified. The source uses the eight-cost conditioned
floor g=204903/250000 from the eight-cost theorem, which is inherited
input #2 in §4.

---

### j=3 (5 live ranks) — verdict: HOLDS

**Source:** `nine-lab/five-live-transfer/NINE_FIVE_LIVE_TRANSFER.md:3`:
> "a minimizing seller with nine distinct costs cannot have exactly three
> inactive positive cost ranks (exactly five live ranks at its high buyer)."

**Hypotheses check.**
- Cap: T₁ = 448146/100000. The proof (line 10) states κ < T₁ and substitutes
  T₁ only in monotone sides. **Satisfied.**
- Live ranks: j=3 → r=5. The source uses the old five-live closed cube at
  T₀=454362/100000, j₀=2 (eight costs, 7−5=2) and transfers to j₁=3.
  **Correct.**
- The proof uses additional inherited bounds from wave3/teamB_localization:
  FIVE_CONTACT (Q>3/4), BLOCK_TRANSFER (f₀>69/200, C<200/69), SPARSE_FLOW
  (b<29/100), GEOMETRIC_WEIGHT, QUADRATIC, PREFIX_FLOW, THREE_LIVE,
  BYPASS_PRICE. These are **not listed** in the composition §4 inherited
  inputs (see Missing Inputs below).

**Circularity.** None identified.

---

### j=2 (6 live ranks) — verdict: GAP

**Source:** `general-lab/order-dual-cover/README.md:3-5`:
> "For k=9, j=2 and T=448146/100000 the right side of self-bound (3) is below
> 1 on the whole admissible set. By self-bound §2, a nine-cost attaining
> seller cannot have exactly two inactive positive ranks."

**The problem.** The cover's §1 (lines 23–32) lists conditions:
> "The conditions used are all consequences of those in self-bound §3
> (b≤s, f₀≤q(1−ω)): q(1−ω)>69/200, m<Ts(1−ω), 1/q≥(T+1)/T, 1/q≤(T+1)R,
> θ²Ts(1−ω)≥m, μ≥0."

But `general-lab/self-bound/README.md` §1 (line 19) lists as inherited only:
> "Inherited: attainment with high equality at K<T, the block alignment, and
> the low-cost AM–GM bound..."

And §3 (lines 68–70) presents the constraints as **search domain** for a
numerical maximization, not as proven facts:
> "search.py maximises (3) over all live hazards and nonincreasing profits
> subject to Y_1≤1−c_j, w≤(1−Q)c_j, m′<TQc_j, f₀>69/200, C≥(T+1)/T and
> C≤(T+1)ΣW. No lower bound on 1−Q is used."

**The gap.** The order-dual-cover claims its conditions are "consequences of
those in self-bound §3", but self-bound §3 does not prove those constraints
hold for every attaining pair with j=2 — it uses them as the domain of a
floating-point search. The self-bound-audit
(`general-lab/self-bound-audit/README.md`) re-derives bounds (1)–(3) of §2
but does **not** address whether the §3 search-domain constraints are
satisfied by all admissible attaining pairs.

Specifically, the following constraints are used by the cover but not
obviously proven from the §1 inherited inputs alone:

| Constraint | Source of validity | Status |
|---|---|---|
| `f₀ > 69/200` | BLOCK_TRANSFER (wave3/teamB_localization) | Not listed in composition §4 |
| `w ≤ (1−Q)c_j` | Not obviously true; w = E[C\|C≤c_j] ≤ c_j, but (1−Q)c_j < c_j | **Unproven** |
| `m′ < TQc_j` | Upper bound on aligned mean | **Unproven** from §1 inputs |
| `C ≤ (T+1)ΣW` | Relates 1/q to sum of aligned weights | **Unproven** from §1 inputs |
| `q(1−ω) > 69/200` | Follows from f₀ > 69/200 since q(1−ω) ≥ f₀ | Depends on f₀ bound |

**Smallest missing statement.** A lemma proving that every nine-cost
attaining pair with exactly two inactive positive ranks satisfies the
constraints `w ≤ (1−Q)c_j`, `m′ < TQc_j`, `C ≤ (T+1)ΣW`, and `f₀ > 69/200`
(or a demonstration that the order-dual cover's root box contains all
physically admissible points without these constraints).

**What would resolve it.** Either (a) prove the four constraints above from
the block alignment + AM-GM + attainment, or (b) enlarge the cover's root box
to include all points satisfying only the §1 inherited inputs, and re-run.

---

### j=1 (7 live ranks) — verdict: HOLDS

**Source:** `nine-lab/one-inactive/K9_ONE_INACTIVE.md:3`:
> "a nine-cost attaining seller cannot have exactly one inactive positive
> seller rank."

Second route: `general-lab/single-all/README.md:3`:
> "No attaining seller has exactly one inactive positive rank, for every
> k ≥ 9."

**Hypotheses check.**
- Cap: K9_ONE_INACTIVE uses κ < T = 448146/100000 (line 10) and the wider
  cap 91/20 for STRICT_RECORD. single-all uses cap 4.48146 for k=9 (table
  line 30). **Satisfied.**
- Live ranks: j=1 → r=7. single-all table shows N≤7 for k=9. **Correct.**
- Inherited inputs (single-all §4, line 95): "Attainment and strict decrease
  (ADJACENT), LIVE_BLOCK, INACTIVE_STATIONARY, INACTIVE_BYPASS, STRICT_RECORD,
  SHARED_RECORD, FINITE_GAIN, WEIGHTED_PENALTY and the RECORD_* range lemmas."
  The composition §4 item 5 lists "LIVE_BLOCK, STRICT_RECORD, SHARED_RECORD
  and WEIGHTED_PENALTY with the tied-first-child correction" but **omits**
  INACTIVE_STATIONARY, INACTIVE_BYPASS, FINITE_GAIN, and the RECORD_* lemmas.

**Circularity.** None identified.

---

### j=0 (8 live ranks) — verdict: GAP

**Source chain:** `general-lab/order-bridge/README.md` →
`general-lab/drop-uniform/COMPLETE.md` →
`wave3/teamB_localization/ACTIVE_REDUCTION.md` step 4.

**Order-bridge** (line 30–32):
> "FULL_ORDER is established at k≥9 for fully active attaining sellers. The
> exact remaining gap is not in FULL_ORDER but upstream: the 'fully active'
> premise itself (excluding inactive branches j=1,2 at k=9) remains open."

This is **stale** relative to the composition: the composition claims j=1 and
j=2 are excluded by other rows. If those exclusions hold, "fully active" is
established by elimination. But note that order-bridge §5 (line 181)
explicitly says j=1,2 are *not* excluded — the composition is asserting
something the order-bridge says is open. This is not circular (different
sources), but the composition should acknowledge that order-bridge §5 is
superseded by the j=1 and j=2 rows.

**Drop-uniform/COMPLETE.md** (lines 33–40):
> "Assume the attaining adverse normalization, full activation at the
> attained odds, the order reduction, the analytic ORDER_ROWS and ORDER_SPLIT
> necessary conditions, and the directed arithmetic contract... Thus all
> positive profits coincide. ACTIVE_REDUCTION step 4 then yields B_k = K L_k
> with L_k positive."

**Open objections affecting k=9** (from the special-attention files):

| Objection | Source | Status | Affects k=9? |
|---|---|---|---|
| O3: teamB original arithmetic not machine-certified | original-split/OBJECTIONS.md:59 | **OPEN** | **YES** — the ORDER_SPLIT cover at cap 448146/100000 uses this arithmetic |
| O4: ORDER_SPLIT run-evidence hygiene | original-split/OBJECTIONS.md:98 | **MITIGATED, NOT CLOSED** (24 of 30 slices lack archived logs) | **YES** |
| O5: analytic ORDER_ROWS/ORDER_SPLIT basis rests on finite regressions | original-split/OBJECTIONS.md:116 | **OPEN** | **YES** — ORDER_ROWS.md states "Uniform positivity is open" |
| O6: cap-conditional, not actual-odds | original-split/OBJECTIONS.md:134 | **OPEN** (restated) | Partially — cap condition K < 448146/100000 is satisfied for k=9 |
| RA-1: "by (14)" not standalone | rows-audit/README.md:362 | Scope objection; rows-audit provides proofs under FULL_ORDER | **YES** — but mitigated by rows-audit |
| RA-3: O5 partially closed | rows-audit/README.md:396 | **OPEN** — does not re-derive ORDER_ROWS (1), slope cover, C++ arithmetic | **YES** |
| Split-base open point 2: Z_b=C_b stationarity needed | split-base-audit/README.md:118-119, 384-386 | **OPEN** — "If the attaining two-sided stationarity hypothesis is removed, the first unsupported inference is the step from (A) to the displayed ORDER_ROWS LHS" | **YES** — needs Z_b=C_b (two-sided high-score stationarity) |
| OB-1: maxsum W-interval direction | sharpenings/OBJECTIONS.md:6 | **RESOLVED** (line 97: "Resolution of OB-1" provides analytic proof) | No |
| OB-2: inputs outside lines 102–158 not re-derived | sharpenings/OBJECTIONS.md:59 | **OPEN** | **YES** |
| OB-3: cap-conditional scope | sharpenings/OBJECTIONS.md:79 | **OPEN** (restated) | Partially |

**Most serious for k=9:** O3 (arithmetic not machine-certified) and the
split-base-audit open point 2 (Z_b=C_b stationarity). The ORDER_SPLIT cover
that excludes the first strict drop at k=9 relies on arithmetic that is
analytically argued sound but not machine-verified, and on a stationarity
hypothesis (Z_b=C_b) that the split-base audit says is needed but does not
itself prove.

**Smallest missing statement for j=0.** A machine-checked verification of
the IEEE binary64 arithmetic contract for `verify_order_split_drop_uniform.cpp`
(runtime checks of binary64 layout, rounding mode, FLT_EVAL_METHOD, gradual
underflow; exact rational checks of the log constants), plus a proof of
two-sided high-score stationarity Z_b=C_b at the attaining pair.

---

### Final step: k9-middle and the staircase family — verdict: UNCLEAR

**Question (c1):** Does `nine-lab/k9-middle/README.md` define the staircase
family, tie rule, and value the same way as
`eight-lab/order-split-witness-cap/README.md` §§1 and 4?

**Eight-lab §1 (line 11):** "The model is one deterministic reserve chosen
for each instance, independent nonnegative buyer and seller values with finite
means and positive first best, the seller accepting at equality, the buyer
minimizing acceptance in profit ties, and opt-out at zero profit."

**Eight-lab §4 (line 58):** "The hazards a_i=f_i/F_i lie strictly between
zero and one and c_i=1−(q/F_i)x. This identifies the seller as an admissible
eight-cost diagonal."

**K9-middle (line 5):** "The true equal-profit threshold-tree ('diagonal')
family with nine seller costs, in the adverse-tie model." Parameterization:
z = (a_1,...,a_8, r) with r = (1−x)/x (from local-sharp/NINE_LOCAL.md).

**Finding.** The family definition is consistent: both use the adverse-tie
model, equal-profit staircases with hazards a_i ∈ (0,1) and profit parameter.
The parameterization differs superficially (eight-lab uses x directly;
k9-middle/local-sharp uses r = (1−x)/x) but these are equivalent
transformations. The tie rule is the same (adverse-tie). The value function
F = B/(B+L) is the same threshold-tree rational function.

**Question (c2):** Does a minimizing staircase exist in the open domain?

K9-middle I1 (line 30): "A minimizing diagonal exists, is interior (so
stationary) and has κ < K_w." Source: "exact witness + FAMILY-INTERIOR, as
used in ordered-candidate."

**Concern.** The domain a_i ∈ (0,1), r > 0 is open. Existence of a minimizer
in an open domain requires that the infimum is attained at an interior point.
I1 asserts this is inherited from FAMILY-INTERIOR, but:

1. FAMILY-INTERIOR is **not listed** in the composition §4 inherited inputs.
2. The k9-middle README itself says (line 165): "the analytic proofs behind
   I1 and I2 were read for their hypotheses only, not re-derived."
3. The composition §3 says "Every staircase with its threshold-tree buyer is
   an admissible instance, hence γ_9≤τ_D^(9)." This gives one direction. The
   reverse (γ_9≥τ_D^(9)) comes from ACTIVE_REDUCTION step 4. But for the
   equality γ_9 = τ_D^(9) = F(z9), one needs that the diagonal minimum is
   actually attained (so that τ_D^(9) = F(z9) is the value at a real
   staircase, not just an infimum).

**Smallest missing statement.** A proof that the nine-cost equal-profit
staircase family attains its minimum at an interior point (i.e., the
infimum over the open domain is achieved), or equivalently that
FAMILY-INTERIOR applies at k=9.

**Circularity check.** K9-middle line 5 explicitly states "γ_9 = τ_D^(9) is
not proved" — so k9-middle does not assume the composition's conclusion.
No circularity detected.

---

## Missing inherited inputs in §4

The composition §4 lists 8 items. The following inherited inputs are used by
the cited sources but **not listed** in §4:

1. **f₀ > 69/200** and **C < 200/69** — from BLOCK_TRANSFER
   (wave3/teamB_localization). Used by: order-dual-cover (j=2), five-live-transfer
   (j=3), one-inactive (j=1), single-all (j=1).

2. **b < 29/100** — from SPARSE_FLOW. Used by: five-live-transfer (j=3).

3. **Q > 3/4** — from FIVE_CONTACT. Used by: five-live-transfer (j=3).

4. **INACTIVE_STATIONARY, INACTIVE_BYPASS, RECORD_MASS, RECORD_REINSERT,
   QUADRATIC, GEOMETRIC_WEIGHT, PREFIX_FLOW, THREE_LIVE, BYPASS_PRICE,
   FINITE_GAIN** — from wave3/teamB_localization. Used by: one-inactive (j=1),
   single-all (j=1), five-live-transfer (j=3).

5. **The FULL_ORDER dependency chain**: TERMINAL_GLOBAL, TOP_CONTACT,
   TOP_FLOOR, FIRST_GLOBAL, TAIL_MOTION, SPLIT_JOINT, UNIFORM, GAP_CONTACT,
   EXPOSURE, PREFIX_INTEGRAL — listed in order-bridge §2 (lines 78–90). Used
   by: j=0 row. The composition §4 item 6 says "the chain behind FULL_ORDER"
   but does not name the individual dependencies.

6. **DIAGONAL_TELESCOPING** (prover/DIAGONAL_TELESCOPING.md) — used by
   ACTIVE_REDUCTION step 4 for B_k = K·L_k. Not listed in §4.

7. **FAMILY-INTERIOR** — used by k9-middle I1 for existence of a minimizing
   diagonal. Not listed in §4.

8. **TRUE-RADIAL** (continuous/rate/TRUE-RADIAL.md) — used by local-sharp
   for the threshold-tree rational function definition. Not listed in §4.

9. **The eight-cost r≤4 closed cubes** (eight-lab/order-split-milestone/
   DEPENDENCY_MANIFEST.md) — cited by general-inactive-transfer §2 for the
   j=4–7 transfer. §4 item 4 mentions "closed eight-cost cubes with at most
   five live ranks" but the j=4–7 transfer specifically uses r≤4 cubes, not
   r≤5.

---

## Summary verdict table

| Row j | Live ranks | Verdict | Main issue |
|---:|---:|---|---|
| 8 | 0 | HOLDS | Definitional; no cap needed |
| 4–7 | 1–4 | HOLDS | Transfer logic sound; cap T₁ ≥ K satisfied |
| 3 | 5 | HOLDS | Additional wave3 bounds not listed in §4 |
| 2 | 6 | **GAP** | Admissible-set constraints (w≤(1−Q)c_j, m′<TQc_j, C≤(T+1)ΣW, f₀>69/200) not proven from §1 inherited inputs |
| 1 | 7 | HOLDS | Some wave3 inputs omitted from §4 list |
| 0 | 8 | **GAP** | O3 (arithmetic not machine-certified), O5 (analytic basis on finite regressions), split-base open point 2 (Z_b=C_b stationarity) all open and affect k=9 |
| final | — | **UNCLEAR** | FAMILY-INTERIOR (existence of diagonal minimizer in open domain) not listed in §4 and not re-derived |

## Most serious problem

The **j=2 row** has the clearest logical gap: the order-dual-cover uses
admissible-set constraints that are presented as search-domain restrictions
in self-bound §3, not as proven consequences of the inherited inputs in
self-bound §1. The constraint `w ≤ (1−Q)c_j` in particular is not obviously
true for all attaining pairs. Without a proof that these constraints hold,
the cover does not apply to the actual attaining pair.

The **j=0 row** has the most open objections by count: O3, O4, O5, O6, RA-1,
RA-3, OB-2, OB-3, and the split-base stationarity point all remain open and
all affect the k=9 chain.

---

## Coordinator follow-up, 2026-12-22

The text above describes the first draft of the composition note.

- **j=2.** The missing reasons were real omissions. They are now in
  `general-lab/order-dual-cover/README.md` §1.1. In particular `w ≤ (1−Q)c_j`
  is immediate, since the zero-cost atom has mass Q and the other inactive
  costs are at most c_j. The bound f₀>69/200 is BLOCK_TRANSFER, which needs an
  inactive rank and k≥8 only. Its checker was rerun (PASS 22519, PASS 12797).
- **O3 and O4** concern `wave3/teamB_localization/verify_order_split.cpp`. The
  j=0 row uses a different program with one-ulp outward rounding and start-up
  checks, so they do not apply to it.
- **Z_b=C_b and existence of a minimizing staircase** now have short arguments
  in §3 of the composition note.
- The list of inherited inputs in §4 was extended.
