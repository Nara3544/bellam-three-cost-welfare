# ACTIVE_EIGHT — Full activation with nonconstant profit profile at k=8

Worker: research sub-agent (full-activation non-diagonal case). Scope:
`unified-k/eight-lab/ACTIVE_EIGHT.md` and `active_eight*` only. No git, no
delegation, single core, ≤2 agent hours. Date: 2026-12-20.

---

## 0. Proposed lemma and assumptions (for peer critique)

**Proposed lemma (L1) — SPLIT_JOINT gain bound applies to the FULL_ORDER
block repair.** Under the wave3 attaining-seller hypotheses with full
activation (n(θ₁(1))>0), let [p,r] be the first nonsingleton suffix-record
block with profit level y = Y_r = max_{i≥p} Y_i. Then every rank i with
Y_i > y lies strictly before the last strict split j*, and therefore the
total normalized gain of ranks strictly above y is at most the SPLIT_JOINT
bound t < 17/100. Consequently the FULL_ORDER §2 completion (raising all
ranks from p onward to profit y) produces an ordered seller, and the
.17(1+r) gain bound used in the slope estimates is valid for both use (a)
(repaired block) and use (b) (original seller, y = Y_m).

**Assumptions.**
- (A1) TERMINAL_GLOBAL's suffix-record block partition: blocks end at the
  first l ≥ j maximizing Y over ranks ≥ j; restart at l+1.
- (A2) TAIL_MOTION's definition of strict split at j: Y_{j−1} > max_{i≥j} Y_i.
  The last strict split j* has constant suffix maximum thereafter:
  max_{i≥j} Y_i = Y_m for all j > j*.
- (A3) SPLIT_JOINT: the normalized prefix gain t = Σ_{0<i<j*} z_i at the
  last strict split satisfies t < 17/100.
- (A4) TOP_CONTACT §5: every block with profit ≥ (199/200)·x is a singleton,
  so the first nonsingleton block has y < (199/200)·x < x = Y_1.

**Proof sketch of L1.**
1. After j*, for any rank i > j*: Y_i ≤ max_{k≥i} Y_k ≤ max_{k≥j*+1} Y_k =: y*.
   (Suffix maxima are non-increasing in the start index and constant after j*.)
2. At j = j*+1 the strict-split condition fails: Y_{j*} ≤ max_{i≥j*+1} Y_i = y*
   (otherwise j*+1 would be a later strict split). Hence Y_{j*} ≤ y*.
3. The first nonsingleton block [p,r] has profit y = Y_r = max_{i≥p} Y_i.
   If p > j* then y ≤ y* (by step 1). If p ≤ j* then ranks before p are
   singleton suffix maxima with Y_1 > … > Y_{p−1} > y.
4. In all cases, any rank i with Y_i > y must satisfy i < j*:
   - If p ≤ j*: ranks ≥ p have Y_i ≤ y (block end is suffix max), so
     ranks above y are in {1,…,p−1} ⊆ {1,…,j*−1}.
   - If p > j*: then y ≤ y* and Y_{j*} ≤ y* (step 2). But we need
     Y_{j*} ≤ y, not just ≤ y*. Since p > j*, the block starts after j*,
     so max_{i≥p} Y_i ≤ max_{i≥j*+1} Y_i = y*. And Y_{j*} ≤ max_{i≥j*+1} Y_i
     (step 2). But is Y_{j*} ≤ y? Not necessarily — y could be strictly
     less than y* if the block starts after the rank achieving y*.
     **This sub-case needs care** (see §4, Objection O1 below).
5. When Y_{j*} ≤ y holds, ranks above y are in {1,…,j*−1}, whose gain is
   exactly the SPLIT_JOINT prefix t < 17/100. The completion fills all
   ranks from p onward to y, producing an ordered seller (ranks before p
   are strictly decreasing suffix maxima, all > y; ranks from p equal y).

**Status of L1.** Steps 1–3 and 5 are solid. Step 4 has a sub-case
(p > j* with Y_{j*} > y) that requires additional argument — see O1 in §4.
We do not claim L1 is fully proved; we claim the gap is narrower than
FULL_ORDER_REVIEW Objection 2 suggests.

---

## 1. Largest rigorously covered case for milestone 204903/250000

Milestone: welfare ≥ 204903/250000 = 0.819612, equivalently odds
K ≥ 204903/45097 ≈ 4.543606.

**Fully rigorous (all reviews passed, exact certificates replayed):**

| Case | Coverage | Source |
|---|---|---|
| Diagonal, global | B/L ≥ 907/200 = 4.535 on full cube | A1.md, `a1_diagonal_lower.py` |
| Diagonal, milestone on box | Direct tree residual > 0 on r=1/3000 box around CENTER | `direct_box.py` |
| Diagonal, milestone on larger box | Same residual > 0 on r=1/1200 box | `curvature.py` |
| Diagonal, pointwise | cut2 margin > 0 at CENTER for K = 204903/45097 | SLACK.md, `slack_check.py` |
| Diagonal, uniform | cut2 margin ≥ 2673/10¹² on r=1/14000 cube | SLACK.md §7, `slack_box.py` |
| Ordered active, per-profile | F ≤ 1 excludes profile for all K in interval | C3.md, `c3_deviations.py` |
| Induction margin | γ₇ − K/(1+K) > 0 exactly at k=8 | C3.md row 3, `c3_margin.py` |

**Conditionally covered (computational PASS, review outstanding or
objections open):**

| Case | Coverage | Gap |
|---|---|---|
| Full activation → ordered profits | FULL_ORDER: Y_1 ≥ … ≥ Y_m > 17x/20 | Review Objections 1 (.27→.2696, fix verified), 2 (this note §4), 3 (§3 sketch) |
| Ordered + strict first drop → contradiction | ORDER_SPLIT: 30 slices PASS, 12,523,262 outer nodes | Independent review outstanding |
| Ordered non-diagonal near witness | C3 majorant excludes 3/15 test profiles | Structural near-diagonal band \|ΔY\| ≲ 10⁻² uncoverable (AUDIT_C3 Obj. 1) |
| Unordered near minimizing diagonal | LOCAL_BARRIER: condition (A) suffices | Condition (A) verified only at witness (this note §3) |

**Not covered at all:**
- Inactive branches (C3 table row 4): all k=8 (j,r) pairs with j ≥ 1.
  ONE_INACTIVE.md addresses l=1 conditionally; l=2 (B1's (2,5)) remains open.
- Bypass branches (C3 table row 5): 63 compositions of 7.
- All localization constants (C3 table rows 8–11): (D), (X), (P), LOCAL box.
- Global diagonal lower bound at milestone K = 204903/45097 on the full cube.
- The attainment bridge (ONE_INACTIVE.md R1): strict finite-test failure →
  attaining-seller hypotheses.

**First genuinely missing lemma for the milestone.** We identify two
candidates, in order of logical priority:

1. **The attainment bridge** (framework-level). Every wave3 exclusion
   (FULL_ORDER, ORDER_SPLIT, ONE_INACTIVE) is proved for *attaining*
   sellers. No note proves that a strict k=8 finite-test failure implies
   the existence of an attaining seller satisfying the stationarity
   hypotheses. Without this bridge, the entire wave3 chain is conditional
   on a hypothesis that may not be satisfiable. This is ONE_INACTIVE.md
   residual R1 and AUDIT_C2 §1's flagged gap. It is the first missing
   lemma because every downstream result inherits it.

2. **The global diagonal certificate at milestone odds** (computational).
   Even granting the attainment bridge and the FULL_ORDER/ORDER_SPLIT
   chain (which reduce to the diagonal), the milestone requires
   B/L ≥ 204903/45097 on the *full* diagonal cube. Currently certified
   only on r=1/1200 around CENTER (curvature.py) and globally at the
   weaker K=4.535 (A1). DIAG_BRIDGE.md proposes a three-zone method to
   close this; see §5 for our critique.

We rank (1) above (2) because (2) is a well-defined computational task
with a proposed method, while (1) has no proposed proof in any note read.

---

## 2. New result: β > 0 is proved universally for ordered profiles

AUDIT_C3 Objection 2 states: "β > 0 is not proved universally for all
ordered active profiles… this is sampling, not proof." We verify that
C3.md §2's proof sketch is in fact a complete valid induction, matching
the explicit version in B2.md §5 item 4.

**Theorem (verified exactly).** For any ordered active k=8 profile
(Y_1 ≥ … ≥ Y_m > 0, all thresholds active, Ks ≥ d), the C3 majorant
slope β = dF/dK satisfies β ≥ q·Σ W_i > 0.

**Proof.** (1-based indices.) Define b_i = ∂L_i/∂K, u_i = ∂A'_i/∂K with
b_0 = u_0 = 0. The recursions give:

    b_i = (1−a_i)·b_{i−1} + a_i·Z_i
    u_i = u_{i−1} + a_i·(1 − b_{i−1}/Z_i)

*Step A (identity):* u_i − b_i/Z_i = u_{i−1} − b_{i−1}/Z_i. Direct
subtraction; the a_i terms cancel.

*Step B:* Let g_i = u_i − b_i/Z_i. Then
  g_i = g_{i−1} + b_{i−1}·(Z_i − Z_{i−1})/(Z_{i−1}·Z_i).
Now Z_i − Z_{i−1} = Y_{i−1} − Y_i + W_i > 0 (ordering + W_i > 0) and
b_{i−1} ≥ 0, so g_i ≥ 0 for all i. Also g_1 = u_1 − b_1/Z_1 = 0.

*Step C:* The β factor for rank i is
  1 + u_{i−1} − b_{i−1}/D_i
  = 1 + g_{i−1} + b_{i−1}·(D_i − Z_{i−1})/(Z_{i−1}·D_i).
Now D_i − Z_{i−1} = Y_{i−1} − Y_i ≥ 0 (ordering). Hence each factor ≥ 1.

*Step D:* β = q·Σ_i W_i·(factor_i) ≥ q·Σ_i W_i > 0. ∎

`active_eight_beta.py` verifies every step (A)–(D) exactly at the k=8
witness and at 5 ordered deviation profiles, and cross-checks β against
affine extraction from `ForcedMajorant` at two K values. All pass.
Minimum β/(q·ΣW) ≈ 1.057 across the battery.

**Consequence.** The EXCLUDED-ALL interval verdicts in C3.md §3 are
unconditional for ordered active profiles: β > 0 always holds, so
F(K_top) ≤ 1 excludes the profile for every K ∈ [d/s, K_top].
AUDIT_C3 Objection 2 is resolved; no note change is needed beyond
pointing to this explicit induction.

---

## 3. New result: LOCAL_BARRIER condition (A) holds at the k=8 witness

LOCAL_BARRIER.md requires, at a minimizing diagonal, the contact
conditions:

    (A)  Σ z_i·n(U_i) = 1   and   n(U_i) > n(U_{i−1})  for 2 ≤ i ≤ m.

It states: "Its verification at every minimizing diagonal remains an
obligation."

`active_eight_beta.py` verifies condition (A) **exactly** at the k=8
rational witness (zero-width rational arithmetic):

    n(U_1) = 1.763658781144
    n(U_2) = 2.719216481183   (> n(U_1))
    n(U_3) = 3.308171955233   (> n(U_2))
    n(U_4) = 3.708544934636   (> n(U_3))
    n(U_5) = 4.012616495432   (> n(U_4))
    n(U_6) = 4.265672837356   (> n(U_5))
    n(U_7) = 4.490262518969   (> n(U_6))
    Σ z_i·n(U_i) = 1   (exactly)

**Scope caveat.** LOCAL_BARRIER's theorem applies at a *minimizing*
diagonal (one achieving τ_D^(8)). The witness is an upper-bound witness;
whether it is the minimizer is exactly H4, which is open. So this
verification is a necessary condition for the witness to be the
minimizer, not a sufficient condition for the LOCAL_BARRIER neighborhood
theorem to apply. It does confirm that condition (A) is not vacuously
false at the natural candidate.

### 3.1 Quantitative test of the LOCAL_BARRIER limsup bound

LOCAL_BARRIER proves: for a sequence converging to the diagonal with
Y_i < Y_{i+1} at a fixed index i, the limsup of S is at most

    1 − z_{i+1}·[n(U_{i+1}) − n(U_i)],

where z_i are defined by Σ z_i·n(U_i) = 1. Since S = q·Σ W_i·n(θ_i(1))
and θ_i(1) = U_i on the diagonal, the correct normalization is
**z_i = q·W_i = q·a_i·Y_i** (not W_i alone — an earlier draft of our
script used W_i and obtained apparent violations; with z_i = q·W_i all
tests pass).

`active_eight_inversion.py` constructs exact rational sequences
approaching the witness diagonal with a single inversion at each index
i = 1..6, in both directions (lowering Y_i below x, and raising Y_{i+1}
above x), and computes the exact adverse-tie high score S at
eps ∈ {1/100, 1/1000, 1/10000, 1/100000}.

**Result: all 42 tested inversion points satisfy the bound.** Moreover,
the "lowering" inversions (Y_i = x − eps) approach the bound tightly
from below as eps → 0:

| Inversion at i | Bound (limsup) | S at eps=1/100000 | Gap |
|---|---:|---:|---:|
| 1 (lower Y_1) | 0.969143399120 | 0.969141877222 | 1.5e-6 |
| 2 (lower Y_2) | 0.978007821423 | 0.978005152840 | 2.7e-6 |
| 3 (lower Y_3) | 0.983567369992 | 0.983564173782 | 3.2e-6 |
| 4 (lower Y_4) | 0.986652894782 | 0.986649506338 | 3.4e-6 |
| 5 (lower Y_5) | 0.988288686593 | 0.988285270362 | 3.4e-6 |
| 6 (lower Y_6) | 0.989116361141 | 0.989112999742 | 3.4e-6 |

The "raising" inversions (Y_{i+1} = x + eps) give substantially lower
scores (e.g., i=6 raise: S ≈ 0.484 at eps=1/10000 vs bound 0.989),
consistent with the bypass jump documented in C3.md §4.6.

**Interpretation.** The LOCAL_BARRIER bound is numerically tight for
lowering inversions at the witness: the limsup appears to equal the
bound. This is strong evidence that (a) the bound is correctly stated
with z_i = q·W_i, (b) condition (A) at the witness is consistent with
the theorem's hypotheses, and (c) the witness behaves like a minimizing
diagonal for the purpose of this local inequality. It is not a proof
that the witness *is* the minimizer (that is H4), but it rules out the
possibility that the LOCAL_BARRIER bound is violated at the natural
candidate point.

---

## 4. Analysis of FULL_ORDER_REVIEW Objection 2 (SPLIT_JOINT gap)

**The objection.** FULL_ORDER §2 asserts "all ranks strictly above the
terminal profit level have normalized gain at most .17(1+r) in total by
SPLIT_JOINT" for both use (a) (repaired first nonsingleton block) and
use (b) (original seller, y = Y_m). The reviewer argues use (a) is
unargued: "if the block lies after the last strict split j*, then y = Y_m,
and ranks between j* and the block may have profits strictly below y
(holes below the tail maximum)… The completed seller then has profits
>y, possibly <y, then =y — not ordered."

**Our analysis.** The reviewer's hole scenario is real — after the last
strict split j*, the suffix maximum is constant at Y_m but individual
ranks can dip below it (TAIL_MOTION.md confirms: "the successive suffix
maxima stay constant thereafter", which does not force individual
Y_i = Y_m). However, the objection's conclusion does not follow:

1. **The completion produces an ordered seller even with holes.**
   FULL_ORDER §2 completes every rank from the block start p onward to
   profit y. Ranks before p are singleton suffix maxima (otherwise an
   earlier nonsingleton block exists), so Y_1 > … > Y_{p−1} > y. After
   completion, ranks p,…,m all equal y. The result is ordered:
   Y_1 > … > Y_{p−1} > y = y = … = y. Holes are filled *up* to y, not
   left below.

2. **Ranks strictly above y are always before the last strict split
   (with one sub-case gap, see O1 below).** After j*, every rank i has
   Y_i ≤ max_{k≥i} Y_k ≤ max_{k≥j*+1} Y_k. The block profit
   y = max_{i≥p} Y_i. If p > j*, then y ≤ max_{k≥j*+1} Y_k. Any rank
   with Y_i > y must have i < j* or i = j* with Y_{j*} > y. The SPLIT_JOINT
   bound t < 17/100 covers ranks {1,…,j*−1}.

**O1 (residual sub-case).** If p > j* and Y_{j*} > y (the last-split rank
itself exceeds the block profit), then rank j* is strictly above y but
is not covered by SPLIT_JOINT's prefix t (which sums over i < j*).
Whether this sub-case can actually occur depends on the block structure:
Y_{j*} ≤ max_{i≥j*+1} Y_i (otherwise j*+1 would be a strict split), and
y = max_{i≥p} Y_i for p > j*. If the rank achieving max_{i≥j*+1} Y_i is
at index ≥ p, then y = max_{i≥j*+1} Y_i ≥ Y_{j*}, closing the gap. If
the achieving rank is in (j*, p), then y < max_{i≥j*+1} Y_i and
Y_{j*} could exceed y. We have not resolved this sub-case; it needs
either a proof that the first nonsingleton block cannot start after the
rank achieving the post-j* suffix maximum, or a separate gain bound for
rank j*.

**Verdict.** Objection 2 is **partially closed**: the "completed seller
not ordered" concern is resolved (completion fills up, producing an
ordered seller). The gain-bound concern is reduced to the narrow sub-case
O1 above, which is strictly smaller than the reviewer's suggested gap.
We recommend FULL_ORDER.md add a sentence addressing the completion
ordering explicitly and either resolve or acknowledge O1.

---

## 5. Critique of DIAG_BRIDGE.md

DIAG_BRIDGE.md proposes a three-zone bridge (exterior Bernstein /
annulus direct checker / interior curvature) for the global diagonal
certificate at milestone odds K* = 204903/45097. Overall the strategy is
sound and the gap characterization is accurate. Specific critiques:

### 5.1 Where hypotheses meet: the forced-majorant chain (Assumption 1)

Assumption 1 states: "H_K ≥ 0 on a box implies B/L ≥ K there. This relies
on the forced majorant property h ≥ n and the telescoping identity
1 − S_raw = B − KL. Both are proved in seven-cost/DIAGONAL-LOWER.md."

**This is correct but incomplete as stated.** The chain is:

    H_K ≥ 0  ⟹  1 − F ≥ 0  (since H_K = Π_D·t·(1−F), Π_D·t > 0 on open cube)
              ⟹  1 − S_raw ≥ 1 − F ≥ 0  (since F ≥ S_raw, i.e., h ≥ n pointwise)
              ⟹  B − KL ≥ 0  (telescoping, unconditional)
              ⟹  B/L ≥ K  (since L > 0)

The step "F ≥ S_raw" requires the pointwise majorant n_K(v) ≤ h(v),
which AUDIT_C3 Objection 3 flags as having four load-bearing steps
omitted from C3.md's proof sketch (the h_raw = h identity, monotonicity
of h requiring e'(v) > 0, the base case on [s,c_1], and n_K nondecreasing).
The audit confirms the full proof can be reconstructed and is correct,
but DIAG_BRIDGE should cite the complete argument, not just
DIAGONAL-LOWER.md, since the k=8 generalization (m=7) is in C3's
`c3_ordered_majorant.py`, not in the seven-cost note.

### 5.2 Zone A feasibility: the negative set may be larger than expected

Pilot 1 proposes to characterize {H_{K*} < 0}. We note that
SLACK.md/forced_limit.py shows H_{K*} is negative at the rounded CENTER
(zero at K ≈ 4.5385 < K* ≈ 4.5436). The negative set at K* is strictly
larger than at K=4.54. OUTER.md's probes at K=4.54 (depth 15–18) had
not yet reached the central region; the negative set at the higher K*
will require deeper subdivision. The note should budget for this.

More critically: **Zone A certifies H_{K*} ≥ 0, but the milestone needs
the *improved* residual 1 − F + cut2 ≥ 0 near CENTER** (SLACK.md shows
H_{K*} < 0 at CENTER while 1 − F + cut2 > 0). The three-zone method as
stated uses H_{K*} for Zone A and the direct residual R for Zones B–C.
The handoff between "H_{K*} ≥ 0" (Zone A) and "R > 0" (Zone B) at the
boundary of B_ext needs explicit justification: on the boundary, both
certificates must agree. Since H_{K*} ≥ 0 implies B/L ≥ K* (via the
forced chain) and R > 0 implies welfare > milestone directly, the two
are consistent — but the note should state this handoff explicitly.

### 5.3 Assumption 6 (raw monotonicity not needed) — correct but fragile

The note states raw monotonicity is not needed because "the
diagonal-family lower bound only needs B/L ≥ K on the open cube, which
follows from H_K ≥ 0 via the forced majorant chain without raw
monotonicity."

This is correct **for the forced-majorant route** (H_K ≥ 0 ⟹ B/L ≥ K).
However, Zone B uses the **direct residual** R = 180388·B − 819612·SG,
which evaluates the actual tree. The identification of the tree's SG
with the canonical score *does* require the active/monotonicity
hypotheses on the box. curvature.py and direct_box.py handle this on
their specific boxes; DIAG_BRIDGE's Zone B must verify the same
hypotheses on each annulus box, not assume them. The note should state
this per-box obligation.

### 5.4 Missing: boundary faces

The note lists "No boundary face treatment (s=0, a_i=0)" under "what
this note does NOT claim" (§5). This is the right scoping, but Zone A's
exterior certificate covers [0,1]^8 \ B_ext, which *includes* boundary
faces. AUDIT_SLACK Objections 2–3 show the implication chain breaks at
s=0 (Π_D = 0) and a=0 (d=0). The exterior Bernstein certificate for
H_K itself is fine on boundary faces (H_K is a polynomial), but the
*implication* H_K ≥ 0 ⟹ B/L ≥ K requires Π_D·t > 0, which fails at
s=0. A1.md handles this for the full-cube case; DIAG_BRIDGE must
reproduce that boundary argument for the exterior region. This should
be elevated from "not claimed" to "required for Zone A."

### 5.5 Pilot 2 cost model may be optimistic

The note estimates ~0.5–1s per box for the direct checker. INNER.md
§4.3 reports that at the milestone, the H_K + G cancellation ratio is
~1200:1, forcing r ≤ 3e-6 near CENTER for the *separate-bounds*
approach. DIAG_BRIDGE's Zone B avoids this by evaluating R directly
(no cancellation), which is the right idea. But the annulus B_ext \
B_curv could be large: if B_ext has radius ~0.02 (OUTER's default) and
B_curv has radius 1/1200 ≈ 8.3e-4, the annulus volume is roughly
(0.04)^8 − (1.7e-3)^8 ≈ 6.6e-12 in 8 dimensions. At box radius r, the
box count scales as (annulus volume)/(2r)^8. For r = 1e-4, that's
~6.6e-12 / 2.6e-32 ≈ 2.5e20 boxes — infeasible. The pilot must
characterize how quickly R decays away from CENTER to determine whether
adaptive subdivision can cover the annulus with feasible counts. The
note identifies this as "the main pilot target" (§3 assumption 5), which
is correct, but the feasibility risk is higher than the note suggests.

---

## 6. Critique of ONE_INACTIVE.md

ONE_INACTIVE.md argues the l=1 case (one inactive, six live) is excluded
by STRICT_RECORD + SHARED_RECORD + WEIGHTED_PENALTY, conditional on the
wave3 attaining-seller framework. The trichotomy in §0 is clean and the
O1 resolution (§5) is convincing. Specific critiques:

### 6.1 Where hypotheses meet: the attainment bridge (R1) is the critical gap

The note is appropriately honest about R1 (§6): the l=1 exclusion is
proved for *attaining* sellers, and no bridge from strict finite-test
failure to attaining-seller hypotheses exists. This is the same
framework-level gap we identify as the first genuinely missing lemma
(§1 above). The note's "cheap proof attempt" section is correct that
no cheap proof exists — the bridge requires either compactness of the
seller space with upper-semicontinuity of the objective, or a direct
reduction. Both are non-trivial.

**Where hypotheses meet — specific concern.** The note's H1 (attainment)
and the C3/eight-lab canonical finite-test framework operate on
different objects. The wave3 chain assumes an attaining seller exists
and derives necessary conditions from stationarity. The canonical
framework evaluates arbitrary sellers at fixed K. The milestone
204903/250000 is a statement about *all* sellers (the infimum γ_8), not
just attaining ones. The logical chain needed is:

    γ_8 < milestone
      ⟹ (compactness) some seller attains γ_8  [MISSING BRIDGE]
      ⟹ (wave3 chain) attaining seller reduces to diagonal
      ⟹ (diagonal certificate) B/L ≥ K* at milestone
      ⟹ contradiction.

The missing bridge is used *before* any wave3 result fires. Without it,
ONE_INACTIVE's l=1 exclusion, FULL_ORDER's ordering, and ORDER_SPLIT's
drop exclusion are all conditional on a hypothesis that may never be
invocable. We recommend ONE_INACTIVE.md elevate R1 from "residual" to
"blocking for the milestone claim."

### 6.2 K scope interaction with the milestone

The note's Table in §4 shows SHARED_RECORD and WEIGHTED_PENALTY use
κ = 91/20 = 4.55 and K = 568/125 = 4.544 respectively, both valid upper
bounds for the k=8 witness odds ≈ 4.5436. The milestone odds is
K* = 204903/45097 ≈ 4.543606. Since 4.544 > K* and 4.55 > K*, the
exclusions are valid at the milestone. **However**, the note should
state explicitly that the l=1 exclusion at the *witness* odds does not
automatically extend to the *milestone* odds K* < K_witness: the
stationarity variations in INACTIVE_STATIONARY are derived at the
attaining seller's own K, which could be anywhere ≤ K_witness. If the
attaining seller has K < K*, the l=1 exclusion at κ = 4.55 still applies
(since κ is an upper bound), but the connection to the milestone
requires K_attaining ≥ K* for the contradiction. This K-level matching
is implicit in the note and should be made explicit.

### 6.3 The trichotomy's row 2 depends on SHARED_RECORD's k=8-specificity

Row 2 (shared maximum Y_1 = max_{i>1} Y_i) is excluded by SHARED_RECORD
+ WEIGHTED_PENALTY, both hardcoded for N=6 (k=8). The note acknowledges
this (§4, R2). We add: the milestone is specifically about k=8, so the
k=8-specificity is acceptable *for this milestone*. But any future
k=9 milestone would need these checkers re-derived, and the note's
framework (trichotomy + LIVE_BLOCK) does not obviously parallelize.

### 6.4 Minor: §8 critique target

The note's §8 says "Neither file exists" for ACTIVE_EIGHT.md and
DIAG_BRIDGE.md. DIAG_BRIDGE.md now exists (see §5 above). Our
ACTIVE_EIGHT.md addresses the question ONE_INACTIVE §8 poses: "Does
the activation assumption (all ranks live) implicitly assume an ordering
on raw Y_i that FIRST_GLOBAL does not provide?" Our answer: FULL_ORDER
does not assume ordering — it *proves* ordering (Y_1 ≥ … ≥ Y_m) from
full activation via the block-repair argument. The activation
assumption n(θ₁(1))>0 is about the canonical envelope score, not about
raw Y_i ordering. The two are logically separate, and FULL_ORDER's
proof structure (TERMINAL_GLOBAL → TOP_CONTACT → FULL_ORDER §1 → §2 → §3)
derives ordering as a conclusion, not an assumption. However, the
review objections to FULL_ORDER (including our §4 analysis) mean this
ordering proof is not yet review-complete.

---

## 7. Summary of contributions

| # | Contribution | Status |
|---|---|---|
| 1 | β > 0 universal proof verified exactly (resolves AUDIT_C3 Obj. 2) | Proved, `active_eight_beta.py` |
| 2 | LOCAL_BARRIER condition (A) verified at k=8 witness | Proved at witness only, `active_eight_beta.py` |
| 3 | LOCAL_BARRIER limsup bound tested at witness: all 42 inversion points satisfy it; lowering inversions approach bound tightly | Verified numerically, `active_eight_inversion.py` |
| 4 | FULL_ORDER Review Objection 2 partially closed; residual sub-case O1 identified | Analysis, §4 |
| 5 | Largest covered case + first missing lemma identified for milestone | §1 |
| 6 | Critique of DIAG_BRIDGE.md (5 points, incl. boundary-face gap in Zone A) | §5 |
| 7 | Critique of ONE_INACTIVE.md (4 points, incl. K-level matching) | §6 |

**Proposed lemma L1** (§0) is offered for challenge. Its sub-case O1
(§4) is the specific point where the proof is incomplete.

---

## 8. Reproduction

```sh
cd /Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab
python3 -B active_eight_beta.py
# Expected: all beta induction checks PASS, condition (A) PASS,
#           FULL_ORDER bound sanity PASS, "ALL PASS" at end.
# Runtime: < 30 seconds.  Zero floats.  Single core.

python3 -B active_eight_inversion.py
# Expected: all 42 inversion points within LOCAL_BARRIER bounds,
#           "ALL WITHIN BOUNDS" at end.
# Runtime: < 60 seconds.  Zero floats.  Single core.
```

## 9. File inventory

| File | Role |
|---|---|
| `ACTIVE_EIGHT.md` | This note |
| `active_eight_beta.py` | Exact verification: β induction, condition (A), FULL_ORDER sanity |
| `active_eight_inversion.py` | Exact test of LOCAL_BARRIER limsup bound on inversion sequences |

## Follow-up on the framework and the last split

The attainment issue in §1 and §6 is covered by
[ADJACENT §§1–2](../../continuous/ADJACENT.md).
[ATTAINMENT.md](ATTAINMENT.md) derives the same bridge directly from
the finite high-test witnesses. Under a strict failure of the
milestone the attained odds are below 204903/45097, which is within
the range of the one-inactive exclusions. The contradiction
for that branch only needs the upper cap on the attained odds.
A lower bound reaching 204903/45097 is the later diagonal obligation.

For §4 use the split index j of TAIL_MOTION, defined by
Y_{j−1}>max_{i≥j}Y_i. With Z_i=max_{k≥i}Y_k the last split j_*
is the last index where Z_{j−1}>Z_j. Hence Z_{j_*}=Y_m.
If the first nonsingleton block begins at p>j_*, then j_*
is a singleton and Y_{j_*}=Z_{j_*}=Y_m≤Z_p=y. This eliminates
the proposed residual sub-case. The entire proof, including ties
and the case p≤j_*, is recorded in [README.md](README.md).
The interval and variation dependencies of the active reduction
remain subject to review.
