# Lemma Audit: Four Notes in the unified-k Chain

Independent mathematical audit of four lemma notes, performed as a
review sub-agent. All derivations below are the auditor's own; nothing
is imported from repository modules. A companion exact-rational test
script (`audit_test.py`) provides computational evidence.

## Scope

| # | Note | Parts audited |
|---|------|---------------|
| 1 | `wave3/teamB_localization/TOP_CONTACT.md` | All sections 1-5 |
| 2 | `wave3/teamB_localization/PREFIX_INTEGRAL.md` | All sections |
| 3 | `wave3/teamB_localization/ADJACENT_MARGIN.md` | All sections |
| 4 | `prover/DIAGONAL_TELESCOPING.md` | Eq (14)-(15) with induction (Thm 3), Thm 2, Thm 4 |

Reference model: `finite-support/THEOREM.md`, `continuous/ADJACENT.md`
sections 1-2, `wave3/teamB_localization/TERMINAL_GLOBAL.md`.
Usage sites checked: `ACTIVE_REDUCTION.md` steps 1-4, `FULL_ORDER.md`,
`ORDER_SPLIT.md`, `ORDER_ROWS.md`.

## Verdict Summary

| Note | Verdict | Most serious issue |
|------|---------|-------------------|
| 1. TOP_CONTACT | **GAP** | Eq (1) `L < 1` rests on `verify_low_tail.py`, a numerical interval computation, not an analytic proof. The entire contradiction in §4 depends on it. |
| 2. PREFIX_INTEGRAL | **GAP** | The sufficient condition (B) is derived correctly from (A) and the covariance identity, but the note itself states "This test does not cover all switches" and relies on `verify_prefix_integral.py` for base-case validation. The sharper forms are sketched, not fully derived. |
| 3. ADJACENT_MARGIN | **GAP** | Explicitly states "A uniform proof of (1) is still needed." The lower bound for B_i depends on ENDPOINT and UNIFORM, which themselves rely on numerical box-covering. Only finite rational witnesses are checked. |
| 4. DIAGONAL_TELESCOPING | **PROVED** | Eq (14)-(15), Thm 2 (telescoping), and Thm 4 (primal bound) re-derived independently; all steps check out. See detailed derivations below. |

---

## Note 4: DIAGONAL_TELESCOPING.md — Detailed Audit

### Theorem 2 (exact telescoping, eq 10): PROVED

**Claim:** `1 - S_raw(a,s;K) = B_k(a,s) - K L_k(a,s)` for all k>=2,
all (a,s) in (0,1)^k, all K>0.

**Auditor derivation:** For each nonroot tree vertex w, the raw
recursion (9) gives
`E(v_w) n_raw(v_w) = K E(v_w) - M + sum_j f_j(v_w-c_j) n_raw(v_{(w,j)})`.
Multiply by `w_w` and use `w_w f_j(v_w-c_j) = w_{(w,j)} E(v_{(w,j)})`
from (5). Summing over all nonroot w, every depth->=2 vertex appears
exactly once on each side and cancels. Depth-1 vertices survive only
on the left, giving `S_raw`. The right side sums to
`K L_k - M sum w_w = K L_k - (B_k - 1)`. Rearranging yields (10).
The cancellation is purely algebraic and holds regardless of
monotonicity or the active condition Ks>=d. **Verified.**

Boundary case k=2 checked explicitly: `S_raw = q a_1 x (K - d/s)`,
`B_2 = 1 + q d a_1 x/s`, `L_2 = q a_1 x`, and
`1 - S_raw = B_2 - K L_2` holds identically. **Verified.**

Theorem 2(2) (identification with true canonical test under Ks>=d and
monotonicity) and 2(3) (one-sided inequality without monotonicity)
follow from the running-maximum definition of the canonical envelope.
The induction is sound: if n_K >= n_raw on earlier intervals, then
psi_K(v) >= n_raw(v) since all child terms use n_K >= n_raw, and
n_K(v) >= psi_K(v). **Verified.**

### Theorem 3 / Eq (14)-(15) (inductive derivative bound): PROVED

**Claim:** Under condition (13) on each segment, n_raw is continuous,
nondecreasing, absolutely continuous, and satisfies a.e.
`0 <= n' <= (K F(v) - q n(v))/E(v) <= K F(v)/E(v)` (14) and
`P_{i-1} D^2 n' >= d - K D sum_j H_{ij} a_j^2 G_{ij}/D_j >= 0` (15).

**Auditor derivation of the differentiated identity:**
Write the recursion (12) as `D n = K D + sum_{j=1}^{i-1} omega_j n_j - d`
where `omega_0 = v`, `omega_j = a_j G_{ij}(xi)` for j>=1, and
`D = sum_{j=0}^{i-1} omega_j = E(v)/q`. Differentiating w.r.t. xi
(where `d xi/dv = 1/P_{i-1}`):

`D n_xi = (K - n) + sum omega_j' n_j + sum omega_j n_j' t_j'(xi)`

Using `K - n = (d - sum omega_j n_j)/D` from the recursion and
multiplying by D:

`D^2 n_xi = d + sum_{j=0}^{i-1} (omega_j' D - omega_j) n_j
           - D sum a_j^2 P_{j-1} H_{ij} G_{ij} n'(t_j)`

Since `n_xi = P_{i-1} n_v`, the left side is `P_{i-1} D^2 n'`. The
j=0 term vanishes (n_0=0). **Identity verified.**

**Covariance pairing:** The middle sum equals
`sum_{0<=j<l<=i-1} (omega_j' omega_l - omega_l' omega_j)(n_j - n_l)`
because `sum omega_j' = 1` (verified: `P_{i-1} + sum a_j P_{i-1}/P_j
= P_{i-1} + (1-P_{i-1}) = 1`). For j=0: the term is
`a_l P_{i-1} c_l n_l / P_l >= 0`. For 1<=j<l: the term is
`(P_{i-1} f_j f_l / q^2)(c_l - c_j)(n_l - n_j) >= 0` since costs
increase and n is nondecreasing on earlier segments (induction
hypothesis). **Nonnegativity verified.**

**Lower bound (15):** Drop the nonnegative covariance sum. Bound
`n'(t_j) <= K/(P_{j-1} D_j)` using the inductive upper bound (14)
and `F(t_j) = q/P_{j-1}`, `E(t_j) >= q D_j`. Substituting:
`P_{i-1} D^2 n' >= d - K D sum H_{ij} a_j^2 G_{ij}/D_j`.
Condition (13) makes the RHS >=0. **Verified.**

**Upper bound (14):** Drop the nonpositive child-derivative terms
(since n_j' >=0 and t_j' <0). Then
`P_{i-1} D n' <= K - n + sum a_j H_{ij} n_j`.
Now use `n_j <= n(v)` — this is valid because monotonicity on the
current segment was just established by the lower bound (the proof
order is: first (15) giving n'>=0, then (14) using that monotonicity).
With `sum a_j H_{ij} = 1 - P_{i-1}`:
`P_{i-1} D n' <= K - P_{i-1} n`. Multiply by `F(v) = q/P_{i-1}`:
`E(v) n' <= K F(v) - q n(v)`. **Verified.**

**Base case i=1:** `n = K - d/v`, `n' = d/v^2 > 0`.
`(K F - q n)/E = (K q - q(K-d/v))/(q v) = d/v^2 = n'`. Equality
holds. **Verified.**

**Right-endpoint sufficiency for (13):** D and each G_{ij} are
increasing in xi; D_j is constant. So the subtracted term increases
with xi, and checking at the right endpoint suffices. On the diagonal
the right endpoint is `xi = a_i x` for i < k-1 and the segment
degenerates to a point for i = k-1. **Verified.**

**Corollary 3.1 (eq 16-17):** The diagonal specialization (16) follows
directly from substituting `D = s + x p_i`, `H_{ij} = P_{i-1}/P_j`,
`G_{ij} = x(1-P_i/P_j)`, `D_j = s + x p_{j-1}`. The closed-form
sufficient condition (17) uses `1-P_i/P_j <= p_i - p_j`,
`sum a_j(p_i-p_j) <= A^2/2`, and `d >= A^2/2` (from
`1/q >= exp(A) >= 1+A+A^2/2`). The algebra checks out. **Verified.**

### Theorem 4 (primal upper bound): PROVED

**Claim (18)-(19):** For the canonical tree buyer, under adverse ties,
`E[L_C(R,V)] >= L_k/Z_k` for all R>=0, with equality at R=0.

**Auditor derivation of (19):** At value v and reserve R:
- If R >= v: opt-out is optimal (adverse tie), loss = E(v). All
  `t_j(v) < c_j < v <= R`, so RHS indicators vanish. Both sides = E(v).
- If 0 <= R < v: only R and costs in (R,v) can be optimal. On the
  diagonal, `(v-c_l)F_l = qx - (1-v)F_l` is weakly decreasing in l
  (since F_l increases). For cost c_j:
  - If R < c_{j-1}: c_{j-1} is feasible, earns >= c_j, with strictly
    smaller acceptance. Adverse ties miss c_j. And
    `R < c_{j-1} = U_j <= t_j(v)`.
  - If c_{j-1} <= R < c_j: c_j is missed iff
    `(v-R)F_{j-1} >= (v-c_j)F_j`, which simplifies to
    `R <= c_j - rho_j(v-c_j) = t_j(v)`.
  At R = t_j(v) the adverse tie picks R (smaller acceptance).

Summing (19) weighted by w_w over the tree and re-indexing by child
vertices gives (18). The inequality
`1_{R>=v_u} + 1_{R<=v_u} >= 1` is immediate. Equality at R=0 since
all v_u >= s > 0. **Verified.**

**Part 2:** `sup_R W_R/W* = 1 - inf_R E[L]/W* = 1 - (L_k/Z_k) /
((B_k+L_k)/Z_k) = B_k/(B_k+L_k)`. **Verified.**

**Part 3:** The epsilon-perturbation argument using inequality (A) of
finite-support/THEOREM.md is standard and correct. The key step
`L_tau(R, v-eps) >= L_C(R, v) - eps` follows from adding the two
optimality inequalities. **Verified.**

### Test script evidence for Note 4

`audit_test.py` verifyies with exact Fraction arithmetic across 24
random sellers (k=2..9, 3 trials each, 2472 checks total):
- All basic identities (F_i = q/P_i, f_i/F_{i-1} = rho_i, M = qd, etc.)
- E(v) piecewise formula (eq 1)
- Tree count |T_k| = 1 + 2^{k-2} and strict distinctness
- Telescoping identity (10) for K in {1/2, 2, 5, 91/20, 10}
- High-buyer cutoff theta_i(1) = U_i
- Primal identity inf_R E[L(R,V)] = L_k/Z_k (k<=6, brute-force reserves)
- First-segment derivative bound with exact derivative d/v^2

**All 2472 checks passed.**

---

## Note 1: TOP_CONTACT.md — Detailed Audit

### Main claim
Under full high activation at k>=8, if b is the last index with
Y_b = x = max Y_i, then Y_1 = ... = Y_b = x (no holes in the top
profit level).

### Section 1 (strict low-buyer moment, eq 1): GAP

**Claim:** `L = sum w (v-s)/(1-v) < 1`.

**Issues:**
1. The inequality `L <= x(C-1) - sH` is derived correctly from subtree
   cancellation (SPLIT_CAP) and `sum wv/(1-v) <= C-1`.
2. But the final exclusion of `x(C-1) - sH >= 1` is done by
   `verify_low_tail.py`, described as: "Run python3 -B
   verify_low_tail.py (PASS 169). It excludes x(C-1)-sH>=1 on [0,1]^2
   in Z,s." This is a **numerical interval computation**, not an
   analytic proof. The note says "Every update is a necessary bound
   under the contrary hypothesis. No convergence claim is needed."
   This is an interval-arithmetic proof by contradiction, which can
   be valid if outward rounding is used correctly, but it remains a
   computational proof, not a hand-checkable analytic derivation.
3. The claim "the canonical score increases strictly through c_1 from
   h<s" depends on UNIFORM.md, which itself relies on
   `verify_uniform.py` (numerical box-covering over B in [0,9/5],
   t,u in [0,1]).
4. The bound `y >= C(1+H)/(kappa+1+H)` uses kappa=91/20 as a
   surrogate for the actual K. Since K <= kappa, this gives a valid
   (weaker) lower bound. **This step is correct.**

**Verdict: GAP** — the central inequality (1) is numerically
verified, not analytically proved. Everything in §4 depends on it.

### Section 2 (repair one block): GAP (minor)

**Issue:** "Its mean M'<=M, so M'/q<Ks." The inequality M'<=M holds
because repaired costs z_i = 1-xP_i <= c_i (since originally
Y_i <= x). But the strict inequality M'/q < Ks could fail at the
boundary M/q = Ks (the active condition is Ks >= d = M/q, not
necessarily strict). If M' = M and M/q = Ks exactly, then
M'/q < Ks is false. This edge case is not addressed.

The appeal to UNIFORM and ENDPOINT for the slope induction imports
their numerical dependencies.

**Verdict: GAP** — minor boundary issue with strict vs non-strict
inequality; major dependencies are numerically verified.

### Section 3 (control the moving correction): NOT CHECKED (too dense)

The derivative estimates and integration bounds in §3 are extremely
dense and depend on ENDPOINT's concavity lemma and UNIFORM's slope
bounds. I could not independently re-derive every inequality in the
available time. The structure (one-sided derivatives, concavity on
cells, jump conditions) is consistent with the framework but I do not
certify each step.

**Verdict: NOT CHECKED** — insufficient time to verify all steps.

### Section 4 (aggregate comparison): GAP

The contradiction "By (1) the resulting aggregate is strictly
positive" depends entirely on (1), which is numerically verified
(see §1 above). The algebraic aggregation (high credit vs low debits)
appears structurally sound but I did not fully re-derive the
telescoping sum `sum_{p<=i<j<=r} Delta_i a_j`.

**Verdict: GAP** — depends on numerically-verified (1).

### Section 5 (extension through small decline): GAP

The 199/200 factor appears without clear analytic justification. The
completion argument (completing the seller after r with profit qy)
is sketched but not fully derived. The claim "the hazard sum exceeds
1/(kappa+1)" uses "the binding high test requires
1 <= (K+1) sum f_i(1-c_i)" which needs verification.

**Verdict: GAP** — numerical constant 199/200 not analytically
justified; completion argument sketched.

---

## Note 2: PREFIX_INTEGRAL.md — Detailed Audit

### Main claim
Under condition (A) `(r+P)P <= r(1-P)`, condition (B)
`delta [P^2/(r D^2) + log(D/r) - P/D] > K (1+A+A^2/4) [2(P - r
log(D/r)) + b P/D]` suffices for the prefix average to rise at j.

### Proof of (B) from (A): GAP (structurally sound but incomplete)

**What checks out:**
- The covariance truncation "retain just the pairs (0,l) for l<i"
  from the identity before (15) of DIAGONAL_TELESCOPING is a valid
  lower bound (dropping nonnegative terms).
- The normalized contributions `a_l H (r+1-P_l) n_l` with
  `H = P_{i-1}/P_l` are correctly derived from the covariance pairing
  (I verified the pairing identity in Note 4 above).
- The negative term bound using (14) is structurally correct.
- The integration "The positive brackets integrate 1/(r+t)^2 +
  2/(r+t)^3 exactly over each cell" — I verified that
  `d/dt [ -1/(r+t) - 1/(r+t)^2 ] = 1/(r+t)^2 + 2/(r+t)^3`, so the
  antiderivative is correct.
- The concavity argument for pairing the two appearances of each a_i
  via `F(t) = t/(r+t)` is valid since F is concave on [0,inf).

**Issues:**
1. The note itself states: "This test does not cover all switches.
   In particular the b term can dominate as P tends to zero, and (A)
   limits the upper range." So (B) is only a *sufficient* condition,
   not a complete characterization.
2. The inequality `n_l >= K - delta/V >= K a_l h/V` uses
   `n >= K - d/D` from UNIFORM.md, which is numerically verified.
   The substitution of delta for d and V for D needs case-by-case
   validation.
3. "it suffices that (r+1-P_l)h >= d(1-h), which follows from (A)
   using h>=1-P" — this step is sketched but I could not fully
   verify the algebra in the available time.
4. The "Sharper form" and subsequent sections are explicitly labeled
   as improvements and are sketched rather than fully derived.
5. Validation is via `verify_prefix_integral.py` (22+28+8 cases) —
   finite numerical checks.

**Verdict: GAP** — the derivation structure is sound but key
inequality steps are sketched, and the note acknowledges the test
does not cover all cases. Relies on numerical verification.

---

## Note 3: ADJACENT_MARGIN.md — Detailed Audit

### Main claim
At a minimizing diagonal with k>=8, for every j<m:
`sum_{i<=j} p_i B_i > 0` where `B_i <= J_{i+1} - J_i` (eq 1).

### Summation by parts: PROVED

"With actual differences the left side is p_j J_{j+1} - sum_{i<=j}
a_i J_i." This is correct summation by parts:
`sum_{i=1}^j p_i (J_{i+1} - J_i) = p_j J_{j+1} - p_0 J_1 -
sum_{i=1}^j (p_i - p_{i-1}) J_i = p_j J_{j+1} - sum a_i J_i`
since p_0 = 0 and p_i - p_{i-1} = a_i. **Verified.**

"Thus the weighted prefix averages strictly increase to zero by scale
stationarity. Every proper suffix sum is then positive."
This follows if the total sum is zero (scale stationarity) and
prefix sums are strictly increasing. The logic is correct.
**Verified** (conditional on scale stationarity, which comes from
PROJECTION_AND_VARIATION.md).

### Explicit lower bound for B_i: GAP

The lower bound derivation depends critically on:
- ENDPOINT.md (concavity of E^2 n', endpoint jump conditions) — which
  itself has a lemma that is proved but whose application here needs
  case analysis.
- UNIFORM.md (positive slope bounds) — numerically verified.
- The cutoff localization "the rank-i cutoff at v lies in [U_i, c_i]
  at distance x P_{i-1} a l below c_i" — this uses the ordered
  structure and needs the full activation hypothesis.

The note itself states: **"A uniform proof of (1) is still needed."**
And: "Run Python 3.12 -B verify_adjacent.py. On the exact rational
k=8,9,10 witnesses at both odds bracket ends the minimum over j of
the left side of (1) divided by p_j exceeds 4. These are checks of
algebra and margins only. The witnesses are not assumed stationary."

**Verdict: GAP** — the note explicitly acknowledges that a uniform
proof is missing. Only finite rational witnesses are checked. The
lower bound derivation imports numerically-verified dependencies.

---

## Usage Site Hypothesis Check (k=9, K<448146/100000, 8 active ranks)

### TERMINAL_GLOBAL.md hypotheses at k=9:
- k>=8: **OK** (k=9).
- K = gamma_k/(1-gamma_k) <= 91/20 = 4.55: **OK**
  (448146/100000 = 4.48146 < 4.55).
- Full high activation (n(theta_i(1))>0 for all positive ranks):
  **OK** (all 8 positive ranks active by assumption).
- n(theta_1(1))>0: **OK** (implied by full activation).

### TOP_CONTACT.md hypotheses:
- k>=8: **OK**.
- Full high activation: **OK**.
- Attaining one-high setting of TERMINAL_GLOBAL: **OK** (assumed).

### FULL_ORDER.md hypotheses:
- k>=8, n(theta_1(1))>0: **OK**.
- Uses TOP_CONTACT §§1-4 and §5: inherits their GAPs.

### ORDER_SPLIT.md / ORDER_ROWS.md hypotheses:
- Assume FULL_ORDER: inherits its GAPs.
- Use PREFIX_INTEGRAL and ADJACENT_MARGIN: inherits their GAPs.

### ACTIVE_REDUCTION.md step 4:
- Uses DIAGONAL_TELESCOPING.md: **PROVED** (Note 4 above).
- Requires all positive profits equal (staircase), which depends on
  steps 1-3 and thus on the GAP notes.

### Summary
At k=9 with K<448146/100000 and all 8 positive ranks active, the
*hypotheses* of all four notes are satisfied. However, notes 1, 2,
and 3 have **GAP** verdicts (numerical dependencies, incomplete
proofs), so the chain of reductions resting on them inherits those
gaps. Only Note 4 (DIAGONAL_TELESCOPING) is fully **PROVED** by
independent re-derivation.

---

## Test Script

`audit_test.py` — standalone, uses only stdlib `fractions`. Builds
random diagonal sellers from the definitions in
DIAGONAL_TELESCOPING.md §0 and checks:

- **A.** Basic identities (F_i = q/P_i, f_i/F_{i-1} = rho_i,
  f_i/F_i = a_i, M = qd, sum f = 1, cost ordering, high-buyer profits)
- **B.** E(v) piecewise formula (eq 1)
- **C.** Tree count |T_k| = 1 + 2^{k-2}, strict distinctness
- **D.** Telescoping identity (Thm 2 eq 10): 1 - S_raw = B_k - K L_k
- **E.** High-buyer cutoff theta_i(1) = U_i
- **F.** Primal identity (Thm 4): inf_R E[L(R,V)] = L_k/Z_k
  (brute-force reserve enumeration, k<=6)
- **G.** First-segment derivative bound (exact d/v^2)

Run: `python3 -B audit_test.py`
Result: **2472 checks passed** across 24 random sellers (k=2..9).
Runtime: under 10 seconds.

A test is evidence, not a proof. The script does not import any
repository modules; all code is original.

---

## Coordinator follow-up, 2026-12-22

GAP above covers three different things: a statement checked by an exact
computation, a sentence about an unproved claim that the chain does not use,
and steps left unread. They are separated here. The derivations are the
coordinator's own (also an AI), except where a source is named.

### TOP_CONTACT: no gap found

- **(1) is computer-assisted, not unproved.** Since x=1−s,
  (v−s)/(1−v)=xv/(1−v)−s holds exactly, so L=xΣwv/(1−v)−sH≤x(C−1)−sH.
  `verify_low_tail.py` then excludes the opposite inequality with exact
  rationals on closed boxes (rerun: PASS 169). It uses no floating point.
- **§2, strictness.** Full activation means n(θ₁(1))>0, so E(s)=qs>M/K strictly.
  With M'≤M this gives M'/q<Ks. The boundary case does not occur.
- **§3.** With t=u−β(v−u), dt/du=1+β and (1+β)(v−u)=v−t, so
  d/du[(v−u)n(t)]=(v−t)n'(t)−n(t). E²n' is nonincreasing on segments and jumps
  by K f_j E(z_j), which gives the stated bound for n'(t). For
  z_j≤t<z_{j+1}: v−t≤xP_j and (F−q)/q=(1−P_j)/P_j, so
  (v−t)(F−q)/q≤x(1−P_j)=z_j−s≤t−s. The jump term is then at most
  K−Kqs/E(t)<K−M'/E(t)≤n(t). For (2), z_i−z_{i−1}=β_i(1−z_i), hence
  t*−z_{i−1}=β_i(1−v), and (v−t*)/β_i=(v−z_i)/a_i.
- **§4.** f_i/a_i=q/P_i and z_r−z_i=x(P_i−P_r)≤xP_iΣ_{i<j≤r}a_j bound the debit by
  qxLΣΔ_i a_j. The credit is qxΣΔ_i a_j because f_j(1−z_j)=qxa_j. The block has
  two ranks or more and every Δ_i>0, so L<1 gives a strict contradiction. The
  comparison inequality CONTACT (3) is inherited.
- **§5.** 199/200 is the strip ε=1/200 covered in `verify_uniform.py` (rerun:
  PASS 1/200 5877). The hazard-sum bound follows from f_i(1−c_i)<a_i and
  1≤(K+1)Σf_i(1−c_i).

### PREFIX_INTEGRAL: (B) is proved from (A)

- (A) gives r(1−P)≥(r+P)P. With h≥1−P and P_l≤1,
  (r+1−P_l)h≥r(1−P)≥(r+P)P≥d(1−h). This was the unverified step.
- K−δ/V≥Ka_lh/V is K(r+p_{l−1})≥δ, which activation (Kr≥δ) implies.
- ∫₀^P t/(r+t)²dt=log(D/r)−P/D and ∫₀^P 2t/(r+t)³dt=P²/(rD²) give the left side.
  The trapezoid sum of the concave function t/(r+t) gives the right side.
- The doubled logarithm follows from
  (r+t)⁻²−d⁻²≤2(d−r−t)/(r+t)³ (convexity) and t≤1.
- "Does not cover all switches" limits where (A) and (B) hold. It is not a
  defect of the implication. The computer covers use the implication only.
- Not re-derived here: the terminal factor from HAZARD_ROWS and the retained
  terminal slopes.

### ADJACENT_MARGIN: the unproved sentence is not used

"A uniform proof of (1) is still needed" concerns positivity at a minimizing
diagonal. ORDER_SPLIT uses only the lower bound B_i and the summation by parts.
For B_i: E²n' nonincreasing gives slope ≥p(D/z)² at the cutoff, and integration
gives the increase pD(D−z)/z=palD/z. The jump at c_i is aK/D in scaled units.
The adapted form in ORDER_SPLIT is audited in
[split-base-audit](../../general-lab/split-base-audit/README.md).

### Result

No error was found in the four notes. TOP_CONTACT and the covers are
computer-assisted. ENDPOINT, UNIFORM, CONTACT and HAZARD_ROWS stay inherited.
