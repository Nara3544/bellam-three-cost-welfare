# Adversarial audit of self-bound/README.md section 2

**Scope.** Independent mathematical audit of bounds (1), (2), (3) in
`../self-bound/README.md` section 2, plus the supporting claims (child-score
bound, monotonicity of the comparison X(v), cost-lowering rate, low-charge
identity, debit).  All numerical tests use an **independent** exact-rational
engine (`independent_engine.py`) written from the definitions in
`finite-support/THEOREM.md` and `nine-lab/general-inactive-transfer/README.md`
§1 — `canonical_k.py` is **not** imported.  Finite tests are evidence, not
proof.

**Verdict summary.** All six audit items are PROVED or CONDITIONAL on
analytical grounds (details below).  **Major infrastructure finding:** the
monotonicity shortcut in `canonical_k.py` (and in this audit's independent
engine, which initially shared the same logic) has a child-skip bug that can
cause n_K to be UNDERESTIMATED for some sellers.  This affects the
reliability of ALL numerical verification in the repo that uses
`canonical_k.py`, including `self-bound/verify_bound.py`.  See section
"Engine bug finding" below.

---

## Coordinator follow-up on the engine finding, 2026-12-22

The defect is confirmed. An engine-free grid lower bound exceeds the old
engine's upper endpoint on the seller below. The rule used was t ≤ d/K; the
exact condition for n_K(t)=0 is E(t) ≤ M/K, which is stronger once t>c_1.

- `../../breaker/canonical_k.py` (exact and floating versions) and the copied
  rule in `../uniform-variation/` are fixed.
  `../../breaker/verify_engine_skip.py` fails on the old engine and passes now.
- The old engine was instrumented to count wrong skips and changed decisions.
  In 21 verifiers that import it, wrong skips occurred in none, apart from
  seeds 3 and 6 of `self-bound/verify_bound.py` (5 and 6), where no decision
  changed. All 21 also pass with the fixed engine (seed 1 for that script).
- So the statement below that all repository checks are affected is too broad.
  Exploratory searches in `wave3/teamC_breaker` and some in `breaker` were not
  measured to completion.
- The numerical runs of this audit used the old rule by default
  (`USE_BUGGY_SKIP`). They remain weak evidence. The proofs do not use them.

## Engine bug finding (major)

**Bug.** In `canonical_k.py`'s `_prove_psi_nondecreasing` (and equivalently
in this audit's `independent_engine.py`), the monotonicity shortcut skips a
child i when `theta_i(uL) <= v_act` where `v_act = d/K`.  But n_K(t) is zero
only for `t <= min(c_1, d/K)`: for `t` in `(c_1, d/K)` the canonical
recursion through the child's own children can make n_K(t) > 0.  The correct
skip threshold is `min(c_1, v_act)`.

**Consequence.** When `c_1 < v_act` (common) and a child's theta lies in
`(c_1, v_act)`, the shortcut incorrectly skips that child's derivative
contribution.  This can falsely prove psi nondecreasing on a segment where
psi actually has an interior local maximum.  The branch-and-bound then
evaluates psi only at the right endpoint, missing the interior maximum and
UNDERESTIMATING n_K.

**Concrete example** (k=5, K=5.7):
```
c = [0, 0.08696, 0.39130, 0.69565, 0.82609]
f = [0.23529, 0.20588, 0.23529, 0.05882, 0.26471]
```
- c_1 = 0.0870, v_act = d/K = 0.2756, so c_1 < v_act.
- True n_K (brute-force running max of psi on a fine grid):
  n_K(0.6880) = 4.92503, n_K(0.6886) = 4.92503 (running max persists)
- Engine (both this audit's and canonical_k.py):
  n_K(0.6880) = 4.92503, n_K(0.6886) = 4.92503 → 4.92497 (DECREASES)
- The engine's n_K is non-monotone, contradicting the running-max
  definition in finite-support/THEOREM.md eq. (C) ("Its nonnegative running
  maximum N is continuous and nondecreasing").
- Root score at theta_4(1)=0.7635: engine gives 4.92417, brute-force
  running max gives approx 4.93147 (difference 7.3e-03).

**Impact on this audit.** The engine underestimates n_K, so:
- Bound (1) `N_i(U_i-w) <= K D_i - m' + low_i`: underestimated N_i makes
  the LHS smaller, so the engine's PASS could be a false pass.
- Item 1 (child score <= N_i): both sides underestimated; comparison
  unreliable.
- The analytical proofs of all six items are INDEPENDENT of the engine and
  remain valid.  The numerical evidence should be treated as suggestive
  only.

**Impact on the repo.** `self-bound/verify_bound.py` imports
`canonical_k.py` and uses `ExactCanonicalEnv.n_interval` for all score
computations.  If any of its random sellers trigger the bug (c_1 < v_act
with an interior psi maximum below the root cutoff), its PASS results are
unreliable.  The staircase benchmarks (k=3..7) pass with exact score 1,
suggesting the bug does not manifest for equal-profit diagonal sellers
(where psi may be monotone on each segment).  A fix to canonical_k.py is
recommended: change the skip condition from `t_hi <= self.v_act` to
`t_hi <= min(self.s.c[1], self.v_act)` in `_prove_psi_nondecreasing`.

**Verification of the bug.** The audit's engine has a flag
`USE_BUGGY_SKIP` (default True, matching canonical_k.py).  Setting it to
False uses the correct threshold `min(c_1, v_act)`; the engine then becomes
much slower (the loose interval bound requires many more subdivisions
without the incorrectly-firing shortcut), confirming the shortcut was
falsely firing before the fix.

---

## Item 1: Child scores at v <= theta_{j+i}(1) are at most N_i

**Verdict: PROVED** (analytically), supported by exact tests.

**Claim.** Fix a live target i, N_i = n_K(theta_{j+i}(1)) > 0.  For any
v <= theta_{j+i}(1), every child score n_K(theta_l(v)) <= N_i.  A low child
(l <= j) also satisfies theta_l(v) < c_l, so its score <= min(kappa_l, N_i).

**Proof.**
- theta_l(v) < v whenever the threshold is defined and positive: from the
  adverse-tie threshold formula, theta_l(v) = v - B_l(v)/F_{r_l} with
  B_l(v) > 0 (some cost below v has positive profit) and F_{r_l} > 0.
  When r_l = -1, theta_l(v) = 0 and n_K(0) = 0 <= N_i.
- For v <= c_1 there are no children (the recursion reduces to
  n_K(v) = max(0, K - M/(q v))), so the claim is vacuously true.
- Since theta_l(v) < v <= theta_{j+i}(1) and n_K is a nonnegative running
  maximum (hence nondecreasing), n_K(theta_l(v)) <= n_K(theta_{j+i}(1)) = N_i.
  Zero and negative raw scores are handled by the positive part: n_K >= 0
  always, and N_i > 0 by hypothesis.
- For a low child l <= j: theta_l(v) in [c_{r_l}, c_{r_l+1}) with r_l < l,
  so theta_l(v) < c_{r_l+1} <= c_l.  By monotonicity,
  n_K(theta_l(v)) <= n_K(c_l) <= kappa_l (inherited AM-GM bound).
  Combined with the above: n_K(theta_l(v)) <= min(kappa_l, N_i).

**Numerical evidence (caveated by engine bug).** `audit_bounds.py` checks
every child score at all grid points, cost values, and subinterval endpoints
below each live target cutoff, across ~200 sellers.  Worst observed slack
was +9.0e-03 — always nonnegative IN THE ENGINE'S APPROXIMATION.  Because
the engine can underestimate n_K (see Engine bug finding), these results are
suggestive only; the analytical proof above is the primary verdict.

**Caveat.** The maximising argument v for n_K(theta_{j+i}(1)) can be
strictly below theta_{j+i}(1) (the running max may be attained earlier).
This does not affect the bound: the child-score inequality holds at every
v <= theta_{j+i}(1), hence at the maximiser whatever it is.

---

## Item 2: The low coefficient kappa_l = T j (1 - t_l^(-1/j))_+

**Verdict: CONDITIONAL** — depends on the inherited block alignment and
the inherited AM-GM bound from six-cost INACTIVE §2 / MAP_R5 §11.

**Claim.** n_K(c_l) <= kappa_l = T j (1 - t_l^(-1/j))_+ with
t_l = T A c_l / m', A = 1 - w/s, m' = M'/q.

**Derivation check** (following six-cost INACTIVE §2):
1. Build a majorant H by replacing each low shading cutoff theta_l(v) by
   c_l itself in the raw recursion (valid since theta_l(v) < c_l and n_K is
   nondecreasing).  H is nondecreasing by the pairwise derivative formula
   for ordered coefficients.
2. On each cost step, H(v) - H(u) <= K[1 - E(u)/E(v)].  Padding the at-most-l
   pieces to j pieces (repeats allowed) and taking the product of ratios:
   AM-GM gives H(c_l) <= jK[1 - (M/(K E(c_l)))^{1/j}].
3. Convexity of E with E(0) = 0 gives E(c_l)/c_l <= E(s)/s.  The block
   alignment gives c_j <= s < c_{j+1}, so E(s) = q(s-w) and E(s)/s = qA.
   Hence E(c_l) <= q A c_l.
4. Substituting: n_K(c_l) <= jK[1 - (M/(K q A c_l))^{1/j}]_+.
5. M' <= M (alignment only lowers prices) makes the bound larger — valid.
   K -> T >= K: the bound jK[1-(c/K)^{1/j}] is increasing in K for K >= c
   (derivative 1 - (1-1/j)(c/K)^{1/j} > 0), so T >= K gives a valid weaker
   bound.  With t_l = T A c_l/m' and m' = M'/q this is exactly kappa_l.

**Specific sub-questions:**
- **A = 1-w/s vs true conditional mass at zero.**  A is not the conditional
  mass at zero; it is the secant slope E(s)/(q s) = 1 - w/s.  Convexity of E
  with E(0)=0 justifies E(c_l)/c_l <= E(s)/s = qA.  Using the true F(0)=f_0
  instead would give a different (not obviously valid) bound.  The use of A
  is correct **conditional on the block alignment** giving E(s) = q(s-w).
- **Aligned mean m' <= m.**  Valid: alignment only lowers live costs, so
  M' <= M, and the AM-GM bound is decreasing in M, so replacing M by M'
  weakens (enlarges) the bound.  PROVED.
- **K replaced by T >= K.**  Valid: the bound is increasing in K (shown
  above).  PROVED.
- **Is inactivity of the j ranks at the root needed?**  For the AM-GM
  mechanics themselves, only the *count* j of low costs matters (the padding
  step uses j pieces).  However, inactivity IS needed indirectly: the block
  alignment (c_j <= s < c_{j+1}, hence E(s) = q(s-w)) depends on rank j
  ending a block, which follows from rank j inactive and rank j+1 live.
  Without inactivity, s = theta_{j+1}(1) might not satisfy E(s) = q(s-w),
  and A = 1-w/s would not be the correct secant slope.  So: CONDITIONAL on
  the block alignment (inherited from six-cost INACTIVE §1 / MAP_R5 §11).

**Numerical evidence.** The audit verifies n_K(c_l) <= kappa_l indirectly
through bound (1) (which uses kappa_l).  Direct verification of the AM-GM
bound itself is inherited from six-cost INACTIVE §2 and not re-proved here.

---

## Item 3: X(v) is nondecreasing with ordered coefficients

**Verdict: PROVED** (analytically), supported by exact tests.

**Claim.** X(v) = [sum_low g_l min(kappa_l,N_i) + N_i sum_live g_r - M]/E(v)
is nondecreasing in v, where g_l = f_l(v-c_l)_+.

**Proof.**
- **Ordering of coefficients.**  kappa_l = T j (1 - t_l^(-1/j))_+ with
  t_l = T A c_l/m' is nondecreasing in c_l (t_l increases, t_l^(-1/j)
  decreases).  Hence min(kappa_l, N_i) is nondecreasing in l.  The full
  coefficient sequence is
    0 (at c_0) <= min(kappa_1,N_i) <= ... <= min(kappa_j,N_i) <= N_i (live).
  The last inequality is trivial (min <= N_i).  When kappa_l > N_i for some
  low l, min(kappa_l,N_i) = N_i and the sequence is flat there — still
  nondecreasing.  (37 such kappa_l > N_i cases were found and tested.)
- **Monotonicity of the weighted average.**  For ordered coefficients
  a_l and weights w_l(v) = f_l(v-c_l)_+, the average sum w_l a_l / sum w_l
  is nondecreasing in v.  This is the pairwise derivative formula: the
  derivative numerator is sum_{i<l} f_i f_l (c_l - c_i)(a_l - a_i) >= 0.
  At a cost crossing v = c_l, the new term enters with zero weight and
  coefficient a_l >= all previous coefficients, so the average cannot
  decrease.  This holds regardless of the sign of X.
- **The -M/E(v) term** is increasing in v since E(v) is nondecreasing and
  M > 0.

**Numerical evidence (caveated).** `audit_bounds.py` samples X(v) at 40+
points per live target.  Worst observed difference was +7.1e-05 — always
nonnegative in the engine's approximation.  Note: X(v) uses the engine's
n_K only through the coefficients min(kappa_l, N_i) and N_i; the
monotonicity of X itself is purely algebraic (ordered coefficients) and
does not depend on the engine.

---

## Item 4: Lowering live costs to aligned costs

**Verdict: PROVED** (analytically), supported by exact tests.

**Claim.** Lowering a live cost c_r changes X at rate f_r(N_i+1-X)/E >= 0.

**Proof.**  X = Num/E with Num = sum_l g_l a_l - M.  Lowering c_r by delta:
- dNum/dc_r = -f_r a_r - f_r (the second term from dM/dc_r = f_r, since
  M = sum f_l c_l and Num contains -M)
- dE/dc_r = -f_r
- dX/dc_r = [(-f_r a_r - f_r)E - Num(-f_r)]/E^2 = f_r(Num - (a_r+1)E)/E^2
         = f_r(X - a_r - 1)/E
- For live r, a_r = N_i: dX/dc_r = f_r(X - N_i - 1)/E.
- Since all coefficients are <= N_i and M > 0, X <= N_i - M/E < N_i, so
  X - N_i - 1 < 0.  Lowering c_r (dc_r < 0) gives dX > 0.
- Rate per unit decrease: f_r(N_i + 1 - X)/E > 0.  **The +1 comes from the
  mean reduction** dM = f_r dc_r; it is not a typo.

**Specific sub-questions:**
- **Masses fixed.**  Yes: alignment changes only costs, not masses f_r.
  The audit reconstructs the perturbed seller with identical masses.
- **No live cost with index >= i below U_i before or after.**  Before:
  c_{j+r} >= c_{j+i} > U_i for r >= i (since U_i < C_i <= c_{j+i} from the
  block alignment).  After: C_r >= C_i > U_i for r >= i (aligned costs are
  strictly increasing and C_i = 1 - P_i Y_i > 1 - P_{i-1} Y_i = U_i because
  (1-a_i)Y_i < Y_i).  Verified numerically (`live_below_ok`).
- **Order of moves.**  The README moves v to U_i first (X increases by
  monotonicity in v), then lowers costs (X increases by the rate above).
  Both operations are monotone in the same direction and act on independent
  axes (v vs costs), so the order does not affect the final inequality.
  The reverse order (costs first, then v) is also valid but requires care:
  lowering a cost above the current v has no immediate effect on X(v).

**Numerical evidence.** `audit_bounds.py` perturbs each live cost downward
by a small exact delta, rebuilds the seller with unchanged masses, and
checks X_new >= X_old.  Worst observed change was +4.1e-05 (seed 42) —
always nonnegative.  The rate formula f_r(N_i+1-X)/E was verified
analytically (above); the finite-delta numerical rate converges to it as
delta -> 0.

---

## Item 5: Solving for N_i, identity (2), lambda, debit, t range, ceiling

**Verdict: PROVED** (analytically), supported by exact tests.

**Solving for N_i.**  At v = U_i with aligned costs, all low costs are
present (U_i >= s > c_j) and aligned live costs C_r for r < i are below U_i
while C_r for r >= i are above U_i.  The comparison gives
  N_i <= K + X_aligned(U_i)
        = K + [q sum_low p_l(U_i-c_l)min(kappa_l,N_i) + q G_i N_i - M']/(q D_i).
Using D_i - G_i = U_i - w (identity: D_i - G_i = (1-Y_i+S_i-w) -
(S_i-Y_i+P_{i-1}Y_i) = 1 - w - P_{i-1}Y_i = U_i - w) and solving:
  N_i (U_i - w) <= K D_i - m' + sum_low p_l(U_i-c_l)min(kappa_l,N_i)
                <= K D_i - m' + low_i          (since min <= kappa_l).  (1)

**Identity (2).**  With lambda_l = p_l c_l/w (so sum lambda_l = 1),
z_i = T A U_i/m', t_l = T A c_l/m':
  p_l(U_i-c_l)kappa_l = (lambda_l w/c_l)(U_i-c_l) * T j(1-t_l^(-1/j))_+
    = lambda_l w * (U_i/c_l - 1) * T j(1-t_l^(-1/j))_+
    = lambda_l w * (z_i/t_l - 1) * T j(1-t_l^(-1/j))_+
    = T w lambda_l * (z_i-t_l)/t_l * j(1-t_l^(-1/j))_+
    = T w lambda_l phi_i(t_l).
Summing over l gives (2) exactly.  **Verified algebraically.**

**lambda common to all i.**  lambda_l = p_l c_l/w depends only on low
masses and costs, not on the live target i.  PROVED.

**Linearity in lambda.**  sum_i W_i beta_i = sum_i W_i[T D_i - m']/(U_i-w)
  + T w sum_l lambda_l sum_i W_i phi_i(t_l)/(U_i-w).
This is linear in lambda_l, so the maximum over the simplex is attained at
a vertex (a single t_l).  PROVED.

**Debit (T-K)q sum W_i in (3).**  From (1) with K <= T and D_i > 0:
  q sum W_i N_i + (T-K)q sum W_i
    <= q sum W_i [K D_i - m' + low_i + (T-K)(U_i-w)]/(U_i-w)
    = q sum W_i [T D_i - (T-K)G_i - m' + low_i]/(U_i-w)   (using U_i-w = D_i-G_i)
    <= q sum W_i [T D_i - m' + low_i]/(U_i-w)             (dropping -(T-K)G_i <= 0)
    <= max_t q sum W_i beta_i(t)                           (linearity in lambda).
Alternatively (the README's route): K D_i + (T-K)(U_i-w) <= K D_i +
(T-K)D_i = T D_i using D_i >= U_i-w.  Both derivations are valid.

**Is t restricted to t <= T A c_j/m'?**  Yes: t runs over {t_l} with
t_l = T A c_l/m' and c_l <= c_j for low l, so t_l <= T A c_j/m'.

**Hidden use of ceiling n <= K+1?**  No.  The kappa_l bound drops the
min{K+1, ...} cap from six-cost INACTIVE (2) (keeping only the AM-GM term,
which is a valid weaker bound).  The derivation of (1) and (3) never uses
n_K <= K+1.  The README explicitly warns not to clip beta_i at T+1 inside
(3), which would destroy linearity in lambda.  PROVED.

**Numerical evidence (caveated).** Bounds (1) and (3) verified on ~200
sellers across 7 seeds.  All slacks nonnegative IN THE ENGINE'S
APPROXIMATION.  Because the engine can underestimate N_i (see Engine bug
finding), a PASS could be a false pass; the analytical proofs above are
the primary verdict.

---

## Item 6: S_high <= q sum W_i beta_i when some beta_i could be negative

**Verdict: PROVED** (analytically).

**Claim.** S_high(K) + (T-K)q sum W_i <= max_t q sum_i W_i beta_i(t) even
when some individual beta_i(t) < 0.

**Proof.**  The derivation in Item 5 never uses the pointwise inequality
N_i <= beta_i(t).  It uses only:
1. S_high(K) = sum f_{j+i}(1-c_{j+i}) N_i <= q sum W_i N_i
   (inherited: f_{j+i}(1-c_{j+i}) <= q W_i from the block alignment).
2. The summed inequality from (1): N_i(U_i-w) <= K D_i - m' + low_i.
3. Linearity in lambda to replace low_i by T w phi_i(t*) at a single t*.
4. Dropping the nonpositive term -(T-K)G_i.

At no point is N_i <= beta_i(t) required pointwise.  If beta_i(t*) < 0 for
some i, the term W_i beta_i(t*) is negative, but the sum inequality still
holds because it was derived from the summed bound (1), not from pointwise
comparisons.  The max over t then only increases the RHS.

**Can beta_i(t) be negative?**  beta_i(t) = [T D_i - m' + T w phi_i(t)]/
(U_i-w).  The denominator U_i-w > 0.  Since phi_i(t) >= 0 (because
z_i = T A U_i/m' > T A c_l/m' = t_l for all low l, as U_i >= s > c_l), the
most negative case is phi_i(t) = 0 (when t <= 1), giving
beta_i = (T D_i - m')/(U_i-w).  This is negative iff T D_i < m'.  In ~230
tested sellers across all seeds, **no case with beta_i(t) < 0 was found**.
This suggests T D_i >= m' may hold on the admissible domain, but this was
not proved analytically.  Even if negative beta_i occur, the bound (3)
remains valid by the argument above.

---

## Independent exact engine

`independent_engine.py` implements from scratch (no import of
`canonical_k.py`):
- `missed_costs`: brute-force adverse-tie missed-cost check by enumerating
  all buyer actions.
- `theta_thresholds`: adverse-tie missed-cost thresholds derived from the
  bidding model (suffix maxima of (v-c_m)F_m, largest earlier index
  achieving the max).
- `Seller`: cost/mass container with hazards, profits, CDF, mean.
- `CanonicalEnv`: rigorous (lo, hi) Fraction enclosures for n_K(v) via
  constant-(m_i,r_i) subinterval decomposition, interval arithmetic on psi,
  an exact monotonicity sufficient condition (universal bound
  0 <= n_K' <= K F/E a.e.), and recursive branch-and-bound with a depth
  guard (raises ArithmeticError at depth > 80, callers skip such sellers).
  **Known bug** (shared with canonical_k.py): the monotonicity shortcut's
  child-skip threshold uses v_act instead of min(c_1, v_act); see Engine
  bug finding.  The flag `USE_BUGGY_SKIP` (default True) controls this.

**Validation** (`selftest_engine.py`, exit 0):
- theta_thresholds vs brute-force missed_costs on 60 random sellers:
  PASS.
- Staircase benchmarks k=3,5,6,7 (exact canonical score = 1 at the known
  staircase K): PASS, all exact (width 0).
- n_K monotonicity and theta_l(v) < v on 10 random sellers: PASS.

---

## Commands and exit codes

All commands run from `unified-k/general-lab/self-bound-audit/` with
`uv run --python 3.12 python -B`.

| Command | Exit | Result |
|---|---|---|
| `python -B selftest_engine.py` | 0 | All engine self-tests PASS |
| `python -B audit_bounds.py 42 50` | 0 | 50 sellers, ALL CHECKS PASS |
| `python -B audit_bounds.py 1 40` | 0 | 40 sellers, ALL CHECKS PASS |
| `python -B audit_bounds.py 2 40` | 0 | 40 sellers, ALL CHECKS PASS |
| `python -B audit_bounds.py 3 40` | 0 | 40 sellers, ALL CHECKS PASS |
| `python -B audit_bounds.py 10 30` | 0 | 30 sellers, ALL CHECKS PASS |
| `python -B audit_bounds.py 20 30` | 0 | 30 sellers, ALL CHECKS PASS |
| `python -B audit_bounds.py 30 30` | 0 | 30 sellers, ALL CHECKS PASS |
| `python -B hillclimb.py 7 150 10` | 0 | Best min slack +1.31e-02, no counterexample |
| `python -B hillclimb.py 11 100 8` | 0 | Best min slack -4.9e-16 (float artifact; exact slack = 0) |
| `python -B hillclimb.py 22 100 8` | 0 | Best min slack +1.44e-02, no counterexample |
| `python -B hillclimb.py 33 100 8` | 0 | Best min slack -4.4e-16 (float artifact; exact slack = 0) |
| `cd ../self-bound && python -B verify_bound.py 1` | 0 | PASS (original script) |
| `cd ../self-bound && python -B verify_bound.py 2` | 0 | PASS |
| `cd ../self-bound && python -B verify_bound.py 3` | 0 | PASS |
| `cd ../self-bound && python -B verify_bound.py 4` | 0 | PASS |

**Aggregate numerical evidence (all caveated by the engine bug).**
- ~250 distinct admissible sellers tested (j = 1,2,3,4; k = 3..6; T > K
  always; ties, equal-profit blocks, unordered/bypassed profits, extreme
  low costs, tiny hazards).
- Item 1 (child scores <= N_i): worst slack +9.0e-03 in engine approx.
- Item 3 (X nondecreasing): worst difference +7.1e-05 (algebraic, does
  not depend on engine n_K values).
- Item 4 (cost lowering increases X): worst change +4.1e-05.
- Bound (1): worst slack 0 (structural equality when M'=M, low_i=0, first
  live rank — see Item 5; not a violation).
- Bound (1) with min(kappa,N_i) (tighter variant): worst slack 0.
- Bound (3): worst slack 0 (structural tight case).
- 37 cases with kappa_l > N_i (tests the min ordering): all pass.
- 0 cases with beta_i(t) < 0 found.
- Hill-climb (4 seeds): minimum slack +1.31e-02; two seeds reported
  -4.9e-16 / -4.4e-16 which are float artifacts (exact slack = 0).
- **One seller (seed 555) triggered the engine bug**: the engine's n_K
  was non-monotone, causing a spurious Item 1 "failure" (slack -8.2e-04).
  Brute-force verification showed the true n_K IS monotone and the true
  child scores DO satisfy Item 1; the engine simply missed an interior
  maximum.  This confirms the bug is real and affects numerical results.

**Finite tests are evidence, not proof.**  The analytical proofs above are
the primary verdict.  The numerical tests are further weakened by the
engine bug (see Engine bug finding): the engine can underestimate n_K,
so a numerical PASS does not guarantee the bound holds for the true n_K.

---

## Open points

1. **Engine bug in canonical_k.py (major).**  The monotonicity shortcut's
   child-skip condition `theta(uL) <= v_act` should be
   `theta(uL) <= min(c_1, v_act)`.  The bug causes n_K to be underestimated
   for sellers with c_1 < v_act and an interior psi maximum.  All numerical
   verification in the repo using canonical_k.py (including
   self-bound/verify_bound.py) is potentially affected.  Recommended fix:
   change the skip threshold in `_prove_psi_nondecreasing`.  After the fix,
   the engine becomes much slower (the interval bound is loose), so a
   tighter interval bound or a better search strategy may also be needed.
2. **beta_i(t) < 0 not observed but not ruled out.**  If T D_i < m' is
   possible on the admissible domain, beta_i(t) can be negative for t <= 1.
   The bound (3) remains valid (Item 6 proof), but a concrete example would
   be instructive.  No such seller was found in ~250 tests.
3. **The AM-GM bound (Item 2) is inherited, not re-proved.**  The audit
   verifies the derivation steps analytically but does not independently
   re-prove six-cost INACTIVE §2.  The block alignment dependency
   (E(s) = q(s-w)) is the critical inherited lemma.
4. **Kappa and phi use float powers.**  t^(-1/j) is computed in float and
   quantized to 1e-12.  The tolerance 1e-9 absorbs this, but the numerical
   tests are not purely exact for these two functions.
5. **Hill-climb is incomplete.**  The search space is continuous and the
   hill-climb is a local optimizer; a negative slack might exist outside
   the searched region.  The best found was +1.31e-02.
6. **Structural tightness of bound (1) for the first live rank.**  When
   M' = M (no alignment change), all kappa_l = 0, and all child scores at
   s = theta_{j+1}(1) are zero, bound (1) holds with equality for i = 0.
   This is not a violation but means the bound cannot be improved without
   additional constraints in that regime.
7. **The false shortcut** (child scores bounded by root scores of their own
   rank) is correctly identified as false in the README.  The existing
   `verify_bound.py` confirms (55-60 sellers per seed have a child cutoff
   above its rank's root cutoff).
