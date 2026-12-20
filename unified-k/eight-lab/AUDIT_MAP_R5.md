# AUDIT_MAP_R5 — independent attack on MAP_R5.md

**Scope.** Adversarial review of [MAP_R5.md](MAP_R5.md) (coordinate map, physical
l=2 five-live → C1 r=5 cube, plus its §9 "Strictness below the cap") against
[six-cost/INACTIVE.md](../../six-cost/INACTIVE.md), with C1.md, HALVES.md,
B1.md, README.md, `map_r5.py`, `coverage_r5.py`, `c1_probe_build.py`,
`unified-k/breaker/canonical_k.py` and `finite-support/THEOREM.md` as
reference. Targets named in the assignment: §9 strictness, mapping, ties,
fixed coefficient cap, activation; plus the remaining prerequisites for
excluding attaining l=2 at eight costs. Short exact tests only; no git; no
delegation; well under one agent hour. This note is the only file written.

**Verdict up front.** I found no soundness hole in the map itself: Lemmas 1–3
re-derive cleanly, the polynomial identity is algebraically correct, the §9
Δ-debit algebra is correct, and every claim I could test exactly passed,
including on fresh configurations outside the author's suite. The objections
below are (a) one load-bearing inherited lemma that is asserted but proved
nowhere in the chain (the fixed-cap coefficient domination), (b) the
certificate existing only as a log combination, (c) precisely delineated
equality cases that §9 does not cover, and (d) documentation defects that
obscure which hypothesis is load-bearing where.

---

## 1. Attacks that survived (evidence)

All tests exact (`fractions.Fraction`), run 2026-12-20, scripts in the
audit session's /tmp (not committed):

1. **Author's suite replayed.** `python3 -B map_r5.py` → exit 0, "ALL CHECKS
   PASSED (5.9s)", including the B1 exact example (96 checks) and the §9
   strengthened inequalities (`n_hi + Δ ≤ bound_i`, `S_hi + Δ·q·S ≤ Bound`).
   No activation warnings fired. `python3 -B coverage_r5.py` →
   `stream_full_r5.json 595`, `stream_remaining.json 238`, `missing 0`,
   "PASS index coverage only", exit 0.
2. **k=8 engine brute force (fills a real gap, see O5).** `canonical_k`'s own
   `_self_test` brute-forces `exact_theta_at` only for k = 3..7 atoms. I ran
   the same style of check at k = 8 atoms (7 positive costs): 40 random
   sellers, v ∈ {1} ∪ {costs} ∪ random, below/at/above each threshold against
   `adverse_missed_exact` — **1531 threshold evaluations, all PASS**, including
   the `θ_i(v) < c_i` range premise and the r_i = −1 endpoint convention.
3. **Block formula vs engine at v = 1 on fresh configs.** 60 random
   (a, Y) configs with Y > 1, exact ties, and bypasses: engine `m_i` =
   block selected node and engine `θ_i` = six-cost block formula
   `max{0, 1−F(c_m)(1−c_m)/F(c_{l−1})}` at every index — **84 indices, all
   PASS**. I also re-derived this agreement algebraically (engine
   `θ_i = 1 − B_i/F_{r_i}` with `B_i = q·max_{m≥i}Y_m`, `r_i` = largest
   `r < i` with `Y_r ≥ B_i/q`; for `i` in block `{l..m}`, `B_i = qY_m` and
   `r_i = l−1` by the first-maximizer property and weakly decreasing block
   maxima; first block `l=1` gives the `max{0,·}` / r=−1 case exactly when
   `Y_{m_1} > 1`). So the k=8 block formula is not merely inherited — it
   follows from the engine definition plus THEOREM.md's
   `I_i(v) ⊆ [0, d_i)`.
4. **Fresh l=2 five-live configs through the full suite.** 5 random
   perturbations of B1's exact candidate (record-at-2 preserved), classified
   l=2 five-live at K = 4 by exact `n_K` intervals, with multi-index bypass
   blocks (`(3,5)`, `(5,7)`, `(6,7)`): all 96 checks PASS each, including
   cube membership, polynomial identity, envelope chain, §9 strengthened
   inequalities, activation (`act_ok=True`, `in_regime=True`).
5. **§9 exact slack on B1's config** (K = K8_LO): Δ = K_+ − K =
   `53637670659/10^16` > 0; debit = Δ·q_IN·ΣW_i ≈ 1.396·10⁻⁶ > 0;
   `Bound − S_hi − debit` ≈ 2.917·10⁻² > 0; per-index `n_hi + Δ ≤ bound_i`
   holds for all five live indices. The same holds at the witness upper
   bracket K = 45436146362329342/10^16 and at milestone odds 819612/180388
   (B1's config keeps the l=2 pattern at both).
6. **Exact odds/constant comparisons.** milestone 819612/180388 =
   4.5436060048… < witness lower bracket 4.5436146362… < witness upper
   4.5436146362329342 < K_+ = 4.54362 (all exact). γ_7 lower enclosure from
   `seven-cost/README.md` read as an exact rational >
   K_+/(1+K_+) = 454362/554362 exactly; K_D^(7) ≥ 4.625730 > K_+ exactly.
   (Nit: C1 §1 prints K_+/(1+K_+) ≈ 0.8196123; the exact value is
   0.81961246 — float slip, direction unaffected.)
7. **Algebraic re-derivations (universal, not pointwise).** I verified by hand:
   (a) `build_k8(5)` is exactly six-cost §4's polynomial at (j, r) = (2, 5),
   K_+ = k/t — the B and R_i terms match term-for-term (including
   `u q w k [tM' − qk(1−h)U_i]` = −qL(U_i)·vt²M' with b = M't/(kq));
   (b) condition (4) = 1 − Σ_i qW_i·bound_i identically, so
   Bound = 1 − (4) = Σ qW_i bound_i;
   (c) §9's chain: at live indices bound_i − Δ ≥ n(θ) > 0, so multiplying
   `n(θ_o) ≤ bound_i − Δ` by `f_o(1−c_o) ≤ qW_i` is direction-safe and gives
   `S_high + ΔqΣW_i ≤ Bound ≤ 1`; the "zero alternative may be discarded"
   step is self-consistent (liveness forces the positive branch in both
   comparisons);
   (d) six-cost §3's alignment step ("lowering active costs to C_i cannot
   decrease the upper bound"): with δ = (K_++1)ε (all lowered weight at the
   greatest coefficient) and num ≤ (K_++1)E, raw_al − raw_orig =
   ε[E(K_++1) − (num−M')]/[E(E+ε)] > 0 since M' > 0 — correct and
   k-independent, but compressed to one sentence in the source;
   (e) Lemmas 1–3 conclusions, including `C_1 − s = P_2·Y_sel(3)·a_3 > 0`,
   `s < c_3` strictly, top-tie `s = c_2` with `θ_2 = (1−Y_2)^+ ≤ c_2 = θ_3`
   (nested, no contradiction), `E(s) = q_IN(s−w)` exactly;
   (f) activation is automatic not only for c_1 > d/K but also at the
   boundary c_1 = d/K: E(s) > E(c_1) = q_ck·c_1 = M/K strictly because
   s ≥ c_2 > c_1 and E is strictly increasing (f_0 > 0);
   (g) C1 §7.1's concavity alternative: (4)(x) is quadratic in the cap x
   with leading coefficient −η_jq²wA·ΣW_iU_i/(M'D_i) ≤ 0 and
   (4)(0) = 1 − qS + Σ(W_i/D_i)(q(U_i−w)+M') > 0 (using D_i−G_i = U_i−w > 0
   and qS < 1−q(1−w)). Internally correct — but see O1/O8.

---

## 2. Objections

### O1 (major, load-bearing, inherited): the fixed-cap coefficient domination is asserted, proved nowhere

The §3 comparison — and therefore §9's modified comparison, which keeps "exactly
the same fixed upper coefficients" — needs `coef_i ≥ n_K(θ_i(v))` for **every
actual K ≤ K_+** at every recursion argument. The components:

- cap: `n_K ≤ K+1 ≤ K_++1` on [0, c_7] — fine, given the seven-cost
  conditioning (P3 below);
- argument range: `θ_i(v) < c_i`, so `n_K(θ_i(v)) ≤ n_K(c_i)` — **now
  confirmed** (engine range assert; THEOREM.md "I_i(v) contained in [0,d_i)";
  my test 2);
- the (2)-bound at K_+ dominating `n_K(c_i)` for K < K_+: this needs
  **K-monotonicity of the AM–GM majorant** `g(K) = jK[1−(M/(KE))^{1/j}]` on
  the active region. Six-cost §2 does the replacement in one line ("Replacing
  K by K_+ and M by M' proves (2)") with no justification. C1 §7.1 (the
  response to B1 objection #4, which asked for exactly this lemma) asserts
  "The six-cost proof §§2–3 uses the fixed cap throughout to dominate every
  actual K≤K_+" and opens with "**No monotonicity assumption is needed**" —
  that sentence is misleading: the concavity alternative C1 then offers is
  explicitly disclaimed ("For x below the activation threshold this is only a
  polynomial statement. The physical comparison uses the original fixed cap").
  The physical chain therefore *does* need the domination lemma, and it is
  written down nowhere in the six-cost → seven-cost → C1 → MAP_R5 chain
  (MAP_R5 O4/O5 inherit it silently).

The lemma is true: on the active region β := (M/(KE))^{1/j} < 1,
`g'(K) = j[1−(1−1/j)β] > 0`, and the bound is decreasing in M, so
K → K_+, M → M' ≤ M both enlarge it; below activation the positive part is 0.
My exact spot check (200 random active-region samples, j = 2, squared
comparison) passed. **Objection: state and prove this lemma explicitly in C1
§7.1 or six-cost §2; until then the K ≤ K_+ coverage — and §9 with it — rests
on an unwritten step.** This is the single most important remaining
prerequisite (P1).

### O2 (major): the full-cube r=5 certificate exists only as a log combination

HALVES "Completed combination" + `coverage_r5.py` (replayed: 595 + 238 = 833
required root controls, missing 0, plus the 14 HALVES local controls for
suffix (5,4,3) on both halves of the first ratio axis) establish **index
coverage**, and `coverage_r5.py` itself prints "PASS index coverage only". No
one has replayed the arithmetic of the 833 root passes + 14 local controls as
one chain (HALVES §5.7 and MAP_R5 O8 both admit this). The seam argument —
grouping by the last three ratio indices, root controls for all suffixes
except (5,4,3), first-axis half-split partition of unity for (5,4,3) — is
sketched in HALVES but is itself only checked by set logic over JSON status
strings; `coverage_r5.py` asserts the per-file constant tuple
`(r,k,t,total_positive) = (5,454362,100000,7)` but not per-slice constants or
that each logged PASS corresponds to the correct control of the correct
polynomial. **Objection: the "certified cube" premise of MAP_R5's entire
conclusion is a combination of unverified logs plus a sketched seam; an
arithmetic replay or a written seam proof is a remaining prerequisite (P2).**
MAP_R5 O8 discloses this, but the note's "Result" paragraph states the cube
certificate as established fact ("the recorded cube certificate implies…")
without carrying the disclosure into the result statement.

### O3 (moderate): §9's equality exclusion has precisely delineated uncovered cases

§9 excludes S = 1 only where (i) K < K_+ strictly (Δ > 0), (ii) activation
E(s) > M/K holds, (iii) the inherited envelope hypotheses hold. Uncovered:

- **K = K_+ exactly** (Δ = 0) — admitted ("It does not decide equality at the
  cap"). Outside the H4 target range (K ≤ witness upper < K_+) but inside the
  certificate's claimed coverage K ≤ K_+.
- **Out-of-regime configs (c_1 < d/K) where activation fails.** MAP_R5 §6/O2
  argue the certificate is "never needed" out-of-regime because B1 §2.1's
  mass-collapse gives S ≤ 1 — true for the **strict** target S > 1, but
  mass-collapse gives only S ≤ 1, so **S = 1 out-of-regime with failed
  activation is excluded by nothing in the chain**. If the §9 equality target
  is meant to be universal over the l=2 branch, this case must be closed
  (e.g. by a strict mass-collapse or a per-config activation check);
  MAP_R5 should say explicitly that §9's equality exclusion is in-regime only.
- **Boundary c_1 = d/K**: activation still holds strictly there (test 7f), so
  §9 reaches it — but O3's phrasing "automatic in-regime … when c_1 > d/K"
  understates the sufficient condition (c_1 ≥ d/K suffices for activation),
  while B1 §5.3 notes the *classification* criterion (θ ≤ d/K ⟺ inactive) can
  fail at the boundary (extended zero-reach). The map's input spec (actual
  `n_K` intervals, not the criterion) handles this correctly; the note should
  say so.
- The debit Δ·q·ΣW_i > 0 additionally needs ΣW_i > 0 — always true
  (a_i, Y^IN_i > 0), but worth one clause since the whole strictness rests on
  it.

Also: §9's phrase "at any attaining odds no larger than the witness upper
odds" is a target-range restriction (B1 §6), not a validity restriction —
§9's algebra excludes S = 1 for any mapped config at any K < K_+, including
K ∈ (witness upper, K_+). One clarifying sentence would prevent misreading.

### O4 (moderate, documentation): "in-regime" carries three different meanings

O4 defines it as "θ_i ≤ d/K" (the inactivity criterion), O3 as "c_1 > d/K"
(activation automatic), B1 §2.1 as the regime lemma (c_1 > ℓ_C necessary for
S > 1). Each use is locally correct, but the note slides between them, which
hides which hypothesis is load-bearing at which step (classification vs
activation vs the out-of-regime fallback). Recommend a single definition
table mapping each step of the chain to its exact hypothesis.

### O5 (minor): the cited engine self-test does not cover the k=8 path

MAP_R5 §4 cites `canonical_k.exact_theta_at` as "self-tested against
brute-force adverse bidding including endpoints". `canonical_k._self_test`
loops `for k in (3,4,5,6,7)` — atoms, i.e. at most 6 positive costs. The k=8
path MAP_R5 actually uses is outside the repo's self-test. My independent k=8
brute force (test 2, 1531 evaluations) passed, so I found no soundness issue —
but the repo self-test should be extended to k = 8 and §4's claim scoped.

### O6 (minor): §4 "block interiors strictly increasing" is misphrased

The first-maximizer property gives `Y_i < Y_m` strictly for `i ∈ [l, m)` — not
monotonicity within the block (Y_l > Y_{l+1} is possible inside a block). The
code check (`engine m_i == sel(i)`) is the correct content; the sentence as
written can mislead.

### O7 (minor): pointwise tests vs universal claims are not distinguished

`map_r5.py` verifies the polynomial identity, envelope bounds and §9
inequalities exactly at ~9 suite configurations (plus my 5 fresh ones). The
universal claims rest on the algebraic identities (which I re-derived, test
7) plus Lemmas 1–3 (re-derived, test 7e) plus the engine threshold formula
(confirmed by brute force at k=8, test 2). The note should state explicitly
which claims are identities (universal) and which are pointwise confirmations.

### O8 (informational): C1 §7.1's concavity alternative is correct but non-physical

Verified (test 7g). It does not discharge B1 objection #4 — see O1. Recording
so a future reader does not mistake it for the missing domination lemma.

### O9 (cosmetic): duplicate section number

MAP_R5.md contains two sections numbered "## 9" ("Reproduction" and
"Strictness below the cap"). The strictness section should be §10; cross-
references ("§9 strictness") are ambiguous until renumbered.

---

## 3. Remaining prerequisites for exclusion of attaining l=2 at eight costs

Ordered by load-bearingness. "Inherited" means used by MAP_R5 without
re-derivation and not proved in any document I could find in the chain.

- **P1 (O1).** Written proof of the fixed-cap coefficient domination:
  K-monotonicity of the (2)-majorant on the active region
  (`g'(K) = j[1−(1−1/j)β] > 0` for β < 1), the cap `K+1 ≤ K_++1`, and the
  argument-range fact `θ_i(v) < c_i` (this last now confirmed by THEOREM.md +
  engine assert + my k=8 brute force). Without it, neither the non-strict
  chain nor §9 covers any K < K_+.
- **P2 (O2).** Arithmetic replay, or a written seam proof, of the combined
  full-cube certificate: 833 root controls (595 `stream_full_r5.json` +
  238 `stream_remaining.json`) + 14 HALVES local controls (suffix (5,4,3),
  both halves), at constants (5, 454362, 100000, 7).
- **P3.** The seven-cost conditioning at k=8 written out (condition on
  C < c_7, pointwise feasible reserve law, six-cost §1's k=6 text inherited).
  The constant side is exact and verified (γ_7 enclosure lower endpoint as a
  rational > 454362/554362; K_D^(7) ≥ 4.62573 > K_+), but the argument itself
  is not re-stated for k=8 anywhere I found.
- **P4.** The attaining-seller reduction stack behind MAP_R5 §6: README's
  branch correction (l = h under LIVE_BLOCK's attaining hypotheses with an
  inactive first rank), itself "conditional on the previous reductions"
  (JOINT_GAIN prerequisites, weak-record results excluding l = 1, ≥ 5 live
  ranks). Note the map itself covers both shapes (a) and (b), so P4 is not
  needed for the map's S > 1 exclusion — it is needed for §6's classification
  claim (attaining l=2 ⟺ record-at-2) and for the overall H4 reduction
  (B1 §6).
- **P5.** B1 §2.1's mass-collapse (out-of-regime ⟹ S ≤ 1 for K < K_D^(7)),
  inherited from PREFIX_REDUCTION Thm. 3 Step 4; load-bearing for out-of-regime
  configs where activation may fail (and the only thing standing between
  O3's open equality case and a hole).
- **P6.** Engine soundness for the K-dependent classification:
  `ExactCanonicalEnv.n_interval` / `score_interval` interval arithmetic
  (zero-width claims at tol = 10⁻¹⁸, max_splits = 800); repo self-test covers
  k ≤ 7 atoms only (O5).
- **P7 (equality target only, O3).** Per-config activation E(s) > M/K
  out-of-regime; nothing excludes S = 1 at K = K_+ or out-of-regime with
  failed activation.
- **P8.** S nondecreasing in K (B1 §6), used to focus the attack point at the
  witness odds; inherited.

**Bottom line.** The map, the ties handling, and the §9 algebra survive
independent attack — I could not break any of them, exactly or algebraically.
What stands between this note and a complete exclusion of attaining l=2 at
eight costs is not the map but the inherited scaffolding: the unwritten
fixed-cap domination lemma (P1), the log-combination certificate (P2), the
k=8 conditioning restatement (P3), the attaining reduction stack (P4), and —
only if the equality target is meant universally — the out-of-regime and
at-cap equality cases (P7/O3).

---

## 4. Reproduction

```sh
cd unified-k/eight-lab
python3 -B map_r5.py            # author suite incl. §9 strengthened checks: exit 0, 5.9 s
python3 -B coverage_r5.py       # index coverage: 595 + 238, missing 0, exit 0
```

Independent attack scripts (exact Fraction arithmetic, this audit session,
not committed): k=8 brute-force `exact_theta_at` vs `adverse_missed_exact`
(1531 evaluations PASS); block formula vs engine on 60 fresh configs
(84 indices PASS); 5 fresh perturbed l=2 configs through
`map_r5.verify_config` (all 96 checks PASS each); §9 exact slack on B1's
config (Δ = 53637670659/10^16, debit ≈ 1.396e-6, Bound − S_hi − debit ≈
2.917e-2, all per-index `n_hi + Δ ≤ bound_i`); exact odds comparisons
(milestone < witness bracket < K_+; γ_7 enclosure > K_+/(1+K_+); K_D^(7) >
K_+); j = 2 majorant K-monotonicity spot check (200 samples PASS).
