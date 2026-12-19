# Independent audit of HYBRID.md, ADJACENT_MARGIN.md, PREFIX_INTEGRAL.md and their verifier scripts

Auditor: independent review (Mistral Vibe, mistral-5-0-flash), commissioned from thread
7e60c247-a4cf-4bec-a883-a89db83e801c. Scope: every factor, jump, inequality and
implication in the three documents cross-checked against the definitions in
../../prover/PROJECTION_AND_VARIATION.md, ../../prover/DIAGONAL_TELESCOPING.md,
../../../continuous/rate/TRUE-RADIAL.md, LAST-SPLIT.md, FAMILY-INTERIOR.md and the
teamB notes they cite (FIRST_SIGN, LAST_SIGN, FIRST_IDENTITY, ENDPOINT, UNIFORM,
HAZARD_ROWS); both verifier scripts replayed; all claims additionally stress-tested
by the auditor on random exact-rational active diagonals beyond the six witnesses.
No git operations performed. Only this file was written.

Note on versions: HYBRID.md (3563 B) and ADJACENT_MARGIN.md (2240 B) were stable
during the audit. PREFIX_INTEGRAL.md was extended mid-audit (2381 B → 3722 B, new
sections "First cell and terminal hazard" and "Retaining the terminal nonroot
slopes"); the current version, including the new sections and their HAZARD_ROWS.md
dependencies, is what is audited below.

## Replay result

`verify_hybrid.py` and `verify_adjacent.py` replayed under Python 3.11.15
(the docs say 3.12; this machine has 3.11.15 and a default 3.9.6 that fails on
`sys.set_int_max_str_digits`, so ≥3.11 is required). Both pass, exit 0:

```
verify_hybrid.py:   8/9/10 × both bracket ends, least×100 floored = 100,100,161,161,170,170
verify_adjacent.py: minimum prefix margin ×100 floored = 429,429,424,424,418,418
```

These match the documents' numerical claims exactly: HYBRID.md's "largest available
scalar margin ≥ 1 (middle normalized by P)" (least ≥ 1.00) and ADJACENT_MARGIN.md's
"minimum over j of the left side of (1) divided by pⱼ exceeds 4" (min ∈ [4.18, 4.30)).

## What checks out

Every claim below was verified analytically against the cited definitions and,
where stated, by exact-rational stress tests on random active diagonals
(K·s ≥ d, K ≤ 91/20) beyond the witnesses. Counts are auditor-run checks with
zero failures unless noted.

### HYBRID.md — overall logic

- The (*) ruling-out argument is correct: if some proper prefix sum
  S_j = Σ_{i≤j} aᵢJᵢ ≥ 0, the last such j either has j+1 < m (then
  a_{j+1}J_{j+1} = S_{j+1} − S_j < 0, so (*) holds at j) or j = m−1 (then
  a_mJ_m = −S_{m−1} ≤ 0 by the total sum being zero, so (*) holds at m−1).
  Scale stationarity (ΣWᵢJᵢ = 0, eq. (7) at the interior maximizer of
  S_raw(·;K_D) on the diagonal) gives the total sum zero; on the diagonal
  Wᵢ = aᵢx. FIRST_SIGN (J₁ < 0) and LAST_SIGN (J_m > 0) indeed omit j = 1 and
  j = m−1. Witness confirmation: all proper prefix sums negative
  (−1.11…−0.37 for k=8, etc.) with totals −3.8e-8 / −2.2e-6 / −1.5e-5.

### HYBRID.md — Early test

- LAST-SPLIT §2 normalization confirmed: its n_i(t) = n_raw/K at odds κ = K
  (its D = d_FI/κ = δ/K), so "n_{l−1} ≤ K(1+p_{l−1}) in our units" is exact.
  Child sum ≤ K[p_i·t + Σ_{l≤i} a_l p_{l−1}] ≤ Kz²/2 at coordinate z = p_i + t
  (uses Σ_{l≤i} a_l p_{l−1} = Σ_{m<l≤i} a_m a_l ≤ p_i²/2). The quotient
  (δ−Kz²/2)/(r+z) decreases in z and (Kz²/2−δ)/(r+z) increases (derivatives
  ∓[Kzr + Kz²/2 + δ]/(r+z)²), giving both deficit bounds as stated.
- Wᵢ ≤ 1+H−log(1+pᵢ/r) by excluded root children (left rectangles over the
  decreasing 1/(r+p)) — correct direction.
- Radial stationarity identity H + Σ_nonroot w(K−n) = (1+H)/q re-derived from
  FIRST_IDENTITY.md (∂_r T = Σw(K−n−δ'), δ' = 1/q−1, T' = 1/q at S = 1) — exact.
- The deficit substitution algebra is exact: A_i ≤ [K−(δ−KP²/2)/D]·Wᵢ,
  excluded deficits ≥ (δ−KP²/2)/D each, weights Wᵢ + Σ_{last≤i} w_w = 1+H,
  giving Jᵢ ≤ (1+H)/q + KWᵢ − (1+H)(δ−KP²/2)/D − δ/(r+pᵢ₋₁)².
  Stress test: 1968/1968 per-i checks hold.
- Root slope bound: PREFIX_INTEGRAL's left-slope claim at the preceding endpoint
  plus the scaled jump. The jump is an EXACT identity
  E(c_{i−1})(n'⁺−n'⁻) = K·f_{i−1}, i.e. P_{i−1}x·n'(c_{i−1}+) =
  (1−a_{i−1})·P_{i−2}x·n'(c_{i−1}−) + a_{i−1}K/(r+p_{i−1}) — verified exactly in
  1355/1355 rational checks. With δ < Kr (activation) the right slope exceeds
  δ/(r+p_{i−1})²; equality in the first segment at s (x·n'(s+) = δ/r²) confirmed.
- Averaging: right rectangles for the increasing log (Σaᵢlog(1+pᵢ/r) ≥ DL−P),
  left rectangles for the decreasing inverse square (Σaᵢ/(r+pᵢ₋₁)² ≥ P/(rD)),
  both directions correct; the displayed test inequality follows exactly.
- Implication stress test: Early > 0 ⟹ prefix sum < 0 in 943/943 checks.

### HYBRID.md — Middle test

- Identical to PREFIX_INTEGRAL.md's sharpened (B) (doubled log(D/r)−P/D,
  coefficient 1+G−rH); code matches formula-for-formula, normalized by P.
- Implication (J_{j+1} > prefix average) stress test: 944/944 checks hold.

### HYBRID.md — Late test

- N = K−δ/D > 0 (activation δ < Kr, D > r); root cutoff score n(c_j) ≥ N from
  the raw recursion with nonnegative child terms — exact.
- Scaled slope bound: (14) at c_j+ gives P_jx·n'(c_j+) ≤ (K−P_j·n(c_j))/D
  ≤ (K−max(0,1−P)N)/D = p, using n(c_j) ≥ N, N ≥ 0 and the Weierstrass bound
  P_j ≥ 1−p_j — all directions verified.
- "Node price coefficient ≥ P_{m−1}" for included parents: CORRECT (initially
  suspect). Tree words are strictly decreasing, so last rank m occurs only at
  depth 1 with h = P_{m−1} exactly; last rank ℓ ≤ m−1 gives h > P_ℓ ≥ P_{m−1}.
  Verified 4300/4300, and gap (v−c_{j+1})/(1−c_{j+1}) ≤ t in 4300/4300
  (via 1−P_{m−1}/P_{j+1} ≤ Σ_{l=j+2}^{m−1} a_l ≤ t).
- Concavity step (slope at the higher cutoff no larger): follows from
  (E²n')' = EH'' < 0 (ENDPOINT.md) plus E increasing — correct.
- Bracket weights: ≤ H trivially; ≥ log(1+t/(D+b)) by root children of rank
  ≥ j+2 with left rectangles Σ_{i≥j+2} aᵢ/(r+p_{i−1}) ≥ log((r+A)/(r+p_{j+1}))
  — exact. The min(zH, z·log(1+t/(D+b))) handling for z < 0 matches the doc's
  note (H ≥ log(1+A/r) ≥ log(1+t/(D+b)), the latter by A(D+b) ≥ rt).
- Implication stress test: Late > 0 ⟹ J_{j+1} > 0 in 1087/1087 checks.

### ADJACENT_MARGIN.md

- Abel identity Σ_{i≤j} pᵢ(Jᵢ₊₁−Jᵢ) = pⱼJⱼ₊₁ − Σ_{i≤j} aᵢJᵢ — exact;
  averages strictly increase to avg_m = 0 by scale stationarity; suffix sums
  positive — logic correct.
- Bᵢ ingredients all verified: cutoff distance xPᵢ₋₁a·l below cᵢ (exact on the
  diagonal); normalized denominator running z → D along the segment (exact);
  scaled slope at cutoff ≥ p(D/z)² and increase ≥ p·a·l·D/z (from (E²n')'
  decreasing + E affine on the segment — integration reproduced exactly);
  next cutoff ≥ cᵢ with scaled slope ≤ xPᵢn'(cᵢ+) = (1−a)p + aK/D (the exact
  endpoint jump above); lost parents (last rank i+1) weigh w·b·h/(D+b(1−h))
  (exact) with bracket K−n(child)+n(grandchild)−slope ≤ K by monotonicity.
- Assembly: per-parent decomposition verified independently — the doc's
  common-parent terms lower-bound the actual per-parent contributions to
  J_{i+1}−Jᵢ in 4211/4211 exact checks; the total Bᵢ ≤ Jᵢ₊₁−Jᵢ holds in
  1087 random checks + all 6 witness configurations (the script's own assert).
- verify_adjacent.py implements the displayed formula term-for-term
  (l, h→m, z = D−a·l, p = jet left derivative × P_{j−1} × x, D = E(c_j)/(qx),
  parent filter v ≥ c_{j+1} including root) and the margin accumulation
  (ΣpᵢBᵢ)/pⱼ exactly as documented.

### PREFIX_INTEGRAL.md (current version, incl. new sections)

- Slope claim p·d² ≥ δ: 1087/1087 exact checks (also under the relaxed (A'):
  1746/1746). The covariance-retention sketch was spot-checked analytically
  (pair (0,l) contributions a_l·H·(r+1−P_l)·n_l with H = Pᵢ₋₁/P_l reproduce
  (Pᵢ₋₁/q)f_lc_ln_l/x exactly).
- Root-only Bᵢ bound: every factor verified — p ≥ δ/d² conversion, the
  (1−a) ≤ 1 drop, the dropped positive a/d² term (−(1−a)/d² = −1/d² + a/d²),
  l ≥ h (exact: l = 1−h_v/P_i > 1−h_v/P_{i+1} = h), K-term coefficient
  1+A+A²/4 via Σw·h ≤ Σw(1−h_v) ≤ Σw·b_v = G−rH ≤ G ≤ A+A²/4
  (FAMILY-INTERIOR (1)).
- Integration step: β_i = a/(zd) + 1/z² − 1/d² = ∫_cell [1/(r+t)² + 2/(r+t)³]dt
  EXACTLY (a/(zd) = 1/z − 1/d; 1/z² − 1/d² = ∫2/(r+t)³). "Replacing pᵢ by t"
  gives ∫₀^P t·g(t)dt, which equals P²/(rD²) + log(D/r) − P/D EXACTLY
  (antiderivative log(r+t) + (r−2)/(r+t) + r/(r+t)²; identity proved
  algebraically and confirmed in 5595/5595 empirical checks of
  Σpᵢβᵢ ≥ LHS(B)/δ).
- Negative part: pairing aᵢ[F(pᵢ₋₁)+F(pᵢ)] + bF(P) exact (F(0)=0 handles i=1);
  concavity trapezoid aᵢ[F(pᵢ₋₁)+F(pᵢ)] ≤ 2∫_cell F exact for concave F;
  ∫₀^P F = P − r·log(D/r) and bF(P) = bP/D reproduce the RHS of (B) exactly.
- Sharper form: cell inequality t[(r+t)⁻²−d⁻²] ≤ (pᵢ−t)·2/(r+t)³ holds
  (51010 samples; the 561 apparent failures were float noise at the equality
  point t = pᵢ); coverage retained + cubic excess ≥ extra integral in
  8255/8255; full sharper LHS chain in 8255/8255; coefficient replacement
  1+G−rH valid (Σw(1−h_v) ≤ Σw·b_v = G−rH, h ≤ 1−h_v exact).
- New section "First cell and terminal hazard": relaxed (A')
  (r+P)(P−u) ≤ R(1−P+u) is a genuine relaxation (LHS down, RHS up); the
  early-test addition δu²/(Pr²R) reproduces exactly the first left-rectangle
  excess (u/r² − u/(rR) = u²/(r²R), times δ/P); the doubled-log first-cell
  bracket's first factor u[u/(rR)+1/r²−(1−u)/R²] is exactly p₁·β₁^sharp
  (β₁ with the retained a/d²), and 2[log(R/r)−u/R] = 2∫₀^u t/(r+t)²dt.
  End-to-end implication tests all pass: relaxed-(A') slope claim 1746/1746,
  (B) implication under (A') 82/82, improved Early 110/110, doubled-log +
  first-cell bracket 494/494, terminal-hazard coefficient 260/260,
  terminal-slopes version 537/537, added brackets nonnegative 3492/3492,
  Σw(1−h_v) ≤ A−rH 388/388. HAZARD_ROWS.md exists and contains the cited
  suffix bounds (W ≤ min(t/U, …), e ≤ t+t²/4−U·log(1+t/U), e = t−UW exact,
  W−e ≥ (1+U)log(1+t/U)−t).
- Implication (A)+(B) ⟹ prefix rise: 944/944 checks.

### Verifier scripts

- verify_hybrid.py matches HYBRID.md formula-for-formula (Early/Middle/Late,
  preconditions DP≤r(1−P) and δ≥KP²/2 nested exactly as documented; Late
  unconditional; N, p, z definitions exact; G = Σ_{v<1} wE(v)/(qx) and
  H = Σw−1 match FAMILY-INTERIOR/TRUE-RADIAL; r = 1/x−1, δ = d/x exact).
- log_lower (imported from verify_first_rational.py) is a valid lower bound
  for log(1+x), x ≥ 0: 2·atanh(y) truncation through degree 31 with all terms
  nonnegative (y = x/(2+x)). Conservative directions verified in all three
  tests: Early (L only on the positive side), Middle (L lowers LHS and raises
  RHS — both conservative), Late (min(zH, z·log_lower) ≤ true min in both
  sign cases of z, matching the doc's note).
- verify_adjacent.py matches ADJACENT_MARGIN.md term-for-term (see above);
  its assert low ≤ J[j]−J[j−1] is the doc's Bᵢ ≤ Jᵢ₊₁−Jᵢ, checked on all
  six witness configurations.
- Both docs' numerical claims match the observed outputs (see Replay result).

## Substantive objections

### Objection 1 (medium): PREFIX_INTEGRAL.md has no verifier script

Unlike HYBRID.md and ADJACENT_MARGIN.md, PREFIX_INTEGRAL.md contains no "Run"
command and no script executes it. Its base form (B) with the 1+A+A²/4
coefficient is not checked anywhere; only the sharpened form is exercised,
indirectly, via verify_hybrid.py's Middle test on six witness configurations.
The sections added after 02:09 ("First cell and terminal hazard", "Retaining
the terminal nonroot slopes") are likewise unchecked by any script — their
validity rests on HAZARD_ROWS.md, whose own verify_hazard_rows.py checks the
differential identity (1) but not these scalar consequences. The auditor
verified all of them only by independent numerical testing (counts above).
Recommendation: add a verify_prefix_integral.py that checks (A)+(B) and each
improved variant ⟹ prefix rise on the witnesses and on random active
diagonals.

### Objection 2 (medium): stationarity-dependent steps are outside script coverage

HYBRID.md's Early derivation uses radial stationarity
(H + Σ_nonroot w(K−n) = (1+H)/q) and the overall prefix-sum argument uses
scale stationarity (ΣaᵢJᵢ = 0). The scripts deliberately run on non-stationary
witnesses — measured residuals at the witnesses: |ΣaᵢJᵢ| = 3.8e-8 (k=8),
2.2e-6 (k=9), 1.5e-5 (k=10), with similar radial-identity residuals — and both
docs disclose this ("need not be stationary", "checks of algebra and margins
only"). The disclosure is accurate, but the practical consequence is that the
scripts verify only the scalar inequalities; the implications they are meant to
support rest on analytic stationarity arguments whose only independent machine
check is verify_first.py's J₁ identity. A reader could easily overestimate what
the scripts certify. Not an error — a coverage gap that should be stated next
to each "Run" command.

### Objection 3 (low): ADJACENT_MARGIN.md's assembly step is not derivable from the text alone

"These comparisons give all common-parent terms except the last b term" compresses
the entire per-parent algebra that assembles the displayed Bᵢ formula from the
slope/increase/jump comparisons. The auditor reconstructed and verified it
independently (4211 per-parent exact checks, 1087 total checks, zero failures),
but the document itself does not show the reorganization of Jᵢ₊₁−Jᵢ by parents
(the deficit brackets cancel for common parents; the K-terms arise from the
endpoint-jump slope bound and the lost parents). A reader cannot verify the
formula from the doc without redoing this reconstruction.

### Objection 4 (low): cross-document notation clashes

HYBRID.md's L = log(D/r) and D = r+P collide with FIRST_SIGN.md's L (a lower
bound for H) and D (Σ_nonroot w/(r+b)), and with DIAGONAL_TELESCOPING's D
(normalized denominator E/q) and L (the loss L_k). PREFIX_INTEGRAL.md's
d = r+pᵢ collides with DIAGONAL_TELESCOPING's d = M/q. HYBRID.md's Early
section writes "z = pᵢ+s" reusing s as LAST-SPLIT's step parameter, while s
means 1−Y₁ everywhere else in teamB. Every local definition was checked and is
internally consistent, but the clashes invite misreading across documents.

### Objection 5 (low): verify_hybrid.py enforces less than the doc states

HYBRID.md states "the largest of the available scalar margins is ≥ 1"; the
script only raises on least ≤ 0 (it prints least×100 floored). The observed
output (100/161/170) does satisfy ≥ 1, but the script would pass with margins
in (0,1). Description-vs-enforcement gap; either tighten the assert to
least ≥ 1 or soften the doc sentence.

### Objection 6 (low): Late-test edge case j+1 = m

At j+1 = m, t = 0 and the included-parent set is empty. The formula
min(zH, z·log(1+0)) remains a valid (weaker) lower bound and the conclusion
J_m > 0 still follows, but the sentence "the bracket weights sum to at least
log(1+t/(D+b)) by root children" is vacuous there (0 ≥ 0), and the gap
argument "1−P_{m−1}/P_{j+1} ≤ t for j+1 < m" explicitly excludes this case
without saying what replaces it. HYBRID.md notes the last j can be omitted via
LAST_SIGN, so this is cosmetic — but the edge case should be stated.

### Objection 7 (info): Python version

Both docs say "Python 3.12"; the scripts require ≥ 3.11
(sys.set_int_max_str_digits) and pass under 3.11.15. The default python3 on
this machine is 3.9.6 and fails at import. State the minimum version.

## Items checked and cleared (initially suspect, verified correct)

- Late test "node price coefficient ≥ P_{m−1}": correct because tree words are
  strictly decreasing (last rank m only at depth 1, h = P_{m−1} exactly);
  4300/4300 checks.
- "Replacing pᵢ by t gives the LHS of (B)": exact identity
  ∫₀^P t[1/(r+t)²+2/(r+t)³]dt = P²/(rD²)+log(D/r)−P/D; proved algebraically
  and confirmed in 5595/5595 checks.
- Endpoint jump xPᵢn'(cᵢ+) = (1−a)p + aK/D: exact identity
  (E·(n'⁺−n'⁻) = K·f_{i−1}); 1355/1355 exact rational checks.
- Sharper-form cell inequality: holds with equality at t = pᵢ; apparent
  counterexamples were binary64 noise at the equality point.
- log_lower conservativeness in the Late test with z < 0: the doc's note is
  correct (min reduces to zH because H ≥ log(1+A/r) ≥ log(1+t/(D+b))).

## Summary

No mathematical error was found in any factor, jump, inequality or implication
that was checked — every claim in the three documents (including PREFIX_INTEGRAL.md's
new sections) verified analytically against the cited definitions and empirically
on thousands of exact-random checks beyond the witnesses, and both verifier
scripts replay cleanly with outputs matching the docs' numerical claims. The
objections are verification-coverage and documentation-completeness gaps
(Objections 1–3), notation and enforcement hygiene (4–6), and an environment
note (7) — not errors in the mathematics.

## 判定 (Japanese verdict)

**判定: 条件付き合格 — 数学的誤りは発見されず。**

監査した範囲では、HYBRID.md・ADJACENT_MARGIN.md・PREFIX_INTEGRAL.md の各因子・
ジャンプ・不等式・含意はすべて引用定義と整合し、検証スクリプトも再現に成功した
(出力は文書の数値主張と一致)。ただし以下の点で「無条件合格」とはしない:

1. PREFIX_INTEGRAL.md には検証スクリプトが存在せず、基本形 (B) と 02:09 以降の
   新節はどのスクリプトからも直接検証されていない(medium)。
2. Early テストと接頭辞和の議論が依拠する放射状・スケール定常性は、スクリプトの
   検証範囲外である(witness の残差は最大 1.5e-5)。文書は開示しているが、
   読者がスクリプトの証明力を過大評価する危険がある(medium)。
3. ADJACENT_MARGIN.md の Bᵢ 式の組み立て手順が圧縮されており、本文だけからは
   再構成できない(low)。

以上は検証カバレッジと文書完成度の問題であり、数学の誤りではない。Objection 1 と 2
への対応(検証スクリプトの追加・定常性の依存関係の明記)を行った上で、
本3文書は wave3 の次の段階へ進めてよいと判断する。
