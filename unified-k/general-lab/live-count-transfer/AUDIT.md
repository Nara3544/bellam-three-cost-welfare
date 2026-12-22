# Adversarial audit of the live-count transfer

## Verdict

No counterexample found. The derivation chain in [README.md](README.md) was
re-derived step by step and is algebraically sound at every step checked; the
scalar band logic was independently recomputed and is exactly tight (every
in-table case passes, every out-of-table case genuinely fails); the full
replay `python3 -B verify_live_count_transfer.py` exits 0. Minor
documentation and inheritance flags are listed at the end; none affects
validity.

## Replay results (all run fresh in this audit)

* Full script: exit 0. Exact k=8/9/10 primal witnesses replay with canonical
  score exactly `[1,1]`, best reserve 0, and strict enclosures
  (k=9: 129 buyers, 131 cuts, 262 probes; k=10: 257/259/518).
* JSON cap checks strict: k=9 `K_upper_hi` = 4.4814591370690667 < 4.48146;
  k=10 = 4.4328143648360945 < 4.433.
* Six chord witnesses at band starts 12, 14, 16, 17, 20, 24 all PASS
  (excesses in trillionths: 1686622376, 70891454, 307608123, 654197763,
  247827740, 266082304), with `x=93565/100000` and the cubic profile exactly
  as in `verify_cubic_chord.py`.
* `check_transfers()`: all eight bands PASS; printed margins match an
  independent recomputation (e.g. band 10–11 r=4 residual 0.00433469 vs
  printed 4334/10^6; band 16 r=5: 0.00679297 vs 6792/10^6).
* Dependency spot checks: `verify_block.py` PASS 22519 / PASS block 12797
  (exact counts documented in BLOCK_TRANSFER.md); `verify_inactive_mass.py`
  PASS 22519; the four r≤4 full-cube certificates `c1_verify_full_k8.py`
  PASS with exactly the manifest leaf counts (r=1: 8 leaves depth 5; r=2: 34/7;
  r=3: 608/11; r=4: 7560/16).

## 1. Arbitrary-k inherited cap K+1 and q0 > 69/200

The README's chain was re-derived independently:

1. `C ≥ 1+a`: the live survivals multiply to `F` (telescoping
   `∏(1−a_i) = F(c_j)/F(c_{k−1}) = F`), so `C = 1/∏(1−a_i) ≥ ∏(1+a_i) ≥ 1+a`.
   Correct. (LIVE_BLOCK's sharper `C ≥ exp(a)` is not needed; the weaker bound
   is conservative, not wrong.)
2. `m′ = C−1−S+μ` matches the five-live transfer's formula; `S ≤ (1−b)a`
   follows from `Y_i ≤ Y_1 = 1−s ≤ 1−b` (block alignment gives `s ≥ b`);
   `μ ≤ ηb` follows from prefix costs `≤ b` and `c_0 = 0`.
3. `m′ ≥ C−1−a+ba+μ ≥ b(C−1)+μ`: the second inequality is
   `(1−b)(C−1−a) ≥ 0`, using `C ≥ 1+a` and `b < 1`. Correct.
4. `μ/m′ ≤ η/(C−1+η)`: `x ↦ x/(b(C−1)+x)` is increasing and `μ ≤ ηb`.
   Correct (needs `b > 0`, `C > 1`, both hold).
5. `C ≤ (K+1)z ≤ (K+1)a` with `C ≥ 1+a` gives `a ≥ 1/K`, hence
   `C ≥ (K+1)/K = 1+1/K > 1+1/T` strictly since `K < T`. Correct. The
   premise `C ≤ (K+1)z` is LIVE_BLOCK's high-equality bound
   (`1 = S_high ≤ (K+1)F z`), which needs the local cap `n_K ≤ K+1` at the
   live cutoffs `θ_i(1) < c_{k−1}`.
6. `q₀ > 69/200` (BLOCK_TRANSFER) with `C > 1+1/T` gives
   `η = 1−q₀C < 1−(69/200)(1+1/T)` strictly. Correct.
7. `g(η,C) = η/(C−1+η)` increases in `η`, decreases in `C` (partial
   derivatives checked), so `μ/m′ < g(η*, C*) = (131T−69)/(131T+131) = f(T)`.
   Verified exactly by two independent routes (direct substitution, and
   `h(C) = (200−69C)/(131C)` at `C = 1+1/T`); both equal `f(T)` for all eight
   band caps.
8. Coefficient bound `wAU_i/(m′D_i) ≤ μ/m′`: `AU_i ≤ U_i−μ` (uses `U_i ≥ s`)
   and `U_i−μ ≤ D_i` (equivalent to `Y_i(1−P_{i−1}) ≤ S_i`, which holds since
   `1−P_{i−1} = Σ_{l<i} a_lP_{l−1}`, `Y_i ≤ Y_l`, `P_{l−1} ≤ 1`). Correct,
   uniform in both rank counts.

Arbitrary-k inheritance of the premises was checked against the sources:

* **Cap K+1 at actual K.** PREFIX_REDUCTION Theorem 3(2), eq. (4) gives
  `n_K(u) < K+1` on `(0, c_{k−1}]` under the sole hypothesis `τ < γ_{k−1}`.
  At attainment `τ = γ_k < γ_{k−1}` strictly (ADJACENT, unconditional strict
  decrease), so the cap holds for arbitrary k with no numerical lower bound on
  `γ_{k−1}` — exactly as the README claims ("does not require a certified
  numerical lower bound for γ_(k−1) above T/(1+T)"). All live cutoffs lie in
  `(0, c_{k−1})`, so the cap covers them.
* **K ≤ 91/20 for arbitrary k ≥ 8.** TERMINAL_GLOBAL uses
  `K = γ_k/(1−γ_k) ≤ 91/20` by the k=8 witness plus strict decrease of `γ_k`;
  the k=8 witness enclosure gives `K_hi = 4.5436146362329342 < 4.55`. This
  validates the fixed `K = 91/20` inside `verify_inactive_mass.py` /
  `verify_block.py` for every band (all caps < 4.48146 < 4.55 anyway).
* **q₀ > 69/200.** BLOCK_TRANSFER assumes LIVE_BLOCK with `l > 0` (here
  `l = j ≥ 1`), an attaining seller, `k ≥ 8` — all match the README's setting
  (attaining adverse-tie seller with an inactive prefix, `k ≥ 9`).
* **Nesting.** Band caps propagate from band starts via
  `γ_k ≤ τ_D^{(k)}` (DIAGONAL_TELESCOPING Thm 4), `K_D^{(k)}` strictly
  decreasing (PREFIX_REDUCTION Thm 1), and chord-witness `value > 1`
  implying `K_D^{(m+1)} < K` strictly (CHORD_WITNESS.md). Hence
  `K(k) ≤ K_D^{(k)} ≤ K_D^{(start)} < cap` for all `k ≥ start`, and the
  exact-witness bands propagate via `γ_k < γ_{k−1}`. The strictness needed
  for the debit (`T − K > 0`) survives every link.

## 2. r≤5 cube mapping and the m′ bound

* `build_k8` (source read) confirms the certificate cube variables are
  `(a_1..a_r, s, ρ_1..ρ_{r−1}, h) ∈ [0,1]^{2r+1}` and that the **only**
  j-dependence of the cleared polynomial is the integer pair
  `j^{j+1}, (j+1)^{j+1}` (the `p_j = num/den` coefficient), matching MAP_R5
  §11. The certified polynomial at `K_+ = 454362/100000` with
  `total_positive = 7` (i.e. `j₀ = 7−r`) is nonnegative on the **full closed
  cube** for each r — rerun and confirmed for r = 1..4 (leaf counts above);
  the r=5 combined cube (833+14 controls) is a recorded dependency, not
  rerun here.
* MAP_R5 §11 shows the coordinate map works with arbitrary `j` in place of 2:
  hazards in `(0,1)`, `s ∈ (0,1)`, ratios in `(0,1]`, `h = w/s ∈ (0,1)`
  (since `0 < w < c_j ≤ s`), so any physical k-cost point with `j = k−1−r`
  inactive ranks maps into the same closed cube. Clearing factors
  `M′·ΠD_i` are positive at physical points (`D_i ≥ s−w > 0`, `M′ ≥ qw > 0`),
  so polynomial nonnegativity transfers to `B(T₀,j₀) ≤ 1` at the mapped
  point — the "algebraic certificate, not a physical old seller" usage, same
  as the nine-cost transfer.
* The new majorant `B(T,j)` is valid at the new point because the AM–GM low
  bound with `j` factors applies for arbitrary `j` (general-inactive-transfer
  §1: "the same finite blocks and cost steps for arbitrary j,r"; MAP_R5 §11:
  "uses j AM–GM factors... applies for each of these j").
* The m′ bound `μ/m′ ≤ f(T)` was stress-tested: 200,000 random physical
  configurations (hazards, prefix masses/costs, `b`, `s`, profits, odds `K`
  all sampled subject to every premise, including `q₀ > 69/200` and
  `C ≤ (K+1)z` feasibility) produced zero violations and zero premise
  failures. A targeted limit analysis shows the bound is conservative with
  real slack: `C → 1+a` is not approachable (`C ≥ e^a` strictly, and
  `C ≥ (1−a/r)^{−r}` for `r ≤ 5` hazards), and `f(cap) > f(K)` since `f` is
  increasing — so no hidden tightness error exists.

## 3. Bands and equality

* Bands are contiguous from k=9, caps strictly decreasing, all in
  `(4, 4.54362)`, `OLD_CAP < 91/20` — verified independently and asserted in
  the script.
* **Exact tightness.** Independent recomputation of `e₁, e₂, residual` for
  every `r ∈ {1..6}` in every band: all in-table pairs pass; all out-of-table
  pairs fail (r=5 in bands 9–15: residuals −0.109, −0.223, −0.240, −0.102;
  r=6 everywhere: −0.51 to −0.87). The table neither overclaims nor misses
  excludable cases; the README's "longer live suffixes remain open" is
  accurate.
* **Test logic.** Test 1 (`e₁ < 0`): `e₂ = e₁T − p_{j₀}T₀δ < 0` (identity
  verified), activation gives `AU_i/m′ > 1/K > 1/T` per rank (inherited from
  general-inactive-transfer §2 via `E(s) > M/K`, `U_i ≥ s`), so the
  parenthesis `< e₂/T − e₁ = −p_{j₀}T₀δ/T < 0` and the bracket is strictly
  negative. Test 2 (`e₁ ≥ 0`): dropping the nonpositive terms
  `−δG_i/D_i` and `−(μ/D_i)e₁` and using `AU_i ≤ D_i`, `μ/m′ ≤ f(T)` gives
  bracket `≤ −δ + max(e₂,0)f(T) < 0` exactly when the script's residual is
  positive. Both verified algebraically and on 112,869 random rank-brackets
  across all bands/r/j (all strictly negative; worst −0.055; test-2 bound
  never violated; test-1 parenthesis negative whenever the activation
  premise holds).
* **Largest-p_j sufficiency.** `p_j` strictly increasing (derivative argument
  in the README verified: `d/dx[(x+1)log(1+1/x)] = log(1+1/x) − 1/x < 0`);
  `e₁, e₂` increase in `p_j`, residual nonincreasing, so evaluating at the
  band's right endpoint (or 46/125 for the unbounded band) is conservative in
  both tests. Verified numerically for j = 1..199.
* **Unbounded band.** `p_j < 1/e` (from `log(1−x) < −x`) and
  `1/e < 1/(degree-6 sum) < 46/125` since the degree-six sum
  `2.7180555... > 125/46 = 2.7173913...` (script assertion verified exactly).
  Using 46/125 as the `p_j` stand-in is sound in both test branches.
* **Equality/strictness.** The `e₁ = 0` boundary is safe (test 2 with
  `e₂ = −p_{j₀}T₀δ < 0` gives residual `= δ > 0`). The final contradiction is
  strict regardless of certificate tightness: `1 + (T−K)F·S ≤ B(T,j) ≤
  B(T₀,j₀) ≤ 1` with `T−K > 0` strict (witnesses strict) and `S > 0`
  (r ≥ 1 live ranks), so the left side strictly exceeds 1 even if
  `B(T₀,j₀) = 1` exactly. `f(cap)` rather than `f(K)` is used — conservative
  since `f` increases. All consistent.

## 4. Flags (minor; none blocking)

1. Notation collision: the README's `η = 1−Q` collides with the aligned
   majorant's `η_j = (j/(j+1))^{j+1}` (renamed `p_j` here). The README flags
   the `q` remapping but not the `η` one. Locally consistent; documentation
   hazard only.
2. Test 1's activation premise (`AU_i/m′ > 1/T` at every live rank) is
   inherited and not script-checkable; the scalar replay checks only sign
   conditions. Correctly documented in the README.
3. Band-cap propagation (nesting) is a mathematical argument, not a script
   assertion; the script checks caps only at band-start witnesses. The
   argument was verified against its sources (Section 1 above).
4. The K+1 cap at the attainment boundary (`τ = γ_k` exactly, while
   PREFIX_REDUCTION Thm 3 is stated for `γ_k < τ`) relies on the inherited
   ADJACENT §2 limit construction; not re-derived here.
5. BLOCK_TRANSFER's initial coordinate ranges are justified in
   UNIFORM_REENTRY.md via INACTIVE_MASS/LIVE_BLOCK; the replay passes but the
   range derivations were not re-derived here.
6. The r=5 five-live cube (HALVES/STREAM, 833+14 controls) was not rerun
   (heavy C++); it is a recorded dependency with independent replay evidence
   in the order-split manifest. The r≤4 cubes were rerun and pass.
7. The README band table is duplicated as the `BANDS` tuple in the script;
   currently identical (verified), but the two must be edited together.
8. Not re-verified (declared dependencies): the six-cost INACTIVE §§3–4
   polynomial identity (`poly = condition (4) × positive factor`, MAP_R5
   Lemma 4), the ADJACENT attainment limit argument, and INACTIVE_MASS's
   internal derivations.

## Conclusion

The arbitrary-k inheritance (cap K+1 at actual K via strict decrease of
`γ_k`; `q₀ > 69/200` via BLOCK_TRANSFER with all preconditions matching),
the r≤5 cube mapping (full closed cubes, j entering only through the cleared
integer pair, physical points inside the cube with positive clearing
factors), the m′ bound chain, and the band/equality logic all check out.
Independent recomputation confirms the band table is exactly tight, the full
replay passes, and 200k physical configurations plus 113k rank-brackets
yield no counterexample. The argument is sound as scoped; the open branches
(r ≥ 6 everywhere, r = 5 for k ≤ 15, fully active sellers) are honestly
disclaimed.
