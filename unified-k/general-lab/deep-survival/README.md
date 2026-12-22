# Deep survival: falsifying a second survivor-mass threshold from SECOND_LAYER flow

> **Scope.** This note answers the open availability question of
> [startup-decay-valid](../startup-decay-valid/README.md) §3: can
> SECOND_LAYER's second-level score bound `N` be turned into an
> **additional** survivor mass threshold `(x₁, W₁)` for the nested decay
> deduction at the `[30,32]` seam, by dividing the score by a valid upper
> coefficient?  The setting is the **uniform k=100..109 activation block**
> ([lower-activation](../lower-activation/README.md) §3: block `[100,109]`,
> uniform `N=109` padding, cap `4.075`, chord `m=99`; driver
> `wave3/teamB_localization/verify_98.py` covers 98..109), whose only
> unresolved piece is the `[30,32]` integral seam at the reported leaf
> `(p,k,r,L) ≈ (20.969, 0.431, 0, 0.388)`.  All new files are confined to
> this directory.  No inherited source or certificate was edited, no git
> operation or delegation was used.  `decay_valid.py` is imported
> read-only.

## Verdict

1. **The score→mass conversion is sound, and `N` is indeed not mass.**
   With tree weights `w` (the low measure `ν` of BRIDGE), the second-level
   score is `N = Σ_{depth 2} w·n_v` and the second-level mass is
   `W₂ = Σ_{depth 2} w`.  Child scores satisfy `n_v ≤ K+1 ≤ B` (the same
   ceiling SECOND_LAYER itself uses), so `N ≤ B·W₂` and
   `W₂ ≥ N/B` — the division by the valid upper coefficient `B = 1+κ` is
   required, not optional: a single occurrence with `w=1, n=B>1` has
   `N = B > W₂ = 1`, and `W₂ ≥ N` fails in 372/400 random exact instances
   (`verify_deep_survival.py` Test 2).

2. **The threshold location is falsified.**  Depth-2 occurrences are
   children: their values sit below their parents' cutoffs (`v < c_j`) and
   below their parents (values decrease with depth), and the only inherited
   lower bound on any nonroot value is `v > h`.  The level map is
   `u(v) = E(v)/E(h) ≥ v/h` with **equality** on `[h, c₁]` (there
   `E(v) = f₀v`), so levels arbitrarily close to 1 occur for values
   arbitrarily close to `h`: no positive location `x₁ > 0` is certifiable
   from the inherited notes, and `x₁ = 0` is the only location — where the
   decay factor `exp(min(s,x₁)/p)−1 ≡ 0` vanishes identically.

3. **At `x₁ = 0` the nested deduction collapses exactly to the
   single-certificate form — no gain, no double count.**  Proven
   analytically (§4) and verified exactly on 593 random instances
   (Test 3: equality asserted, independent of `W₂` even for invalid huge
   values) and at the actual seam leaf with `decay_valid.py` (§5:
   `multi([(0,W₂),(box_x,box_w)])` is bit-identical to
   `multi([(0,0),(box_x,box_w)])` for `W₂ ∈ {0, W₂_diag, box_mass, 4U}` at
   `N ∈ {2048,4096,8192}`, early-stop and full-sum).

4. **Leaf test: the additional threshold is worthless at the seam leaf for
   three independent reasons.**  (i) location (Verdict 2); (ii) the
   diagnostic converted mass `W₂_diag ≈ 0.1077` is below the per-cell
   budget bound `B₀ ≈ 0.3198`, so `(W₂−B₀)₊ = 0` even if located;
   (iii) even with `W₂ = box_mass > B₀` and a hypothetical deeper
   `x₁ ∈ (box_x, L]`, every cell with `a > box_x` — exactly where a deeper
   increment acts — is optimize()-active at the leaf (279/279 at `N=2048`,
   559/559 at `N=4096`), so `min(val_opt, val_slope)` masks the increment
   and the full-sum gap is unchanged (350,354).  By contrast, raising `W`
   at the **existing** `x₀` would close the leaf (what-if: `box_w+box_mass`
   gives gap `−1,197,344`, pass) — but no inherited certificate splits the
   depth-2 mass into live-entered vs prefix-entered parts (gap G3), and
   that is not an additional threshold.

5. **Instantiation gap.**  SECOND_LAYER's `N` bound is proved only for
   support sizes 242..258 (`verify_second.py`: `κ=4.053`, `n=258`, chord
   `m=241`); the uniform 98..109 driver contains no bonus patch.  The leaf
   diagnostic (`N_lo ≈ 0.5466`, `W₂_diag ≈ 0.1077` at `B=5.075`) mixes
   extracted `box_w/box_mass` with plain `finite()` formulas and is **not**
   a certificate.

**Certification scope.**  Only the reported seam leaf was tested
(`N ∈ {2048,4096,8192}`; masking diagnostic at `N ∈ {2048,4096}`).
No band-level or coverage claim is made.

## 1. Setting and the existing certificate

The uniform k=100..109 block uses one chord witness (`m=99`) and the
uniform padding count `N=109` for all ten support sizes; its nine-band
integral is complete except `[30,32]`, which reaches depth 68 and stops at
the leaf `(p,k,r,L) ≈ (20.969, 0.431, 0, 0.388)` with C++-extracted
`box_mass = 1.935869`, `box_x = 0.335350`, `box_w = 1.809296`
([startup-jumps](../startup-jumps/README.md) §1.3).

The existing survivor certificate is `(x₀, W₀) = (box_x, box_w)`:
first-level occurrences have value `≥ c₁` (THREE_LIVE), hence level
`≥ 1+x₀` where `x₀` is TANGENT_PRICE's iterated lower bound on
`x = c₁/h − 1`, and their mass is at least `W` (HARMONIC first-level
floor).  In `decay_valid.py` this enters the WINDOW subtraction
`Z(s) ≤ B₀ − (exp(min(s,x₀)/p)−1)·(W₀−B₀)₊`.  startup-decay-valid §3
implemented the nested multi-threshold form but recorded that **no second
certificate exists**: "SECOND_LAYER.md bounds a second-level *score* `N`,
not a mass at a deeper level."

Tree facts used below (all inherited): nonroot occurrences, including
repeats, are the low measure `ν` of BRIDGE with total mass `H`
(WINDOW.md); tree weights obey `w_root = 1`,
`w_child = w_parent·g_edge(v_parent)/L_child` (TERMINAL_GLOBAL unfolding;
DIAGONAL_TELESCOPING (5)), so first-level weights are `z_i/L_{v_i}` and
`W₁ = Σ z_i/L_{v_i}` (SECOND_LAYER); the second-level score is
`N = Σ_{depth 2} w·n_v` and `T = Σ_{depth 2} w·L_v·n_v` is "the
second-level sum of weight times denominator times score"
(SECOND_LAYER.md).

## 2. The score→mass conversion (sound) and why `N` is not mass

**Conversion.**  Child scores are bounded by `B ≥ 1+K`
(SECOND_LAYER.md: "All child scores here are bounded by `B` as in
INACTIVE_MASS"; LIVE_BLOCK.md: `n,N ≤ K+1`).  Hence

```
N = Σ_{depth 2} w·n_v  ≤  B · Σ_{depth 2} w  =  B·W₂,
W₂ ≥ N/B,  directed:  W₂ ≥ floor(N_lo / B_hi).
```

The valid upper coefficient is `σ = B_hi = 1+κ_hi`.  This step is sound —
it rests on exactly the score ceiling SECOND_LAYER itself invokes.

**`N` itself is not mass.**  Deterministic counterexample: one occurrence
with `w=1`, `n=B=5.075` gives `N = 5.075 > W₂ = 1`, so using `N` directly
as a mass floor overcounts (unsound).  Scores below 1 give the opposite
error.  Exact random check: `N ≤ B·W₂` held in 400/400 instances; the
claim `W₂ ≥ N` was false in 372/400; the directed floor
`floor(N_lo/B_hi) ≤ W₂` held in 400/400 (`verify_deep_survival.py`
Test 2).  So the division is mandatory and costs a factor `B ≈ 5.075`.

## 3. Threshold location: the location lemma, its tightness, and the falsification

**Level map.**  In the tree normalization (high value 1), the BRIDGE level
of value `v` is `u(v) = E(v)/(F·y)`.  Since `E(h)/F = Qh` (INACTIVE_MASS:
"Thus `E(h)/F=Qh`") and `y = Qh` (COUPLED_PRICE), `F·y = E(h)`, so

```
u(v) = E(v)/E(h),   u(h) = 1 (activation),   u(b) = (b−μ)/y = 1+L,
u(1) = D/y = S        (COUPLED_PRICE; SECOND_LAYER: D = E(1)/F = Sy),
```

matching BRIDGE's coordinates (activation level 1, hole `[1,1+L]`, high at
`S`).

**Location lemma.**  `E(v)/v = Σᵢ fᵢ·max(0, 1−cᵢ/v)` is nondecreasing in
`v > 0` (each term is; THREE_LIVE cites "`E(s)/s` is nondecreasing"), so
for `v ≥ h`:

```
u(v) = E(v)/E(h) ≥ v/h.
```

First-level occurrences (`v ≥ c₁` by THREE_LIVE) therefore sit at
`u ≥ c₁/h = 1+x ≥ 1+x₀` — the existing certificate's location
(WINDOW.md).  **Tightness:** for `v ∈ [h, c₁]` only the zero-cost group
contributes (all costs `≥ c₁ ≥ v`), so `E(v) = f₀v` and
`u(v) = v/h` **exactly**.  Verified exactly on 7,871 grid points over 300
random discrete sellers (Test 1): `u(v) ≥ v/h` everywhere, `E(v)/v`
nondecreasing, `u(v) = v/h` exactly on `[h,c₁]`, and `v ≥ c₁ ⇒ u ≥ c₁/h`.

**Depth-2 values.**  Depth-2 occurrences are children.  Child values sit
below the edge rank's cutoff (`v_child < c_j`: SECOND_LAYER review,
"children sit below the parent's cutoff for rank `j`"; INACTIVE_MASS:
"`v_i ≤ θ_i(1) < c_i`"; DIAGONAL_TELESCOPING Thm 1:
`v_{(w,j)} = t_j(v_w) < c_j`) and below their parents (LIVE_BLOCK:
"at most `w_child` because values decrease").  The only inherited lower
bound on any nonroot value is `v > h` (INACTIVE_TRANSFER minimum-value
argument; SECOND_LAYER: "Every retained nonroot has positive score, hence
`v>h`").

**Falsification.**  By the location lemma, `v > h` certifies only
`u > 1`, i.e. `x₁ = 0`; and by tightness no positive gap exists in
general below `c₁` (values `→ h` have levels `→ 1`).  No inherited note
lower-bounds child values above `h`, so **no `x₁ > 0` is certifiable for
second-level mass**.  At `x₁ = 0` the decay factor is
`c(0) = exp(min(s,0)/p)−1 ≡ 0`: the certificate is locatable but vacuous.

*Live-entered caveat.*  THREE_LIVE gives live-entered nodes (any depth)
`v ≥ c₁`, hence level `≥ 1+x₀` — the **same** threshold as depth-1, not a
deeper one; and no inherited certificate splits the depth-2 score or mass
into live-entered vs prefix-entered parts (gap G3).  Prefix children lie
below `b = c_l` with only `v > h` below them.

## 4. No double counting

**(a) Two positive locations.**  If a second certificate at `x₁ > x₀`
existed, the only sound combination is the increment (summation-by-parts)
form over disjoint bands `Eᵢ = {1+xᵢ ≤ u < 1+xᵢ₊₁}`:

```
drop ≥ c₀(W₀−B)₊ + (c₁−c₀)(W₁−B)₊,   cᵢ = exp(min(s,xᵢ)/p)−1.
```

The naive nested sum `Σᵢ cᵢ(Wᵢ−B)₊` double counts — re-demonstrated
exactly (Test 4: naive form exceeded the true drop in 5/600 random
instances with deep mass; the increment form held in 587/587 and
`Z(s) ≤ B − form` held in all).  This extends startup-decay-valid
Test 3 to the two-certificate setting considered here.

**(b) The locatable case `x₁ = 0`.**  `c(0) = exp(min(s,0)/p)−1 = 0`
exactly, so the increment form reads
`0·(W₂−B)₊ + (c₀−0)(W₀−B)₊ = c₀(W₀−B)₊` — **exactly** the
single-certificate form, for any `W₂`.  Verified exactly on 593 random
instances (Test 3: equality asserted, not just inequality; `W₂ ∈ {0,
0.7·total, 10⁶}`; the form never exceeded the true drop).  No double
count can arise because the second term vanishes identically.

**(c) Score side.**  Using `N` both for the radial floor
`(B−R)H ≥ R+F₀+N` (bounds the total mass `H`) and for a hypothetical
`W₂ ≥ N/B` (bounds the depth-2 mass) bounds *different* quantities; both
are consequences of the single true inequality `N ≤ Σ_{depth 2} w·n_v`,
so there is no double count.  SECOND_LAYER's own warning ("Adding the
prefix correction to `N` could double count second-level nodes") is
respected: this derivation uses `N` alone, never `N` plus a prefix
correction.

**(d) Same-threshold addition.**  HARMONIC's `W` floor bounds depth-1 mass
only (HARMONIC.md: "With `w_i=z_i` this bounds the first-level weight").
Depth-1 and depth-2 nodes are distinct nodes (repeats share values, not
nodes), so a hypothetical depth-2 mass at the same `x₀` would add without
double counting — but no inherited certificate provides it (gap G3).

## 5. Exact leaf test with decay_valid.py

`leaf_test.py` imports `../startup-decay-valid/decay_valid.py` read-only.
All gaps are full-sum fixed units at the leaf; `U = 10⁹`.

**Baseline reproduction** (matches startup-decay-valid §5 exactly):

| mode | N=2048 | N=4096 | N=8192 |
|---|---:|---:|---:|
| linear full-sum gap | 353,425 (stop@1869) | 353,456 (stop@3739) | 355,037 (stop@7476) |
| exp full-sum gap | 350,354 (stop@1870) | 350,336 (stop@3740) | 351,972 (stop@7479) |

`multi([(box_x,box_w)]) == exp` exactly at every `N` (inherited
consistency check, re-asserted).  All modes fail (no early-stop pass).

**Diagnostic bonus at the leaf (NOT a certificate).**  Evaluating the
SECOND_LAYER bonus lines (verify_second.py Python variant) at the leaf
coordinates under the 98..109 conventions (`B = 5.075`, band `[30,32]`),
with the extracted `box_w/box_mass` for `w/mass`:
`d_lo = 0.233272`, `den = 0.406920`, `N_lo = 0.546640`,
`W₂_diag = floor(N_lo/B) = 0.107712` (at `B=5.050`: `N_lo = 0.562627`,
`W₂_diag = 0.111411`).  Nonvacuous — but not instantiated at these
parameters (gap G1).  The per-cell budget bound is
`B₀ = 319,801,629 ≈ 0.319802 > W₂_diag`.

**Falsification test (contract-respecting).**  `multi` with
`thresholds = [(0,W₂),(box_x,box_w)]` (increasing `x`) against
`[(0,0),(box_x,box_w)]`:

| N | W₂ ∈ {0, W₂_diag, box_mass, 4U} | result |
|---|---|---|
| 2048 | all four | bit-identical, full-gap 1,029,191, fail |
| 4096 | all four | bit-identical, full-gap 1,029,808, fail |
| 8192 | all four | bit-identical, full-gap 1,031,781, fail |

(early-stop and full-sum).  Both runs reset the replica's
`(box_x,box_w)` to `thresholds[0] = (0,·)`, disabling INITIAL_RATIO
identically, so the comparison isolates the decay subtraction: **the
additional certificate's mass has exactly zero effect.**  The level shift
vs the single-certificate run (−678,837 / −679,472 / −679,809) is the
INITIAL_RATIO reduction — a plumbing artifact of the replica's threshold
reset, not mathematics.  A labeled out-of-contract probe
(`thresholds = [(box_x,box_w),(0,W₂)]`, which preserves the reset) equals
`exp` **exactly** for `W₂ ∈ {0, W₂_diag, 4U}` at every `N`, confirming
the subtraction itself is unchanged.

**Hypothetical deeper locations (what-ifs, not certificates).**
`multi([(box_x,box_w),(x₁,W₂)])` for `x₁ ∈ {0.348615, 0.361879, 0.388408}`
and `W₂ ∈ {W₂_diag, box_mass}`: full-sum gap **unchanged** (350,354 at
`N=2048`; 350,336 at `N=4096`).  Two mechanisms, both verified per-cell by
`debug_cells.py` (a verbatim, validated copy of the replica loop — it
reproduces linear/exp/multi-single totals exactly):

- `W₂_diag < B₀` ⇒ the mass factor `(W₂−B₀)₊ = 0`: zero positive
  increment cells.
- `W₂ = box_mass > B₀` ⇒ positive increment in all 279 (`N=2048`) /
  559 (`N=4096`) cells with `a > box_x` — but **all** of those cells are
  optimize-active (`val_opt < val_slope`), so `min(val_opt, val_slope)`
  masks the slope change: value changed vs exp in **0** cells.

**What raising `W` at the existing `x₀` would be worth (gap G3 what-if).**
`exp` mode with `box_w` raised (this also enlarges `spare`, so part of the
gain runs through the INITIAL_RATIO channel — labeled what-if, not a
certificate): `box_w + W₂_diag = 1.917008` → full-gap **264,209** (from
350,354; still fail); `box_w + box_mass = 3.745164` → full-gap
**−1,197,344, early-stop pass**.  Unlike deeper locations, the existing
threshold acts in slope-active cells (`a < box_x`), so extra mass there is
not masked.  No inherited certificate provides such a raise (gap G3).

## 6. Gaps

- **G1 (instantiation).**  SECOND_LAYER's `N` bound is proved only for
  242..258 (`verify_second.py`: `κ=4.053`, `n=258`, chord `m=241`, cap
  4.053).  The uniform 98..109 driver (`verify_98.py`: cap 4.075, `N=109`,
  chord `m=97`) contains no bonus patch.  The leaf diagnostic in §5 mixes
  extracted `box_w/box_mass` with plain `finite()` formulas and is not a
  certificate.  Instantiating SECOND_LAYER at 100..109 parameters requires
  re-running its patched driver there (not done here).
- **G2 (location).**  No inherited note lower-bounds child (depth-2)
  values above `h`; by the tight level map (`u = v/h` exactly on
  `[h,c₁]`) a positive location `x₁ > 0` requires a positive value gap
  that no note certifies.  Proving one is the open step that would make
  the §2 conversion usable — and even then, at this leaf the increment is
  optimize-masked (§5) and the diagnostic mass is below `B₀`.
- **G3 (live/prefix split — the valuable avenue).**  THREE_LIVE locates
  live-entered nodes (any depth) at `v ≥ c₁`, i.e. level `≥ 1+x₀` — the
  existing threshold.  No inherited certificate splits the depth-2
  score/mass into live-entered vs prefix-entered parts (SECOND_LAYER's
  `T_j` split is by edge rank but its Cauchy/Jensen step aggregates all
  ranks).  Such a split could raise `W` at the existing `x₀` — the §5
  what-if shows this would close the leaf — but it is not an additional
  threshold and is not certifiable from the inherited notes.  Unexplored.
- **G4 (per-threshold budget).**  The nested form uses the same global
  `B ≥ Z(0)` in every `(Wᵢ−B)₊` term; a per-threshold
  `Bᵢ ≥ ∫_{u≥1+xᵢ} K(1,u)dν` would let masses below the global `B₀`
  still contribute.  No inherited certificate provides `Bᵢ`.
- **G5 (scope and plumbing).**  Only the reported seam leaf was tested;
  the masking diagnostic covers `N ∈ {2048,4096}`.  No band-level claim.
  `decay_valid.py`'s multi mode resets `(box_x,box_w)` to `thresholds[0]`
  for INITIAL_RATIO; the W₂-independence comparison is unaffected (both
  sides reset identically) and the labeled out-of-contract probe confirms
  the subtraction itself is unchanged.

## 7. Reproduction

```sh
cd unified-k/general-lab/deep-survival

python3 -B verify_deep_survival.py   # exact Fraction tests 1-4
python3 -B leaf_test.py              # leaf test via decay_valid.py (read-only
                                    # import); writes leaf_results.json
python3 -B debug_cells.py            # per-cell masking diagnostic (validated
                                    # copy of the replica loop)
```

`leaf_test.py` asserts the baseline reproduction (353,425 / 350,354 at
`N=2048`), the W₂-independence of the zero-location certificate, the
`multi(single) == exp` consistency, and the probe equality; it writes
`leaf_results.json` next to itself.  `debug_cells.py` asserts its loop
copy reproduces `decay_valid.py` totals exactly before reporting per-cell
masking counts.

## 8. Files

- [README.md](README.md) — this note.
- [verify_deep_survival.py](verify_deep_survival.py) — exact `Fraction`
  verification: location lemma and its tightness (Test 1), score≠mass and
  the sound conversion (Test 2), zero-location collapse of the nested form
  (Test 3), naive double count at positive locations (Test 4).
- [leaf_test.py](leaf_test.py) — leaf test importing `decay_valid.py`
  read-only: baseline reproduction, diagnostic bonus, W₂-independence
  falsification, probe, what-if sweeps; writes `leaf_results.json`.
- [debug_cells.py](debug_cells.py) — per-cell diagnostic; validated verbatim
  copy of the replica loop (asserts exact reproduction of linear/exp/multi
  totals) reporting optimize-masking counts for hypothetical deeper
  certificates.
- [leaf_results.json](leaf_results.json) — machine-readable leaf results.
