# Audit: no attaining seller has exactly one inactive positive rank, for every k ≥ 9

Review sub-agent report on `unified-k/general-lab/single-all`. Verdicts per
audit item, with file and line references. All line numbers refer to the
files as they exist at audit time.

## Verdict summary

| Item | Verdict | Summary |
|---|---|---|
| 1. Logic (LIVE_BLOCK, STRICT+SHARED+WEIGHTED, FINITE_GAIN tie premise, O1) | **CONFIRMED with documentation GAP** | The logical chain is sound. The O1 tie-premise configuration Y₂<Y₁=Y₃ is covered by the activation-independent proof in `single-nine/AUDIT.md` Finding 1, which is N-independent. However, `single-all/README.md` does not include or reference that proof; it inherits the same under-scoped citation the single-nine audit flagged. |
| 2. Hidden count or odds dependence | **CONFIRMED with scope caveat** | No lemma is valid only for k=8 or a bounded number of ranks in a way that breaks the k≥9 claim. SHARED_RECORD, FINITE_GAIN, WEIGHTED_PENALTY are stated for k=8 (N=6); the V=1/N generalization is mathematically valid but lives only in `single-all/README.md` §2, not in the parent notes. |
| 3. V=1/N rewrite in make_sources.py | **CONFIRMED** | All substitutions are algebraically exact except the λ cap, which is a deliberate tightening to the quadratic vertex (ratio 9/10), acknowledged in the docstring and proven safe. 5/9 condition, c_N/D_N recursion, and V-monotonicity all verified in exact arithmetic. |
| 4. Odds caps (verify_chord.witness, witnesses.json) | **CONFIRMED** | All hazard lists are strictly increasing in (0,1). right≥left≥0 holds. Rounding directions are conservative. The m>32 midpoint-check skip (k=41, m=40) is safe: CHORD_WITNESS.md identifies those as regression checks; the right-endpoint concavity argument is sufficient. Band caps extend via ADJACENT strict decrease. |
| 5. Computation (fresh cover, node counts, t pieces, compiler flags) | **CONFIRMED** | Fresh `--fresh` run in a scratch copy: ALL PASS, 216 pieces, 61,666,268 nodes — exact match with the repo's results.json on every piece. All t endpoints binary64-exact; pieces tile the inherited range. Padded mode (no `-DDIRECTED_REPLAY`) passes with identical node counts on tested pieces. |

## Item 1: Logic

### 1a. Does exactly one inactive rank force Y₁ ≥ max_{i>1} Y_i? — CONFIRMED

`LIVE_BLOCK.md:17-24` states: "the inactive ranks form exactly the first high
record block: a reserve c₁ yields positive envelope score, and at c₁ the
smallest maximizing cost index l' has all ranks through l' covered, with every
higher rank missed. … Thus l=l'."

`TERMINAL_GLOBAL.md:73-75` defines the block partition: "starting at j=1 and
ending a block at the first l≥j maximizing Y over ranks ≥j." If the first
block is exactly {1} (l=1), then rank 1 is the first index maximizing Y over
all ranks ≥1, which means Y₁ ≥ max_{i>1} Y_i. The implication is correct.

### 1b. Do STRICT_RECORD + SHARED + WEIGHTED cover every such seller? — CONFIRMED

- `STRICT_RECORD.md:3` (k≥8) and `STRICT_RECORD.md:120-122`: "this rules out
  Y₁>max_{i>1}Y_i for every attaining seller in the stated k≥8 setting without
  an activation restriction." Combined with 1a, Y₁ = max_{i>1} Y_i.
- `SHARED_RECORD.md` excludes the two outer t-intervals; `WEIGHTED_PENALTY.md`
  excludes the closed central interval. In `single-all/run_cover.py:27-28`:
  `CENTRAL = (F(45,128), F(13,32))`, `OUTER = [(F(7,32), F(45,128)),
  (F(13,32), F(9,16))]`. The union is [7/32, 9/16] = [0.21875, 0.5625].
- The inherited range is 9/40 < t < 14/25 = (0.225, 0.56), strictly inside
  [7/32, 9/16]. Verified: 9/40 = 0.225 > 7/32 = 0.21875 and 14/25 = 0.56 <
  9/16 = 0.5625. Coverage is complete with endpoint overlap at 45/128 and
  13/32 (both closed, both excluded by their respective checkers).

### 1c. FINITE_GAIN tie premise and objection O1 (Y₂ < Y₁ = Y₃, a₂>0) — CONFIRMED (math), GAP (documentation)

`WEIGHTED_REVIEW.md` §8 O1 asks: if a shared maximum occurs with the first
max-attaining suffix rank later than the first positive suffix bid
(Y₂ < Y₁ = Y₃, a₂ > 0), is rank 2's root child still selected at c with
denominator exactly R?

The single-nine audit (`single-nine/AUDIT.md`, Finding 1, "Direct resolution")
provides an activation-independent proof that answers this affirmatively:

1. At reserve R=c₁, the rank-one bid (acceptance F₁, profit qY₁) ties the
   later l* bid (acceptance F_{l*}, profit qY_{l*}=qY₁). Adverse
   lower-acceptance ties select rank one. Rank 2 is missed at c₁.
2. For R∈(c₁,c₂), the rank-one bid is infeasible; the reserve bid earns
   (1−R)F₁ < qY₁; every feasible optimizer trades rank 2. No reserve in
   (c₁,c₂) misses rank 2.
3. Missed reserves form an initial interval, so θ₂(1)=c₁ exactly. The same
   comparison covers the whole second record block through l*, even when
   Y₂ < Y₁ = Y_{l*}.
4. E(c₁)=q·c₁ (only the zero-cost term contributes), so E(c₁)/(qY₁)=c₁/Y₁=R.

No step uses n(θ₁(1))>0 or full activation, and no step depends on N. The
proof is valid for every k≥9, not just k=9. The O1 configuration is covered.

**Documentation gap.** `single-all/README.md` §1 says only "Equality is a
shared maximum with N=k−2 live suffix ranks, and the SHARED and WEIGHTED tests
below exclude it." It does not state or cite the activation-independent
cutoff proof. This is the same under-scoped citation that
`single-nine/AUDIT.md` Finding 1 flagged for the k=9 README. The mathematics
is sound; the README should include the direct argument or cite an
explicitly activation-independent lemma.

## Item 2: Hidden count or odds dependence

### Lemma-by-lemma scope check

| Lemma | Stated scope | k-dependence found |
|---|---|---|
| LIVE_BLOCK.md:3 | k≥8 | None. Uses K≤91/20 uniformly. |
| INACTIVE_TRANSFER.md | k≥8 (TERMINAL_GLOBAL setting) | None. |
| INACTIVE_MASS.md | LIVE_BLOCK setting, l>0 | None. "No tree size enters this check" (line 66). |
| BLOCK_TRANSFER.md | LIVE_BLOCK, l>0 | None. |
| INACTIVE_STATIONARY.md:3 | k≥8 | None. |
| INACTIVE_BYPASS.md:3 | k≥8 | None. |
| RECORD_CAP.md | RECORD_CAP hypotheses (k≥8) | None. |
| RECORD_MASS.md:3 | k≥8 | None. |
| RECORD_PRICE.md | RECORD_MASS hypotheses | None. |
| RECORD_REINSERT.md | RECORD_PRICE hypotheses | None. |
| ADAPTIVE_REINSERT.md | RECORD_REINSERT setting | None. |
| STRICT_RECORD.md:3 | k≥8 | None. `verify_strict.cpp` contains no `N` token (grep-verified). |
| SHARED_RECORD.md:3 | **k=8** | N=k−2 appears explicitly throughout (L, α=(N−2)/(N−1), (N−1)/(2N), I²/(2N)). |
| FINITE_GAIN.md:30,51,65,83 | **N=6** (k=8) | c₆=544/3685, D₆=20/216, κ=568/125, completed square at N=6. |
| WEIGHTED_PENALTY.md:36,42 | **k=8** (N=6) | "For N=6 on the central interval"; conclusion stated for k=8. |

### Is the k=8 → k≥9 generalization valid? — CONFIRMED

The three k=8-specific notes (SHARED_RECORD, FINITE_GAIN, WEIGHTED_PENALTY)
have all their N-dependence in explicit closed-form expressions:

- L = t−t²/(2N)+t³/(6N²): AM-GM + alternating Taylor, valid for all N≥1.
- α = (N−2)/(N−1): Cauchy on at most N−1 entries, valid for all N≥2.
- (N−1)a/(2N): first-level pair bound, valid for all N.
- I²/(2N): rectangle correction via Cauchy aggregation, valid for all N.
- c_N recurrence and D_N = C(N,3)/N³: explicit formulas, verified monotone.
- Completed square coefficient 5(N−1)/(9N): derives from
  exp(−t/N) ≥ 1−t/N > 9/10, which holds for all N≥7 when t≤13/32
  (t/N ≤ (13/32)/7 = 13/224 ≈ 0.058 < 1/10). Verified in exact arithmetic
  for N=7..199.

The single-all approach (V=1/N rewrite, V=1/N_max per band, V=0 for k≥41)
correctly captures all of these. No hidden bounded-count assumption was found.

**Scope caveat.** The generalization argument exists only in
`single-all/README.md` §2 and `make_sources.py`. The parent notes
(SHARED_RECORD.md, FINITE_GAIN.md, WEIGHTED_PENALTY.md) still state k=8/N=6
and have not been updated to record the general-N validity. Additionally,
`single-nine/AUDIT.md` Finding 2 records that STRICT_RECORD.md and
WEIGHTED_PENALTY.md differ from their originally reviewed versions; the
current versions were read for this audit.

### Range check: 9/40<t<14/25, 1/200<c<3/25, u<13/50, 1<H<128

These ranges are derived in the k≥8 lemmas (INACTIVE_STATIONARY,
INACTIVE_BYPASS, RECORD_CAP, RECORD_MASS, RECORD_PRICE, RECORD_REINSERT,
STRICT_RECORD) using only K≤91/20 and k≥8. No step limits the number of
ranks. The checker boxes in `verify_shared.cpp:139` / `verify_weighted.cpp:145`
(`{.00390625,.125},{0,.265625},{1,128},{0,3}`) contain the inherited ranges:
1/256 < 1/200, 1/8 > 3/25, 17/64 > 13/50, 128 > H, 3 > κt.

## Item 3: V=1/N rewrite in make_sources.py — CONFIRMED

### 3a. Algebraic exactness of substitutions

All substitutions verified in exact rational arithmetic (Python `Fraction`)
for N ∈ {7,8,9,10,12,15,21,38,100,1000}:

| Substitution | Identity | Exact? |
|---|---|---|
| `sq(t)/(2*N)` → `sq(t)*V/2` | 1/(2N) = V/2 | Yes |
| `sq(t)*t/(6*sq(N))` → `sq(t)*t*sq(V)/6` | 1/N² = V² | Yes |
| `(N-1)/(2*N)` → `(1-V)/2` | (N−1)/(2N) = (1−1/N)/2 | Yes |
| `(N-2)/(N-1)` → `(1-2*V)/(1-V)` | (N−2)/(N−1) = (1−2/N)/(1−1/N) | Yes |
| `(N-2)/(4*N)` → `(1-2*V)/4` | (N−2)/(4N) = (1−2/N)/4 | Yes |
| `sq(integral)/(2*N)` → `sq(integral)*V/2` | 1/(2N) = V/2 | Yes |
| `lambda*a/N` → `lambda*a*V` | 1/N = V | Yes |
| `sq(lambda)*(N-1)*5/(9*N)` → `sq(lambda)*(1-V)*5/9` | (N−1)/N = 1−V | Yes |
| `sq(length)/(2*N)` → `sq(length)*V/2` | 1/(2N) = V/2 | Yes |
| `a/(N-1)` → `9*a*V/(10*(1-V))` | **Not an identity** — see 3b | No (deliberate) |

`make_sources.py --check` passes (SHA-256 match for both generated files).
The `build()` function's `\bN\b` regex check correctly confirms no residual
N-dependence in the test body (word-boundary matching excludes `CAP_NUM`,
`V_NUM`, `C_NUM`, `D_NUM`).

### 3b. The λ cap change: a/(N−1) → 9aV/(10(1−V))

This is **not** an algebraic substitution. `a/(N−1) = aV/(1−V)` (exact
identity), but the new cap is `9aV/(10(1−V))` = (9/10)·aV/(1−V). The ratio is
exactly 9/10 for all N.

`make_sources.py:5-6` acknowledges this: "Nothing else changes except the cap,
the outer t interval and the optimal tie multiplier 9a/(10(N−1))."

**Safety proof.** The bonus is `f(λ) = λaV − λ²(1−V)·5/9`, a downward parabola
with vertex at `λ* = 9aV/(10(1−V))`. The old cap `a/(N−1) = (10/9)λ*` lies
above the vertex. The code takes `λ = min(1, s²/(R(1+R)), cap)`:

- If `min(1, s²/(R(1+R))) ≥ λ*`: new λ = λ* (the maximum of f); old λ could
  be up to (10/9)λ* where f is decreasing. New bonus ≥ old bonus.
- If `min(1, s²/(R(1+R))) < λ*`: both old and new λ equal that minimum.
  Same bonus.

In all cases the new bonus ≥ old bonus. Since the test excludes when
`H.h < (…+bonus+…).l`, a larger bonus makes exclusion easier — the safe
direction. At V=0 the cap is 0, forcing λ=0 and bonus=0, matching the README.

### 3c. The 5/9 constant

`README.md` §2: "The constant 5/9 needs 1−t/N>9/10, which holds for t≤13/32
and N≥7." Verified in exact arithmetic: for all N∈[7,199],
1 − (13/32)/N > 9/10 (minimum at N=7: 211/224 ≈ 0.9420 > 0.9). The derivative
bound exp(t/N) ≤ 10/9 also holds: t/N ≤ 13/224, exp(13/224) ≈ 1.0597 < 10/9.

### 3d. c_N and D_N recursion

`run_cover.py:36-44` `constants()`: verified in exact arithmetic.

- c_N recurrence `c_n = h_n²/(4(h_n−c_{n−1}))` with `h_n=(n−2)/(2(n−1))`:
  equals `max_p[c_{n−1}p² + h_n(1−p)p]` at `p*=h_n/(2(h_n−c_{n−1}))∈[0,1]`.
  `c_n ≤ h_n/2 < 1/4` and `c_n` is increasing. c₇ = 92125/571056 matches the
  single-nine source constant exactly.
- `D_N = C(N,3)/N³`: strictly increasing to 1/6. D₇ = 35/343 = 5/49 matches
  the single-nine source constant exactly.
- Band constants (rounded up to 1e-9 units) dominate every count in the band:
  verified for all bands and all k in each band range.

### 3e. V-monotonicity (weakest at V=1/N_max)

- `L = t−t²V/2+t³V²/6`: dL/dV = −t²/2+t³V/3 < 0 for t<1, V≤1/7. L increases
  as V decreases. The gain t−L decreases to 0 as V→0.
- `(1−2V)/(1−V)`, `(1−2V)/4`, `(1−V)/2`: all decrease in V (increase as V→0).
- G (upper bound) increases as V decreases → weakest (largest G, hardest
  exclusion) at V=1/N_max. Using V=1/N_max for the whole band is conservative.
- `den = R+1+a(1−V)/2−a/L` in the H lower bound: den increases as V decreases
  → a/den weakest at V=1/N_max. Conservative.
- Bonus `λaV−λ²(1−V)5/9`: increases in V → weakest at V=1/N_max. Conservative.
- `I²V/2`: increases in V → weakest at V=1/N_max. Conservative.
- At V=0 (k≥41 band): L=t, all correction terms vanish, λ=0, bonus=0. This is
  the N→∞ limit and is the weakest case. `constants(None)` returns
  (250000000, 166666667) = (1/4, 1/6) rounded up — the correct limits.

`verify_counts.py` passes (exit 0), confirming band tiling, monotonicity
directions, and rounded constants on 4000 random rational points.

## Item 4: Odds caps — CONFIRMED

### 4a. verify_chord.witness validity for witnesses.json hazard lists

All 7 witness rows checked:

- Hazards: strictly increasing, all in (0,1), correct length m=k−1. Verified
  for k ∈ {11,12,13,15,18,24,41}.
- The `profile` closure in `verify_caps.py:24-28` maps segment i to
  `hazards[i]` exactly: `index = ((t+1)*m−1)/2` with `t = (2i+1)/m − 1` gives
  `index = i`.
- `right ≥ left ≥ 0` asserted at every segment and verified by manual trace
  for k=11 (m=10) and k=41 (m=40). No violations.
- `d > 0` and `K·s > d` hold for all rows.
- Final `value > 1` for all rows; excesses match `verify_caps.py` output
  (e.g., k=11: 285877194 trillionths; k=41: 544204105 trillionths).

### 4b. Rounding directions

`verify_chord.py:5-7`: `down(x)` floors at 10⁻¹⁶ scale, `up(x)` ceils.

- `down(P_i)`: smaller P → larger 1/P → larger d. Conservative for the
  `K·s > d` precondition (harder to satisfy, so passing is meaningful).
- `down(a_i)` in the d sum: smaller sum → larger d. Conservative.
- `down(A) + m/10¹⁶` in the denominator: CHORD_WITNESS.md:33-34 states this
  gives an upper D for division. Larger denominator → smaller `right` →
  conservative lower chord.
- `down(U)`, `down(V)`: smaller numerator → smaller `right`. Conservative.
- `up(W)`: W appears as `−p·W` in the numerator; larger W → smaller numerator
  → smaller `right`. Conservative.
- `down(score)` terms: smaller score → smaller value. Conservative for the
  `value > 1` conclusion.

### 4c. The m>32 midpoint-check skip (k=41, m=40)

`verify_chord.py:31` gates the midpoint/endpoint regression checks on
`if m<=32`. For k=41 (m=40) these are skipped. `CHORD_WITNESS.md:38-39`
identifies them as regression checks ("The 17-cost regression additionally
evaluates…"), not proof requirements. The proof needs only the right-endpoint
recursion, which follows from the concavity argument in CHORD_WITNESS.md:8-19
("This expression is concave in v… Thus induction starts with l_1≤K−d/s and
only the right endpoint needs testing on each segment"). The right-endpoint
checks are always performed. Safe.

### 4d. Band cap extension

`verify_caps.py:5-7`: "A passing witness with m positive costs proves
K_(m+1) < cap, and strict decrease of the guarantee extends the cap to every
larger support size." With m = k−1, the witness at row k proves K_k < cap.
ADJACENT (inherited, `README.md` §4) gives strict decrease of K_k, so
K_j < K_k < cap for all j > k in the band. Each band's witness is at its
first k (13 for band 13–14, 15 for 15–17, 18 for 18–23, 24 for 24–40, 41 for
≥41). Correct.

`verify_caps.py` passes (exit 0) with all 7 chord witnesses.

## Item 5: Computation — CONFIRMED

### 5a. Fresh cover run

Run in a scratch copy outside the repo (repo `results.json` MD5
`07c91125cbadb48fd8f68a0c96357fef` unchanged before and after; mtime
unchanged). Scratch copy used `ThreadPoolExecutor(3)` instead of 5 to respect
the 3-CPU-process constraint; this does not affect per-piece determinism.

Command: `uv run --python 3.12 python -B run_cover.py --fresh` in the scratch
directory. Exit code 0. Output: `ALL PASS 216 pieces 61666268 nodes`.

Per-piece comparison with the repo's `results.json`: all 216 pieces match
exactly on (status, nodes). Total nodes: fresh = 61,666,268 = original.
Zero differences.

### 5b. t pieces: closed, binary64-exact, tiling

- All 216 piece endpoints are exact binary64 (F(float(x)) == x for every
  endpoint). Verified.
- Within each band, the 16 weighted pieces tile [45/128, 13/32] contiguously;
  the 8 shared pieces tile [7/32, 45/128] (4 pieces) and [13/32, 9/16]
  (4 pieces) contiguously. No gaps, no overlaps within each interval.
- The union [7/32, 9/16] strictly contains the inherited open range
  (9/40, 14/25). Endpoints 45/128 and 13/32 are covered by both adjacent
  checkers (closed intervals, overlapping exclusions are both valid).

### 5c. Different compiler flags (padded mode, no -DDIRECTED_REPLAY)

Four test runs with `FLAGS = [-std=c++17, -O3, -ffp-contract=off,
-fno-fast-math]` (padded mode, `-DDIRECTED_REPLAY` removed):

| Band | Checker | t piece | Padded result | Directed result | Match |
|---|---|---|---|---|---|
| k=9 | weighted | [45/128, 727/2048] | PASS 25227 | PASS 25227 | Yes |
| k=9 | shared | [7/32, 129/512] | PASS 99 | PASS 99 | Yes |
| k=41+ | weighted | [45/128, 727/2048] | PASS 1201 | PASS 1201 | Yes |
| k=41+ | shared | [7/32, 129/512] | PASS 29 | PASS 29 | Yes |

All exit code 0. The padded and directed modes produce identical node counts
on the tested pieces, indicating the padding is sufficiently conservative
that subdivision decisions coincide.

### 5d. Other scripts

| Command | Exit | Result |
|---|---|---|
| `make_sources.py --check` | 0 | PASS both files, SHA-256 match |
| `verify_counts.py` | 0 | PASS bands tile, monotonicity |
| `verify_caps.py` | 0 | PASS 7 chord witnesses |
| `verify_audit.py` (new, this audit) | 0 | PASS all exact-arithmetic checks |

## Files written by this audit

- `single-all/AUDIT.md` (this file)
- `single-all/verify_audit.py` (exact-arithmetic checks, runs in <1s)

No other repo files were modified. The fresh cover ran in
`.../audit-scratch/` outside the repo. No git commands were used. No
delegation. At most 3 CPU processes (ThreadPoolExecutor(3) in the scratch
copy; single-threaded for all other checks).

## Open points

1. **Tie-premise documentation (Item 1c).** The single-all README should
   include or cite the activation-independent cutoff proof from
   `single-nine/AUDIT.md` Finding 1. The mathematics is sound; the citation
   is under-scoped.
2. **Parent note scope (Item 2).** SHARED_RECORD.md, FINITE_GAIN.md, and
   WEIGHTED_PENALTY.md still state k=8/N=6. The general-N validity is
   argued only in single-all/README.md §2. Updating the parent notes (or
   adding a general-N lemma) would close this provenance gap.
3. **Inherited lemmas not re-proven.** ADJACENT (strict decrease of K_k),
   TERMINAL_GLOBAL, FIRST_GLOBAL, EXPOSURE, DEEP_WEIGHT, REENTRY_MARGIN,
   INACTIVE_REENTRY, and the RECORD_* range derivations were read but not
   independently re-proven from the tree model. This audit verified their
   stated scopes and the consistency of their use in single-all.
4. **STRICT_RECORD.md / WEIGHTED_PENALTY.md version drift.** Per
   `single-nine/AUDIT.md` Finding 2, these differ from their originally
   reviewed versions. The current versions were read for this audit; no
   discrepancy affecting the single-all claim was found.
