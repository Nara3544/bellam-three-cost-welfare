# Live survivor split: tracing `box_w`/`box_mass` and the G3 absorption bound at the [30,32] seam

> **Scope.** This note investigates gap **G3** (live/prefix split) of
> [deep-survival](../deep-survival/README.md) §6 for the uniform k=100..109
> activation block, at the reported `[30,32]` seam leaf
> `(p,k,r,L) ≈ (20.969, 0.431, 0, 0.388)`.  It (i) traces `box_w` and
> `box_mass` line-by-line from the actual generated source
> ([lower-activation-seam](../lower-activation-seam/generated_source.cpp),
> the generated verify_98 driver) and proves exactly which live-entered
> deeper weights each already counts; (ii) derives the no-double-count
> combination rule and an independent deeper-mass lower bound from the
> score-vs-level relation near `h`; (iii) quantifies the raise needed to
> close the leaf by exact directed replay.  All new files are confined to
> this directory.  No inherited source or certificate was edited, no git
> operation or delegation was used.  `decay_valid.py` and the trace/split
> results are imported read-only.

## Verdict

1. **Trace (exact reproduction).**  Replicating `prove()`'s `L<=U` block
   of the generated source at the leaf coordinates reproduces the
   C++-extracted globals **bit-exactly**
   (`box_mass=1935868610, box_x=335350223, box_w=1809295841`;
   `trace_boxes.py` asserts all three).  The decomposition proves:
   - **`box_mass = max(low_mass, mass)` floors `H` = TOTAL nonroot
     weight** (INACTIVE_MASS (2) radial form `(R + B·A·j/(A−j))/(B−R)`
     plus the patched `rp/bonus/mix/net` candidates; the active term at
     the leaf is `net_210` = 1.935869).  **All** deeper live-entered
     weight is already inside `box_mass`, as part of `H`.
   - **`box_w = max(w_H, w_A)`** with
     `w_H = dd(md(t,j0),t−j0) = 1.211088` — the HARMONIC first-level
     floor (COUPLED_PRICE "Computation of M and W": `W = τj₀/(τ−j₀)`,
     "apply HARMONIC to all `z_i`", i.e. live root children only) — and
     `w_A = mass − mu(alpha,E) = 1.809296` — the **ABOVE_COST** floor
     `H₊ ≥ M − α_hi(J_hi−M)` on the mass at `v ≥ c₁`.  By THREE_LIVE
     every live-entered node (any depth) has `v ≥ c₁`, so **`H₊` =
     depth-1 mass + all deeper live-entered mass** (+ any prefix mass
     `≥ c₁`).  **At the leaf branch 2 is active**
     (`w_A − w_H = 0.598208`): the certificate's `W` already counts
     deeper live-entered weight *in aggregate* inside `H₊`.  It is not
     separately certified, and it is not inside `w_H`.

2. **No-double-count rule (proved exactly, `split_bound.py` Test 3).**
   For any deeper-mass floor `ΔW₂` at the existing threshold `x₀`
   (depth-2 occurrences at level `≥ 1+x₀`), with floors
   `w_H ≤ mass(depth-1)`, `w_A ≤ mass(H₊)`:
   ```
   mass{level ≥ 1+x₀} ≥ max(w_A, w_H + ΔW₂)      (sound, and tight)
   ```
   The naive add `box_w + ΔW₂ = max(w_H,w_A) + ΔW₂` is **unsound** in
   general (violated in 111/600 exact random configurations; tight
   deterministic counterexample: `mass = 2 < max(1,2)+1 = 3`).  It is
   sound only if `w_H ≥ w_A` (HARMONIC branch active) or the floored set
   is disjoint from `H₊` (prefix-near mass with
   `h(1+x₀) ≤ v < c₁` only).  When branch 2 is active, any
   `ΔW₂ ≤ w_A − w_H` is **fully absorbed** (zero effective raise); the
   raise is `max(0, w_H + ΔW₂ − w_A)`.  At the leaf the absorption
   capacity is **0.598208**.

3. **Independent bound derived (score-vs-level near `h`).**  On `(h,c₁]`
   the canonical score is `n(v) = K(1−h/v)` (LIVE_BLOCK) and the level is
   `u = v/h` exactly (deep-survival §3 tightness), so
   `n = K(u−1)/u` and, for `x₀ ≤ x = c₁/h−1`,
   `{u < 1+x₀} = {v < h(1+x₀)} = {n < Kx₀/(1+x₀)}`.  Hence the
   below-threshold depth-2 score is capped by
   `N_< ≤ n*·mass{u<1+x₀} ≤ n*·(H−H₊) ≤ n*·α_hi(J_hi−M)` (ABOVE_COST),
   and any SECOND_LAYER score floor `N_lo` yields a deeper-mass floor
   **at the existing threshold** (not a deeper location):
   ```
   ΔW₂ ≥ [N_lo − n*_hi·α_hi(J_hi−M)]₊ / B_hi.
   ```
   Verified exactly (7,989 grid points; 400 random occurrence sets).
   At the leaf (diagnostic — `N_lo` is instantiated only for 242..258,
   gap G1): `ΔW₂_lo = 0.062409` with the source-faithful wiring, or
   `0.105015` with deep-survival's optimistic wiring — **both below the
   absorption capacity 0.598208, so the effective raise is exactly 0**.

4. **Needed raise quantified by exact directed replay**
   (`needed_raise.py`, exp mode = the valid deduction).  Holding all
   other leaf parameters fixed, the minimal `box_w` replacement that
   closes the leaf is
   **`W* = 2,247,212,663` (2.247213)** at N=2048 (full-sum gap exactly
   `−1` at `W*`, exactly `0` at `W*−1`; early-stop threshold identical;
   N=4096: `2,247,057,415`).  With the sound compounding channel
   (`box_mass` also raised to `max(M,W)`, valid since
   `H ≥ mass{level≥1+x₀}`): `W*_c = 2,031,359,235` (2.031359).  Therefore:
   - naive (unsound) needed raise: `W* − box_w = 0.437917`;
   - **sound** needed deeper floor: `ΔW₂ ≥ W* − w_H = 1.036125`
     (exactly the naive raise plus the absorption capacity 0.598208);
   - the derivable `ΔW₂_lo` covers **6.0%** (source-faithful) / **10.1%**
     (optimistic wiring) of the sound need, and even the unsound naive
     add of the full derivable floor leaves full-sum gaps of
     300,452 / 266,396 (baseline 350,354).

5. **Precise impossibility (leaf-conditional).**  No sound certificate
   that raises `W` at `x₀` via a deeper-mass floor `ΔW₂` can close the
   seam leaf unless `ΔW₂ ≥ 1.036125` (or `≥ W*_c − w_H = 0.820272` with
   the `box_mass` compounding).  The inherited score-vs-level machinery
   derives at most `0.105015` (diagnostic upper end), which is (a) fully
   absorbed by the ABOVE_COST branch already inside `box_w`, and
   (b) an order of magnitude below the need.  Gap G3 therefore **cannot
   close the `[30,32]` seam leaf** through the live/prefix split with
   the inherited certificates; closing it needs a deeper-mass certificate
   roughly 10–16× stronger than anything the inherited score bounds
   convert, or a different mechanism (e.g. the `r>0` physics of
   [lower-activation-seam](../lower-activation-seam/README.md)).

**Certification scope.**  Only the reported seam leaf was traced and
replayed.  Every `N_lo`-derived number is a diagnostic (gap G1); every
raise is a what-if (the real checker recomputes `box_mass/box_x/box_w`
per box — see §4 caveats).  No band-level claim is made.

## 1. Trace of `box_w` and `box_mass` from the generated source

`trace_boxes.py` transcribes the `if(L<=U){...}` block of `prove()` in
[generated_source.cpp](../lower-activation-seam/generated_source.cpp)
line-for-line (primitives imported read-only from
[startup-decay-valid](../startup-decay-valid/decay_valid.py): `md/dd`
floor, `mu/du` ceil) and runs it at the leaf's post-update coordinates
(startup-jumps §1.3 DEEP extract) with band `[30,32]`,
`low_mass = 1.2`.  **All three globals reproduce the C++ extract
exactly** — the transcription is exact, so the decomposition below is
the actual generated computation, not a model of it.

**`box_mass` candidates (running max; active term in bold):**

| term | value | note |
|---|---:|---|
| `radial_R0` | 1.732053 | INACTIVE_MASS (2): `(R0 + B·budget·j/(budget−j))/(B−R0)` floors `H` |
| `rp_plus_bonus` | 1.825683 | + SECOND_LAYER bonus (computed with branch-1 `w`, see §3) |
| `mix_s26/27/28` | 1.892086 / 1.898954 / 1.906403 | patched joint-trial mixes |
| `net_156…net_193b` | 1.904380 … 1.934048 | patched net combinations |
| **`net_210`** | **1.935869** | **active: `box_mass = max(1.2, 1.935869)`** |

All candidates are radial-form lower bounds on **`H` = total nonroot
weight** (all depths, live- and prefix-entered, repeats included —
WINDOW.md: "Nonroot occurrences, including repeats, are the low measure
`ν`… with total mass `H`").  Deeper live-entered weight is inside `H`.

**`box_w` branches:**

| branch | value | meaning | node set counted |
|---|---:|---|---|
| `w_H = dd(md(t,j0),t−j0)` | 1.211088 | HARMONIC (1) `aJ/(a−J)` with `a=t=haz`, `J=j₀` (COUPLED_PRICE: `W=τj₀/(τ−j₀)`) | **depth-1 only** (live root children `z_i`) |
| `w_A = mass − mu(alpha,E)` | 1.809296 | ABOVE_COST: `H₊ ≥ M − α_hi(J_hi−M)`, `α=0.018874`, `E=J_hi−M=6.706025` | **`H₊` = all mass at `v≥c₁` = depth-1 + deeper live-entered** (+ prefix `≥c₁`) |
| `box_w = max` | **1.809296** | **branch 2 active** | aggregate of `H₊` |

The `alpha` patch condition `p > mu(L,U+R)` holds at the leaf
(`20.969 > 0.388`).  ABOVE_COST.md states the bound and its use:
"The resulting lower bound `M−α_hi(J_hi−M)` can be maximized with the
first-level weight floor… WINDOW and INITIAL_RATIO use it since their
level is at least `E(c₁)/(Fy)=1+x`.  The same inequalities apply to this
subset of the low measure **without counting any occurrence twice**."
The generated source wires exactly this: `w=max(w, mass−mu(alpha,E))`
after the SECOND_LAYER bonus line (which still sees branch-1 `w` — see
§3), before the TANGENT_PRICE `x` iteration
(`x_iter` converges to `box_x=0.335350` in 10 steps).

**Consequence for G3.**  "Which live-entered deeper weights are already
counted": **all of them** — inside `box_mass` (as part of `H`) and
inside `box_w`'s active ABOVE_COST branch (as part of `H₊`, aggregated
with depth-1).  None is inside `w_H`.  Any proposal to "add the deeper
live-entered mass to `box_w`" must therefore clear §2's rule, not the
naive add.

## 2. The no-double-count rule (absorption theorem)

**Setup.**  Let `S = {nonroot occurrences at level ≥ 1+x₀}`,
`D₁` = depth-1 occurrences, `H₊ = {v ≥ c₁}`.  Inherited implications
(THREE_LIVE, ABOVE_COST, location lemma `u ≥ v/h`, `x₀ ≤ x`):
`D₁ ⊆ H₊ ⊆ S`.  Floors: `w_H ≤ mass(D₁)` (HARMONIC),
`w_A ≤ mass(H₊)` (ABOVE_COST), `ΔW₂ ≤ mass(depth-2 ∩ S)` (any deeper
floor at the existing threshold).

**Theorem.**  (i) `mass(S) ≥ max(w_A, w_H + ΔW₂)`, and this is tight.
(ii) The naive `mass(S) ≥ max(w_H, w_A) + ΔW₂` is false in general; it
is sound iff `w_H ≥ w_A` or the `ΔW₂`-set is disjoint from `H₊`
(prefix-near only).  (iii) When `w_A ≥ w_H`, the effective raise is
`max(0, w_H + ΔW₂ − w_A)`: every `ΔW₂ ≤ w_A − w_H` is fully absorbed.

**Proof sketch.**  (i) `D₁` and `depth-2 ∩ S` are disjoint subsets of
`S`, so `mass(S) ≥ mass(D₁) + mass(depth-2∩S) ≥ w_H + ΔW₂`; also
`H₊ ⊆ S` gives `mass(S) ≥ w_A`.  Tightness: put `mass(D₁)=w_H` inside
`H₊` with `mass(H₊)=w_A`, make all of `ΔW₂` live-entered (inside `H₊`)
and prefix-near mass zero — then `mass(S) = max(w_A, w_H+ΔW₂)` exactly.
(ii) Same configuration with `w_A > w_H` and `ΔW₂ > 0` gives
`mass(S) = w_A < w_A + ΔW₂ = max(w_H,w_A) + ΔW₂`.  (iii) Immediate.

**Exact verification** (`split_bound.py` Test 3, `Fraction` arithmetic):
sound rule held in **600/600** random configurations (random depths,
`above_c1`/`in_S` flags respecting the implications, random weights and
floors); naive add **violated in 111/600**; deterministic tight
counterexample asserted (`mass(S)=2 < max(1,2)+1=3` while the sound rule
gives equality `2 ≥ max(2, 1+1)`).

**Prefix-near exception.**  A floor `ΔW_pn` on
`{h(1+x₀) ≤ v < c₁}` (level in `[1+x₀, 1+x)`, below `c₁`) is disjoint
from both `D₁` and `H₊`, so it combines **additively** with both
branches: `mass(S) ≥ box_w + ΔW_pn`.  This is the only avenue where the
naive add is automatically sound — but no inherited certificate bounds
`ΔW_pn` either (that is the missing live/prefix split itself), and §3
shows the score route cannot isolate it.

## 3. Independent bound via score-vs-level near `h`

**Derivation.**  On `(h, c₁]` there are no positive-cost gains, so the
canonical score is `n(v) = max(0, K−M/(qv)) = K(1−h/v)` (LIVE_BLOCK;
`h = M/(qK)`), and only the zero-cost group contributes to `E`, so the
level is `u(v) = E(v)/E(h) = v/h` **exactly** (deep-survival §3
tightness).  Hence `n = K(u−1)/u` and, for any certified `x₀ ≤ x`:

```
v < h(1+x₀)  ⟺  u < 1+x₀  ⟺  n(v) < n* := K·x₀/(1+x₀)      (on (h,c₁])
```

Splitting the SECOND_LAYER depth-2 score `N = Σ_{depth2} w·n_v` at the
threshold and using `n_v ≤ B` (score ceiling) above it:

```
N_<  = Σ_{depth2, u<1+x₀} w·n_v  ≤  n*·mass{depth2, u<1+x₀}
     ≤ n*·mass{u<1+x₀}  ≤  n*·mass{v<c₁} = n*·(H−H₊)
     ≤ n*_hi · α_hi·(J_hi−M)          (ABOVE_COST: H−H₊ ≤ α(J−H))
ΔW₂ := mass{depth2, u≥1+x₀} ≥ [N_lo − n*_hi·α_hi(J_hi−M)]₊ / B_hi.
```

Every step is directed (Test 4 fixed-point; Tests 1–2 exact `Fraction`:
7,989 grid points for the identity/equivalence, 400 random sets for the
cap and the set inclusion `{u<1+x₀} ⊆ {v<c₁}`).

**Leaf evaluation (diagnostic, gap G1):**

| quantity | value |
|---|---:|
| `n*_hi = du(mu(K,box_x), U+box_x)` | 0.108146 |
| `α_hi(J_hi−M) = mu(alpha, E_pre_alpha)` | 0.126573 |
| `N_lo`, source-faithful wiring (`w = w_H` in the bonus slot) | 0.330415 |
| `N_lo`, deep-survival wiring (`w =` final `box_w`) | 0.546640 |
| `ΔW₂_lo` source-faithful | **0.062409** |
| `ΔW₂_lo` deep-survival wiring | **0.105015** |
| absorption capacity `w_A − w_H` | 0.598208 |
| sound `W_new = max(w_A, w_H+ΔW₂_lo)` | = `box_w` (raise **0**) both wirings |

**Wiring flag (a second double-count trap).**  The generated source
computes the SECOND_LAYER `bonus` line **before** the ABOVE_COST alpha
patch, so the `w` in its `mu(P,K)−l−w−U` slot is the branch-1 HARMONIC
floor — matching SECOND_LAYER.md ("`W≤W₁` is the first-level HARMONIC
floor") and ABOVE_COST's own warning ("Use this only after the
SECOND_LAYER calculation, which needs the first level itself").  Feeding
the final `box_w` (= the `H₊` floor, which aggregates deeper mass) into
that slot is optimistic and unsound in general (`H₊`'s floor is not a
first-level floor: `H₊ ≥ W₁` always).  deep-survival's §5 diagnostic
used the final `box_w` there (giving `N_lo = 0.546640`); the
source-faithful value is `0.330415`.  Both are reported above; the
conclusion is unchanged.

## 4. Needed raise at the seam (exact directed replay)

`needed_raise.py` uses the read-only exact replica
([decay_valid.py](../startup-decay-valid/decay_valid.py), exp mode = the
valid deduction), asserts the baseline (N=2048 full-sum gaps 353,425
linear / 350,354 exp), verifies monotonicity of the total in `box_w` on
a 7-point grid, then binary-searches the minimal closing `W*`:

| mode | minimal closing `W` | gap at `W` | gap at `W−1` |
|---|---:|---:|---:|
| N=2048 full-sum | **2,247,212,663** (2.247213) | −1 | 0 |
| N=2048 early-stop | 2,247,212,663 | pass | fail |
| N=4096 full-sum | 2,247,057,415 (2.247057) | −1 | 0 |
| N=2048 full-sum, `box_mass` also raised to `max(M,W)` (sound: `H ≥ mass(S)`) | 2,031,359,235 (2.031359) | −1 | 0 |

**Needed raise, naive vs sound:**

| quantity | value |
|---|---:|
| naive `W* − box_w` (unsound add, §2) | 0.437917 |
| absorption capacity `w_A − w_H` | 0.598208 |
| **sound need `ΔW₂ ≥ W* − w_H`** | **1.036125** |
| sound need with `box_mass` compounding `W*_c − w_H` | 0.820271 |
| derivable `ΔW₂_lo` (source-faithful / optimistic) | 0.062409 / 0.105015 |
| coverage of the sound need | 6.02% / 10.14% |
| full-sum gap at naive what-if `box_w + ΔW₂_lo` | 300,452 / 266,396 (fail; baseline 350,354) |
| full-sum gap at sound `W_new = max(w_A, w_H+ΔW₂_lo)` | 350,354 (= baseline; raise 0) |

**What-if caveats (direction of each channel).**  (i) Holding `box_x`
fixed while raising `W` is **optimistic**: in the real checker the
TANGENT_PRICE iteration `E = J_hi−M−x·W` shrinks as `W` grows, so the
recomputed `box_x` would be smaller and the subtraction weaker — the
true needed raise is larger than `W* − box_w` in this channel.
(ii) Holding `box_mass` fixed is **conservative**: `H ≥ mass(S) ≥ W`
soundly allows `M_new = max(M, W)`, which lowers `B₀` and helps (the
compounded `W*_c` row quantifies this: −0.215853).  (iii) The real
checker recomputes all three globals per box; nothing here is a
certificate.

## 5. Precise impossibility statement

**Lemma (absorption, §2).**  With branch 2 active, any deeper-mass floor
`ΔW₂` raises the certifiable `W` at `x₀` by `max(0, w_H + ΔW₂ − w_A)`
and nothing else; the naive add overcounts by `min(ΔW₂, w_A−w_H)`.

**Lemma (score-vs-level cap, §3).**  Any deeper-mass floor at `x₀`
derived from a SECOND_LAYER score floor `N_lo` through the inherited
machinery (score ceiling `B`, ABOVE_COST below-`c₁` mass bound) obeys
`ΔW₂ ≤ [N_lo − n*_hi·α_hi(J_hi−M)]₊/B_hi` — this route cannot isolate
the prefix-near part (§2 exception), so no better combination is
available from it.

**Theorem (leaf-conditional impossibility).**  At the `[30,32]` seam
leaf: closing the leaf requires `W ≥ W* = 2.247213` (exact replay), i.e.
a sound deeper floor `ΔW₂ ≥ W* − w_H = 1.036125` (or `≥ 0.820272` with
the `box_mass` compounding).  The inherited machinery derives
`ΔW₂ ≤ 0.105015` (diagnostic upper end, gap G1), which is below the
absorption capacity `0.598208` — so its effective raise is **exactly
zero** — and below the need by a factor of **9.8–16.6**.  Even the
unsound naive add of the full derivable floor leaves a full-sum gap of
266,396.  Hence no certificate of the G3 form (raise `W` at `x₀` via a
live/prefix split of deeper mass) derivable from the inherited
score-vs-level relations can close the seam leaf.  ∎

**What would be needed instead.**  A deeper-mass certificate an order of
magnitude stronger than the score conversion provides (e.g. a direct
mass floor on `H₊ \ D₁` or on the prefix-near set, not via `N/B`), or a
mechanism outside G3 entirely (the `r > 0` strictness of
[lower-activation-seam](../lower-activation-seam/README.md) §1 closes the
band at `r_min ≥ 0.005`; the K-decay mass floor of
[startup-jumps](../startup-jumps/README.md) §2 needs `b ≥ 1.30` vs the
certifiable 1.20).

## 6. Gaps and scope

- **G1 (instantiation) unchanged.**  `N_lo` is proved only for 242..258;
  every `N_lo`-derived number here is a diagnostic at the 98..109
  conventions.  The impossibility theorem is therefore leaf-conditional
  on the diagnostic `N_lo`, but the absorption theorem (§2) and the
  needed-raise quantification (§4) are exact and unconditional.
- **Leaf-only scope.**  Only the reported seam leaf was traced and
  replayed; the 6 neighbor boxes of startup-decay-valid §5 were not
  re-traced (their `w_H`/`w_A` decomposition is not extracted).
- **What-if status.**  All raises are what-ifs with the channel
  caveats of §4; no inherited source was edited.
- **Prefix-near avenue open in principle.**  §2's exception shows a
  prefix-near mass floor would add soundly to `box_w`; no inherited
  note bounds it, and §3 shows the score route cannot isolate it.  This
  remains the only theoretically clean G3 sub-avenue, but §4 shows it
  would need `ΔW_pn ≥ 0.437917` of *disjoint* mass (`≥ 0.222063` with
  the `box_mass` compounding) — far beyond anything derivable.

## 7. Reproduction

```sh
cd unified-k/general-lab/live-survivor-split

python3 -B trace_boxes.py     # exact replication of prove()'s L<=U block at
                             # the leaf; asserts box_mass/box_x/box_w match
                             # the C++ extract; writes trace_results.json
python3 -B split_bound.py     # exact Fraction tests 1-3 (score-vs-level,
                             # below-threshold cap, absorption rule) + leaf
                             # diagnostics; writes split_bound_results.json
python3 -B needed_raise.py    # baseline assertion, monotonicity, exact
                             # binary search for W*, naive vs sound need;
                             # writes needed_raise_results.json
```

`trace_boxes.py` imports primitives read-only from
`../startup-decay-valid/decay_valid.py`; `split_bound.py` and
`needed_raise.py` additionally read `trace_results.json` /
`split_bound_results.json` produced by the earlier steps (run in the
order above).

## 8. Files

- [README.md](README.md) — this note.
- [trace_boxes.py](trace_boxes.py) — line-for-line replication of the
  generated `prove()` `L<=U` block at the leaf; asserts bit-exact
  reproduction of `box_mass/box_x/box_w`; decomposes every `mass`
  candidate and both `box_w` branches.
- [trace_results.json](trace_results.json) — the decomposition.
- [split_bound.py](split_bound.py) — exact `Fraction` verification of
  the score-vs-level identity and threshold equivalence (Test 1), the
  below-threshold score cap (Test 2), the absorption/no-double-count
  rule with tight counterexample (Test 3), and directed leaf diagnostics
  of `ΔW₂_lo` under both wirings (Test 4).
- [split_bound_results.json](split_bound_results.json) — test counts and
  leaf diagnostics.
- [needed_raise.py](needed_raise.py) — exact directed replay: baseline
  assertion, monotonicity check, binary search for the minimal closing
  `W*` (N=2048 full-sum/early-stop, N=4096, and the `box_mass`-compounded
  variant), naive vs sound needed raise, certifiable-vs-needed coverage.
- [needed_raise_results.json](needed_raise_results.json) — all replay
  numbers.
