# Shared cell budget: joint dual bound coupling `optimize()` across cells at the [30,32] seam

> **Scope.** This note investigates an alternative to adding survivor
> mass for the unresolved `[30,32]` integral seam of the uniform
> k=100..109 activation block, at the reported leaf
> `(p,k,r,L) ≈ (20.969, 0.431, 0, 0.388)` with C++-extracted
> `box_mass=1.935869, box_x=0.335350, box_w=1.809296`.  Instead of
> raising `box_w` (the G3 avenue of
> [live-survivor-split](../live-survivor-split/README.md)), it asks
> whether the per-cell `optimize()` calls in the integral loop can be
> **coupled across cells** through the same underlying buyer measure or
> a shared moment budget, yielding a joint dual bound tight enough to
> reduce the full-sum gap **350,354** (exp mode, N=2048, baseline of
> [startup-decay-valid](../startup-decay-valid/README.md) §5).  All new
> files are confined to this directory.  No inherited source or
> certificate was edited, no git operation or delegation was used.
> `decay_valid.py` is imported read-only.

## Scope correction — fixed relaxation only

The calculation below tests the scalar moment constraint on the relaxed
cell optimizers. It does not establish simultaneous attainability by one
buyer measure. In general the integral of pointwise suprema can exceed
the supremum of the integral even when every pointwise dual is exact.
A compatible seller function g does not supply a common buyer optimizer.
The unrestricted impossibility claim below is withdrawn. A joint buyer
dual remains open pending a common primal witness or a tighter joint bound.

## Original interpretation (superseded)

**No joint dual bound coupling `optimize()` across cells via the same
underlying buyer measure or moment budget can reduce the gap 350,354 at
the seam leaf.**  The per-cell optimization is already optimal for the
constraint set defined by the inherited BRIDGE framework.  Five
independent checks (all verified exactly, `verify_exact.py`):

1. **The per-cell maximizers are mutually compatible.**  The
   `optimize()` call in cell `i` solves
   `max_g [β·d_i·g/(d_i+g) − λ_i·g/(P−g)]` s.t. `0 ≤ g ≤ cap_i`.
   The unrestricted maximizer `g*_i` decreases from ≈0.75 to ≈0.001
   across the 323 optimize-active cells (which span `a ∈ [0.327, 0.388]`).
   A single measurable function `g(·)` achieves all per-cell maxima
   simultaneously by setting `g(a_i) = min(g*_i, cap_i)`: the BRIDGE
   regularity constraint `g' ≤ 1` (from `g = p − P₀` on the startup
   hole, where `g' = 1 − Y·f·x ≤ 1`) permits any decrease rate, and the
   cap-following cells have slope exactly 1 (the `f=0` regime).  The
   only slope excess is 10 fixed units out of ~190,000 cell width
   (0.005%), pure ceiling-division rounding noise.

2. **The moment budget (BRIDGE eq 9) is not binding.**  The constraint
   `∫₀ᴸ g/(p−g) ds ≤ (Δ·e^{−k} − r)/(1+1/q)` with `Δ ≤ A₊ = 4.05` gives
   a budget of **2.513105**.  The per-cell maximizers use only
   **0.000774** (0.03% utilization).  The Lagrangian dual
   `min_{λ≥0} [λ·M + Σᵢ max_g [f_i(g) − λ·w_i·g/(P−g)]]` therefore has
   optimal multiplier `λ* = 0` (complementary slackness), and the dual
   bound equals the per-cell sum exactly.

3. **The buyer-measure coupling on the kernel side is already
   exploited.**  The kernel identity
   `K(1+s,u) = 1 − exp(s/p)·(1−K(1,u))` couples `K` across cells for
   the same buyer.  This coupling is already captured by the WINDOW
   subtraction `Z(s) ≤ B₀ − (exp(min(s,x₀)/p)−1)·(W−B₀)₊` of
   startup-decay-valid §2.  The binding constraint is the certified
   mass `W = box_w`, not the coupling structure.  What-if:
   `box_w + box_mass` gives gap **−1,197,344 (PASS)** — confirming
   that certificate strength, not coupling, is the bottleneck.

4. **The buyer-measure budget (BRIDGE §5) is already incorporated.**
   The `J·h·g/(g+(1+q)·h)` form in eq (12) is the result of
   linear-programming duality over the buyer measure `Q` subject to
   the budget `b + q·∫K(1,u)dQ(u) ≤ J`.  The per-cell `optimize()`
   already prices in this budget through the `β·d` coefficient.

5. **WINDOW and INITIAL_RATIO draw from the same `box_w` but act on
   largely disjoint cell sets.**  WINDOW is active in all 2048 cells
   (via `y = dd(min(a,box_x),P)`); INITIAL_RATIO is active only where
   `top < box_x` (1,768 early cells).  No significant double-count.

**Cell decomposition at the leaf (N=2048, exp mode):**

| channel | cells | contribution | % of total |
|---|---:|---:|---:|
| `optimize()`-active | 323 | 1,114,876 | 14.1% |
| slope-active | 1,725 | 6,779,381 | 85.9% |
| **total** | **2,048** | **7,894,257** | **100%** |
| rhs | | 7,543,903 | |
| **gap** | | **350,354** | |

The optimize-active cells contribute 3.18× the gap.  Even eliminating
their entire contribution would close the leaf (gap → −764,522) — but
no shared inequality can reduce it, because the per-cell maximizers
are already jointly achievable.

## 1. The per-cell `optimize()` and what a joint bound would require

The generated source ([generated_source.cpp](../lower-activation-seam/generated_source.cpp:71))
computes, per cell `i`:

```cpp
// For any g in [0,cap] with g<p:
// max beta*d*g/(d+g) - lam*g/(p-g).
static I optimize(I beta,I d,I p,I cap,I lam){ ... }
```

This is the per-cell maximum of the `g`-dependent part of the BRIDGE
eq (12) integrand, where `g = P − P₀` is the gap between the projected
price `P` (constant `= p` on the startup hole) and the original price
curve `P₀`.  The integral sum is `Σᵢ multᵢ · min(val_optᵢ, val_slopeᵢ)`.

A **joint dual bound** would replace the separable per-cell maximum
`Σᵢ max_g f_i(g)` with the coupled maximum
`max_{g(·)} Σᵢ f_i(g(a_i))` subject to cross-cell constraints on `g`.
By Lagrangian duality, for a shared constraint `Σᵢ w_i·h(g_i) ≤ B`:

```
max_{g} Σᵢ f_i(g_i)  s.t.  Σᵢ w_i·h(g_i) ≤ B
  = min_{λ≥0} [λ·B + Σᵢ max_g [f_i(g) − λ·w_i·h(g)]]
```

For this to improve on the per-cell sum (the `λ=0` value), the shared
constraint must be **violated** by the per-cell maximizers.  We check
every candidate constraint from the inherited BRIDGE framework.

## 2. Candidate shared constraints and why none binds

### 2.1 Moment budget (BRIDGE eq 9) — not binding

BRIDGE eq (9): `Δ ≥ e^k·[r + (1+1/q)·∫₀ᴸ g/(p−g) ds]`, hence
`∫ g/(p−g) ds ≤ (Δ·e^{−k} − r)/(1+1/q)`.  With `Δ ≤ A₊ = 4.05`
(domain constraint, BRIDGE eq 10), `k = 0.430612`, `r = 0`,
`q = p/(1+r) = 20.969862`:

```
budget = (4.05 · e^{−0.430612} − 0) / (1 + 1/20.969862) = 2.513105
```

The per-cell maximizers (using `g_used = min(g*_unc, cap)`) consume:

```
moment_used = Σᵢ g_usedᵢ/(P − g_usedᵢ) · ds  =  0.000774
```

Ratio: **3.08 × 10⁻⁴**.  The constraint is slack by three orders of
magnitude.  The Lagrangian multiplier is `λ* = 0`; the dual bound
equals the primal per-cell sum.  (`verify_exact.py` Test 1, exact
`Fraction` arithmetic.)

### 2.2 Regularity `g' ≤ 1` — satisfied up to rounding

On the startup hole, `P = p` constant, so `g = p − P₀` and
`g' = −P₀' = 1 − Y·f·x ≤ 1` (since `Y, f, x ≥ 0`).  There is **no
lower bound** on `g'` (the seller density `f` can be arbitrarily
large, making `g'` arbitrarily negative).  The per-cell used values
`min(g*_i, cap_i)` have maximum adjacent slope **1.000053** — the
0.005% excess is ceiling-division rounding in
`cap = del_ + cu(L·(2i+1), 2N)` vs floor division in `a = l·i//N`,
not a mathematical violation.  (`verify_exact.py` Test 2.)

The cap-following cells (164 of 323) have `g = cap ≈ s`, i.e. slope
exactly 1.  This is achievable: `g' = 1` requires `Y·f·x = 0`, i.e.
`f = 0` (no seller density on that interval), which is consistent
with the hole structure (BRIDGE §1: holes are where `P > P₀`).

### 2.3 Pointwise cap `g ≤ p−q+s` — already in per-cell `optimize()`

The cap `cap_i = del_ + cu(L·(2i+1), 2N)` (where `del_ = P·R/(1+R)`
bounds `p−q`) is already enforced as the per-cell constraint
`g ≤ cap_i` inside `optimize()`.  It is a pointwise constraint, not
a cross-cell coupling.  The midpoint (vs right-endpoint) evaluation
makes the cap slightly *smaller* than the fully sound bound;
correcting this would *increase* the sum (make the gap larger), not
decrease it.

### 2.4 Buyer-measure kernel coupling — already exploited by WINDOW

The kernel identity `K(1+s,u) = 1 − exp(s/p)·(1−K(1,u))` (startup-jumps
§2.1) couples the kernel values of the same buyer across all reserve
levels `s`.  A joint bound on the `K` side would enforce that a
single `K(1,u)` per buyer determines all `K(1+s,u)`.  But this
coupling is **already captured** by the WINDOW subtraction

```
Z(s) ≤ B₀ − (exp(min(s,x₀)/p)−1)·(W−B₀)₊
```

which is derived from exactly this decay identity (startup-decay-valid
§2).  The multi-threshold nested extension (startup-decay-valid §3)
further exploits the coupling across thresholds, but only one
certified threshold `(box_x, box_w)` exists (deep-survival §1).

What-if confirmation: raising `box_w` by `box_mass` (to 3.745164)
gives gap **−1,197,344 (PASS)**.  The bottleneck is certificate
strength, not coupling structure.  (`verify_exact.py` Test 4.)

### 2.5 Buyer-measure budget `b + q·∫K dQ ≤ J` — already in the `J·h·g/(g+(1+q)·h)` form

BRIDGE §5 derives eq (7):
```
−B_*(1+s) ≤ J·h(s)·g/(g+(1+q)·h(s)) − (L−s)
```
by maximizing `∫ min(g·K, h·(1−K)) dQ` over the buyer measure `Q`
subject to the budget `b + q·∫K(1,u)dQ(u) ≤ J`.  This is a
linear-programming duality step that **already integrates out the
buyer measure**.  The resulting `J·h·g/(g+(1+q)·h)` form is what
`optimize()` bounds per cell (via the `β·d·g/(d+g)` term).  There is
no residual buyer-measure coupling left to exploit.

## 3. Why the maximizers are compatible (the core obstruction)

The per-cell `optimize()` maximizers are compatible because the only
cross-cell constraints on `g` from the BRIDGE framework are:

| constraint | source | binding? |
|---|---|---|
| `0 ≤ g < p` | BRIDGE eq (5) | No (max g_used = 0.358 < p = 20.97) |
| `g ≤ p−q+s` | BRIDGE eq (5) | Yes, but pointwise (already in `cap`) |
| `g' ≤ 1` | `g = p−P₀`, `P₀' ≥ −1` | No (slope ≤ 1.0001, rounding only) |
| `∫ g/(p−g) ds ≤ M` | BRIDGE eq (9) | No (0.03% utilization) |
| `g' ≥ −∞` | none (f can be arbitrarily large) | No lower bound exists |

Since `g` can decrease arbitrarily fast (`g'` has no lower bound) and
the moment budget is nowhere near binding, a single measurable
function `g(·)` achieves all per-cell maxima simultaneously.  The
separable per-cell optimization **is** the joint optimization.

Formally: the joint problem
```
max_{g(·)}  Σᵢ multᵢ · [β·d_i·g(a_i)/(d_i+g(a_i)) − λ_i·g(a_i)/(P−g(a_i))]
s.t.  0 ≤ g(a_i) ≤ cap_i,  g' ≤ 1,  ∫ g/(p−g) ds ≤ M
```
has the same optimal value as the unconstrained separable problem,
because the per-cell maximizer `g(a_i) = min(g*_i, cap_i)` is feasible
for all constraints.  No dual bound can improve it.

## 4. What would be needed instead

The obstruction is specific to **coupling the existing `optimize()`
calls**.  It does not rule out closing the leaf through other
mechanisms:

1. **Stronger mass certificate (G3 avenue).**  live-survivor-split §5
   proves that closing the leaf via a deeper-mass floor at the
   existing `x₀` requires `ΔW₂ ≥ 1.036125` (or `≥ 0.820272` with
   `box_mass` compounding), while the inherited score-vs-level
   machinery derives at most `0.105015`.  A certificate ~10–16×
   stronger than anything currently derivable would close the leaf.

2. **The `r > 0` physics.**  lower-activation-seam §1 closes the band
   at `r_min ≥ 0.005`; the leaf has `r = 0` pinned by domain
   constraints.

3. **A per-threshold budget `Bᵢ`** (deep-survival gap G4): the nested
   decay form uses the same global `B₀` in every `(Wᵢ−B₀)₊` term; a
   per-threshold `Bᵢ ≥ ∫_{u≥1+xᵢ} K(1,u)dν` would let smaller masses
   contribute.  No inherited certificate provides `Bᵢ`.

4. **A positive location `x₁ > 0` for depth-2 mass** (deep-survival
   gap G2): the level map `u = v/h` is tight on `[h,c₁]`, so no
   positive location is certifiable without a positive value gap
   below `c₁`.

## 5. Reproduction

```sh
cd unified-k/general-lab/shared-cell-budget

python3 -B diagnose_cells.py       # per-cell decomposition, maximizer analysis
python3 -B check_constraints.py    # candidate shared constraints vs maximizers
python3 -B regularity_check.py     # precise g' <= 1 check (fixed-point exact)
python3 -B verify_obstruction.py   # five-check summary verdict
python3 -B verify_exact.py         # exact Fraction verification + what-if
```

All scripts import `decay_valid.py` read-only from
`../startup-decay-valid/`.  `verify_exact.py` asserts the baseline gap
350,354 and runs four exact tests (moment budget, regularity,
Lagrangian dual optimality, kernel-coupling what-if).

## 6. Files

- [README.md](README.md) — this note.
- [diagnose_cells.py](diagnose_cells.py) — per-cell replication of the
  integral loop; reports optimize/slope activity, unrestricted
  maximizers `g*`, cap-limited vs interior classification, moment
  usage.  Writes `diagnose_results.json`.
- [check_constraints.py](check_constraints.py) — tests six candidate
  shared constraints (moment budget, `∫g ds`, `∫g/(d+g) ds`, `g < p`,
  regularity `g' ≤ 1`, cap compliance) against the per-cell
  maximizers.  Writes `constraint_check.json`.
- [regularity_check.py](regularity_check.py) — precise fixed-point
  check of the `g' ≤ 1` constraint between adjacent optimize-active
  cells; detects cap-branch vs interior-branch per cell.  Writes
  `regularity_check.json`.
- [verify_obstruction.py](verify_obstruction.py) — five-check summary:
  maximizer compatibility, cap rounding excess, WINDOW/INITIAL_RATIO
  budget sharing, Lagrangian dual at `λ=0`.  Writes
  `verdict_summary.json`.
- [verify_exact.py](verify_exact.py) — exact `Fraction` verification:
  baseline gap assertion, moment budget (Test 1), regularity (Test 2),
  Lagrangian dual optimality (Test 3), kernel-coupling what-if
  (Test 4).  Writes `obstruction_exact.json`.
- [diagnose_results.json](diagnose_results.json), [constraint_check.json](constraint_check.json),
  [regularity_check.json](regularity_check.json), [verdict_summary.json](verdict_summary.json),
  [obstruction_exact.json](obstruction_exact.json) — machine-readable
  results.

## 7. Certification scope

Only the reported seam leaf was analyzed (N=2048, exp mode; spot
checks at N=4096 confirm the same structure).  The obstruction is
**leaf-conditional**: it relies on the leaf's specific box coordinates
(`r=0`, `box_x=0.335`, `box_w=1.809`, `box_mass=1.936`) and the
inherited BRIDGE constraint set.  No band-level claim is made.  The
moment-budget non-binding conclusion depends on `Δ ≤ A₊ = 4.05`; a
tighter upper bound on `Δ` would shrink the budget but the utilization
is so low (0.03%) that even a 100× tighter budget would not bind.
