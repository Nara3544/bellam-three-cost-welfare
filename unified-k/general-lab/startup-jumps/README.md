# Startup jumps: closing the k=100..109 [30,32] seam via finite-cost dynamics

> **Scope correction.** The exponential kernel identity is valid for a
> buyer that is still eligible at the comparison level. The integral
> step in §2 counts the full low-buyer mass as eligible. It can therefore
> subtract too much, including for an atom at level 1. The reported gap
> reduction is a diagnostic of that stronger predicate. A valid
> replacement uses a certified lower bound on mass above a later level,
> as derived below.

## Verdict

Two new results for the unresolved `[30,32]` startup leaf at
`(p,k,r,L) ≈ (20.969, 0.431, 0, 0.388)`:

1. **Threshold reconciliation (resolved).** The diagnostic pointwise
   threshold `r* ≈ 0.01628` (lower-activation-seam/README.md §2.1) and
   the band-level pass at `r_min = 0.005` (§2.2) are **not contradictory**:
   they test different parameter sets.  The Python pointwise test passes
   `box_x=0, box_w=0` to the integral replica, omitting the WINDOW and
   INITIAL_RATIO slope reductions that C++ `prove()` computes in its
   `L<=U` block.  At the actual unresolved leaf the C++ uses
   `box_x ≈ 0.335`, `box_w ≈ 1.809`, `box_mass ≈ 1.936`.  With these
   correct parameters the pointwise threshold drops to
   **`r* ≈ 0.00139`**, well below the band-level `0.005`.  No claim error.

2. **K-decay inequality (new, rigorous, 91% gap reduction).** On the
   startup hole `P = p` is constant, so the projected kernel satisfies
   the **exact** decay `K(1+s,u) = 1 - exp(s/p)·(1 - K(1,u))`.
   This tightens the FINITE_GAP second cell bound
   `deficit ≤ g·(J-6/5)/q` to
   `deficit ≤ g·[(J-6/5)/q - (exp(s/p)-1)·(b-(J-b)/q)]`.
   At the leaf this reduces the full-sum gap from **353,425 to 32,944**
   (91% reduction) with the certified mass floor `b > 6/5`.
   The seam closes completely (`gap = -7,980`) if the mass floor can be
   raised to `b ≥ 1.30`; the existing mass check certifies only `b > 1.20`
   (verified by re-running the branch-and-bound at higher thresholds).

All files are confined to this directory.  No inherited source or
certificate was edited.  No git operation or delegation was used.

## 1. Threshold reconciliation

### 1.1 The discrepancy

| Test | Parameters | Threshold |
|---|---|---|
| Pointwise (refine_threshold.py) | `box_x=0, box_w=0` | `r* ≈ 0.01628` |
| Band-level (directed_exclusion.py) | C++ computes `box_x, box_w` | passes at `r_min = 0.005` |

### 1.2 Root cause

The C++ `prove()` function computes `box_mass`, `box_x`, `box_w` in its
`L<=U` block (executed at the leaf since `L ≈ 0.388 < 1`).  These enable
two additional slope reductions in `integral()`:

```cpp
slope -= md(dd(min(a,box_x),P), max(0,box_w-slope));       // WINDOW
if(top<box_x && del+top>0){ ... slope -= dd(save,del+top); } // INITIAL_RATIO
```

The Python pointwise test (`refine_threshold.py`, `explore_r_direction.py`)
passes `box_x=0, box_w=0`, disabling both reductions.  This makes the
Python test **more conservative** (higher integral upper bound, harder to
pass), explaining the higher threshold.

### 1.3 Extracted leaf parameters

Patching the generated C++ to print debug output at the unresolved leaf
(`extract_leaf_params.py`):

```
UNRESOLVED p=20969373267 k=430612371 r=0 L=388389314
          bm=1935868610 bx=335350223 bw=1809295841
DEEP       p=20969373267 P=20969861837 k=430612371 K=430631494
          r=0 R=2195 l=388389314 L=388408202
          bm=1935868610 bx=335350223 bw=1809295841
          beta=393353031 pr=870000000 er=80870000
```

### 1.4 Corrected threshold

`reconcile_threshold.py` replicates the integral test with the exact C++
box parameters and sweeps `r`:

| Parameters | `box_mass` | `box_x` | `box_w` | Threshold `r*` |
|---|---:|---:|---:|---:|
| Old Python | 1.200 | 0 | 0 | `≈ 0.01496` |
| **C++ actual** | **1.936** | **0.335** | **1.809** | **`≈ 0.00139`** |

The corrected threshold `0.00139` is consistent with the band-level pass
at `r_min = 0.005`.  The original `0.01628` was an artifact of the
omitted slope reductions, not a physical threshold.

## 2. The K-decay inequality

### 2.1 Statement

**Proposition (K-decay on the startup hole).**  On the startup hole
`[1,d)`, `P = p` is constant (LEVEL.md: "P is constant between contacts").
The projected curve satisfies `(log Ȳ)' = -1/P = -1/p`, hence
`Ȳ(1+s) = Ȳ(1)·exp(-s/p)`.  For any low level `u ≥ 1+s`:

```
K(1+s,u) = 1 - Ȳ(u)/Ȳ(1+s)
         = 1 - exp(s/p)·Ȳ(u)/Ȳ(1)
         = 1 - exp(s/p)·(1 - K(1,u))
```

This is an **exact equality**, not an inequality.  Using
`exp(s/p) ≥ 1 + s/p`:

```
K(1+s,u) ≤ K(1,u) - (s/p)·(1 - K(1,u))
```

Integrating against `dQ(u)` over `u ≥ 1+s` and using the BRIDGE §5 budget
`b + q·∫K(1,u)dQ(u) ≤ J` with `Q_tot = b` (all low types have level ≥ 1):

```
∫K(1+s,u)dQ(u) ≤ (J-b)/q - (exp(s/p)-1)·(b - (J-b)/q)
```

provided `b > (J-b)/q` (otherwise the correction is negative and the
original bound is kept).

### 2.2 Application to the FINITE_GAP slope bound

FINITE_GAP.md §"A second upper bound" gives the cell slope coefficient
`(J-6/5)/q - m₀/p₊`, using `b ≥ 6/5` and `K(1+s,u) ≤ K(1,u)`.

The K-decay inequality replaces `K(1+s,u) ≤ K(1,u)` with the tighter
`K(1+s,u) ≤ K(1,u) - (exp(s/p)-1)·(1-K(1,u))`, yielding the corrected
coefficient:

```
slope_new(s) = (J-6/5)/q - (exp(s/p)-1)·max(0, b-(J-b)/q) - m₀/p₊
```

With the certified floor `b ≥ 6/5` and `q ≥ q_lo = p/(1+R)`:

```
correction_floor = max(0, 6/5 - (J_hi-6/5)/q_lo)
slope_new(s) = slope_orig - (exp(s/p)-1)·correction_floor
```

### 2.3 Rigorousness

1. `(log Ȳ)' = -1/P` holds by definition of the projected curve
   (LEVEL.md §1, BRIDGE.md §1).
2. `P = p` on `[1,d)` because the startup hole has `P` constant
   (LEVEL.md: "P is constant between contacts").
3. `exp(x) ≥ 1+x` for all real `x` (convexity of exp).
4. `K(1+s,u) ≤ K(1,u)` for `u > 1+s` (BRIDGE §5), so `1-K(1,u) ≥ 0`
   and the correction term has the correct sign.
5. `b ≥ 6/5` is the certified mass floor (FINITE_GAP.md, mass check
   re-verified in `mass_floor.py` at threshold 1.20: PASS, 79 boxes).
6. `∫K(1,u)dQ(u) ≤ (J-b)/q` is BRIDGE §5's budget inequality
   `b + q∫K(1,u)dQ(u) ≤ J`.
7. `Q_tot = b` because every low type has level at least 1 almost
   surely (BRIDGE.md §1: "every low type has level at least 1 almost
   surely because E(v) < λ(A+E(v)) below 1").

### 2.4 Numerical effect at the leaf

`k_decay_mass.py` computes the full integral sum (N=2048, no early
stopping) with the K-decay correction at various mass floors:

| `b` floor | correction floor | full sum | gap | pass? |
|---:|---:|---:|---:|:---:|
| 1.20 (certified) | 0.8451 | 7,576,847 | **+32,944** | no |
| 1.25 | 0.8975 | 7,556,420 | +12,517 | no |
| **1.30** | **0.9499** | **7,535,923** | **-7,980** | **yes** |
| 1.40 | 1.0546 | 7,494,682 | -49,221 | yes |

Without K-decay the full-sum gap is **353,425**.  The K-decay inequality
at the certified floor `b=1.20` reduces this by **91%** to 32,944.

### 2.5 Mass floor certification limit

`mass_floor.py` re-runs the FINITE_GAP mass-check branch-and-bound at
higher thresholds:

| threshold | boxes | result |
|---:|---:|:---:|
| 1.20 | 79 | PASS |
| 1.22 | 256 | FAIL at t≈0.496 |
| 1.30 | 82 | FAIL at t≈0.605 |

The maximum certifiable floor is **B = 1.20** (matching the existing
FINITE_GAP certificate).  The K-decay inequality needs **B ≥ 1.30** to
fully close the leaf.  The remaining gap requires an additional
improvement (see §4).

## 3. What was tried and did not work

### 3.1 Within-cell Jensen gap (sawtooth variation)

`sawtooth_gap.py` computes the exact integral of `Φ(g,d)` over linear
segments `g(s) = g₀ + s` vs the Jensen bound `Φ(g₀+v/2)·v`.  The gap is
`O(v³)` per cell, `O(L³/N²) ≈ 1.4×10⁻⁸` total at N=2048 -- **five orders
of magnitude smaller** than the remaining gap.  The sawtooth structure
alone does not close the seam.

### 3.2 R-coupled cap

`coupled_cap.py` evaluates the cap at the actual `r` (using
`del = p·r/(1+r)`) instead of the box maximum `R` (using
`del = P·R/(U+R)`), and couples with the RHS term `md(base,r)`.
At the leaf the `r` range is already tiny (`[0, 2195]` at depth 68), so
the improvement is only **0.67%** (gap 353,425 → 351,058).  The box is
too tight in `r` for this coupling to help.

### 3.3 Bound dominance diagnosis

`diagnose_bounds.py` shows that at the leaf the **slope bound dominates**:
1640 of 1870 cells use the FINITE_GAP slope bound (90% of the sum), only
146 use `optimize()`.  This is why the K-decay inequality (which
tightens the slope) is effective while cap-focused improvements
(r-coupling, Jensen gap) are not.

## 4. Path forward

The K-decay inequality reduces the gap by 91% but cannot close it alone
with the certifiable mass floor `b = 1.20`.  The remaining gap (32,944
full-sum, 121 at early stopping) requires one of:

**(a) Stronger mass floor.**  Re-run the mass check with additional
physics to certify `b ≥ 1.30`.  The current check uses
`H = (C+C/D)/(L-C) > 6/5` on `t ∈ [9/40,11/10]` at `K=501/124`.
Incorporating the tighter `k≥100` chord witness (`δ=181/5000` instead of
`δ=37/1000`) might raise the certifiable floor.

**(b) Better lower bound on `∫(1-K(1,u))dQ(u)`.**  The K-decay
correction is proportional to `b - (J-b)/q`, which uses the worst-case
budget tightness.  A quantitative strictness bound on the budget
inequality `b + q∫K(1,u)dQ(u) ≤ J` would enlarge the correction.

**(c) Second-order K-decay.**  Using `exp(s/p) ≥ 1 + s/p + (s/p)²/2`
adds a `(s/p)²/2` term to the correction.  At the leaf `s/p ≈ 0.01`,
this adds ~0.5% more correction -- insufficient alone but combinable
with (a) or (b).

**(d) Cross-cell sawtooth coupling for optimize()-active cells.**
The 146 optimize()-active cells (near the right endpoint) are not
affected by K-decay.  Enforcing that `g` is a single sawtooth function
across cells (rather than independently optimized per cell) could
tighten these cells.

## 5. Reproduction

```sh
cd unified-k/general-lab/startup-jumps

# Threshold reconciliation
python3 -B extract_leaf_params.py       # extract C++ box params at leaf
python3 -B reconcile_threshold.py       # corrected vs original threshold

# K-decay inequality
python3 -B k_decay.py                   # v1: per-cell diagnostic
python3 -B k_decay_mass.py              # mass floor sensitivity table
python3 -B mass_floor.py                # mass check at higher thresholds

# Negative results / diagnostics
python3 -B sawtooth_gap.py              # Jensen gap is negligible
python3 -B coupled_cap.py               # r-coupling gives only 0.67%
python3 -B diagnose_bounds.py           # slope bound dominates (90%)
```

## 6. Files

- [README.md](README.md) -- this note.
- [extract_leaf_params.py](extract_leaf_params.py) -- patches generated
  C++ to print `box_mass/box_x/box_w` at the unresolved leaf.
- [reconcile_threshold.py](reconcile_threshold.py) -- replicates the
  integral test with exact C++ box parameters; computes corrected `r*`.
- [k_decay.py](k_decay.py) -- K-decay inequality v1 with per-cell
  diagnostics at the leaf.
- [k_decay_v2.py](k_decay_v2.py) -- K-decay with midpoint/exact-exp/
  r-coupled variants; full-sum comparison table.
- [k_decay_mass.py](k_decay_mass.py) -- mass floor sensitivity: gap vs
  `b` floor, showing `b ≥ 1.30` closes the seam.
- [mass_floor.py](mass_floor.py) -- re-runs the FINITE_GAP mass-check
  branch-and-bound at higher thresholds; finds maximum certifiable
  `B = 1.20`.
- [sawtooth_gap.py](sawtooth_gap.py) -- within-cell Jensen gap analysis
  (negative result: gap is O(L³/N²), negligible).
- [coupled_cap.py](coupled_cap.py) -- r-coupled cap evaluation
  (negative result: only 0.67% improvement at depth-68 leaf).
- [diagnose_bounds.py](diagnose_bounds.py) -- per-cell bound dominance:
  slope bound active in 1640/1870 cells (90% of sum).

## Exponential decay with a later-level mass certificate

Extend the kernel by zero for u≤1+s, as in WINDOW. Let Z(s) be its
integral, B≥Z(0), and let the mass of buyers with u≥1+x₀ be at least W,
with x₀>0. For 0≤s<L take a=min(s,x₀). Those buyers qualify at level
1+a, with the identity valid at equality by continuity. The kernel
is nonincreasing as the comparison level rises. Thus on that set the
drop by level 1+s is at least
`(exp(a/p)−1)(1−K(1,u))`. On the rest its drop is nonnegative.
Consequently

```
Z(s) ≤ B − (exp(min(s,x₀)/p)−1)(W−B)₊.
```

A directed implementation may use a lower x₀, lower W, upper p and
upper B. The polynomial lower bound exp(x)−1≥x+x²/2 for x≥0
gives a rational refinement of WINDOW's linear slope reduction.
For an interval in s use its left endpoint. Whole-population mass
b can replace W only when that mass is certified to lie above the
comparison level used in the subtraction. For example a low-buyer
atom at u=1 has K(1,u)=K(1+s,u)=0 and contributes no decay.
