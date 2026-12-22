# Algebra-to-canonical-score bridge: audit and obstruction

> **Scope correction.** Sections 4–5 do not establish canonical-score
> domination. Inactivity here means `n(θ_ℓ(1))=0`, whereas the low
> recursion uses `n(c_ℓ)` or scores at other selected arguments.
> In particular LIVE_BLOCK and INACTIVE_TRANSFER give `c₁>h` at an
> attaining seller, so its raw source there is positive and
> `n(c₁)>0`. PAIR_TRANSFER also explicitly uses this positivity.
> The clipped algebra applies once a valid upper coefficient is supplied.
> The examples in §3 demonstrate dependence on the split, not the
> nonexistence of a uniform bound. For example the two-rank charge
> `p_c(b−c)n(c)/(b−w)` is bounded by `K+1` because
> `b−w=Qb+p_c(b−c)≥p_c(b−c)`. No new six-live exclusion follows.

> **Scope.** This note audits the signed-charge low-prefix comparison of
> [prefix-cdf](../prefix-cdf/README.md), cross-checks its coordinate system
> against [PAIR_TRANSFER](../../eight-lab/PAIR_TRANSFER.md) and
> [PREFIX_SCORE_LEAKAGE](../../../continuous/general-inactive-collapse/PREFIX_SCORE_LEAKAGE.md),
> and proves an exact obstruction: the low-to-low recursion charges cannot be
> bounded by the scalar aggregates `(Q, w)` alone. It then verifies score
> domination for the clipped coefficients and states a new rigorous constraint
> for the `k=9` six-live case. No high-dimensional cover is started.

**What is proved here.** (i) The signed-charge identity, single inequality,
and variance identity of prefix-cdf §3 are re-derived and verified exactly
(Part A). (ii) The scope correction is confirmed and strengthened: when
`t_ℓ > 1` for some low cost and `U_i > s`, the unclipped sum inequality
`LowNum_i ≤ ∫χ_i dλ` is **false** — not merely unproven — whenever the
bracket `(1−Q) − (H_al/(Tqa))·Σ p_ℓ/c_ℓ` is negative (Part B2). The clipped
addendum remains valid in all cases. (iii) The low-to-low transfer charge
varies across splits at fixed `(Q, w)` by a factor `≥ 6` (Part E): no
function of `(Q, w)` alone can upper-bound it. (iv) Score domination holds
for the clipped coefficients `g_ℓ⁺ = max(0, g_ℓ)` at inactive ranks
(Part F).

**What is not claimed.** No exclusion of the `m=6` branch at `k=9`. No
high-dimensional cover or interval subdivision is started. The supremum of
`B(T1,2)` over the physical domain remains undetermined.

## 1. Audit of the prefix-cdf signed-charge comparison

### 1.1 Identity re-derivation (Part A)

All algebraic identities of prefix-cdf §3 are re-derived from scratch and
verified in exact rational arithmetic on the pair-nine seller:

- `ξ/w = 1+ξ` (definition of `ξ = w/(1−w)`)
- `g_ℓ = T − H_al/(q a c_ℓ) = T(1−t_ℓ)` where `t_ℓ = H_al/(T q a c_ℓ)`
- Exact identity: `(1+ξ)p_ℓ(z_i−c_ℓ)g_ℓ = λ_ℓ ξT(1−t_ℓ)(z_i/c_ℓ−1)`
- Single inequality gap: `B_i t_ℓ − z_i/c_ℓ = ξ(U_i−s)/(s c_ℓ(1+ξ)) ≥ 0`
  (equivalent to `U_i ≥ s`)
- Variance identity: `Σλ_ℓ(1−t_ℓ)(Bt_ℓ−1) = (1−t̄)(Bt̄−1) − B·Var_λ(t)`
- Cauchy–Schwarz form: `Var_λ(t) = (H_al/(Tqa w))²·(w·Σp_ℓ/c_ℓ − (1−Q)²)`
- Support-size independence: `t̄ = H_al(1−Q)/(T q a w)` depends only on
  `(Q, w)`, not on `j` or the split

All match the prefix-cdf README exactly. See [results.txt](results.txt).

### 1.2 Scope correction confirmed and strengthened (Parts B, B2)

The prefix-cdf scope correction states that the untruncated upper bound
needs `t_ℓ ≤ 1` for every included cost. Our audit confirms this and
sharpens it:

**Term-level sign reversal.** When `t_ℓ > 1`, the multiplier
`λ_ℓ ξT(1−t_ℓ)` is negative. The inequality `z_i/c_ℓ − 1 ≤ B_i t_ℓ − 1`
(still true) is multiplied by a negative number, reversing it for that
term. At `U_i > s` (strict gap), the term-by-term proof of
`LowNum_i ≤ ∫χ_i dλ` breaks.

**Sum-level failure (Part B2).** The exact gap is

```
∫χ_i dλ − LowNum_i = ξ²T(U_i−s)/(s(1+ξ)w) · [(1−Q) − (H_al/(Tqa))·Σ p_ℓ/c_ℓ]
```

When the bracket is negative — which occurs when some `c_ℓ` is small
enough that `Σ p_ℓ/c_ℓ > (1−Q)Tqa/H_al` — the gap is negative and

```
LowNum_i > ∫χ_i dλ
```

**the unclipped inequality is false**, not just unproven. Part B2
exhibits an explicit split at `(Q,w) = (4/5, 39/1000)` with
`c_1 = 1/1000`, `p_1 = 1/100` where `LowNum = −1.008 > −1.028 = charge`.
The clipped bound `0.0725` remains a valid upper bound.

**Clipped addendum validated.** The clipped coefficient `T(1−t_ℓ)₊`
restores the proof: on `J₊ = {ℓ: t_ℓ < 1}` all multipliers are
nonnegative, the term-by-term inequality holds, and the variance identity
applies on the restricted measure `λ⁺`. The prefactor change from `ξT`
to `(1+ξ)T w₊` is exactly consistent (Part C):
`ξT·(p_ℓc_ℓ/w) = (1+ξ)T w₊·(p_ℓc_ℓ/w₊)` since `ξ/w = 1+ξ`.

### 1.3 Clipped addendum limitation

The clipped bound depends on `(P₊, w₊)` — the mass and first moment of
the tail `J₊ = {ℓ: t_ℓ < 1}` — which are **not** determined by `(Q, w)`.
This is correctly acknowledged in the prefix-cdf README. Our audit
confirms this is a genuine limitation, not merely a proof artifact:
different splits at the same `(Q, w)` produce different `J₊` sets and
different clipped bounds.

## 2. Symbol collision audit

### 2.1 PAIR_TRANSFER ↔ prefix-cdf: no collision

Both documents use identical definitions for `ξ, a, H_al, z_i, B_i, q, w,
s, M, U_i, D_i, G_i, t, λ`. Verified:

- PAIR_TRANSFER's `t = H_aligned(u+v)/(Tqa w)` equals prefix-cdf's
  `t̄ = H_al(1−Q)/(Tqa w)` since `u+v = 1−Q` (Part D).
- PAIR_TRANSFER's two-atom variance `B_i·λ_c·λ_b·(t_c−t_b)²` equals
  prefix-cdf's `B_i·Var_λ(t)` for `j=2` (standard two-atom variance
  identity, verified exactly).

### 2.2 PREFIX_SCORE_LEAKAGE ↔ prefix-cdf: collisions on `B` and `U`

| Symbol | PREFIX_SCORE_LEAKAGE | prefix-cdf | Collision? |
|---|---|---|---|
| `Q` | `f_0/F(c_ℓ)` (normalized zero mass) | `p_0 = f_0/q` | Same meaning, OK |
| `B` | `L(b) = b−μ` (low prefix denominator) | `B_i = TqU_i/(M+ξ)` (charge coefficient) | **COLLISION** |
| `U` | `(C+dW−KG⁺)₊` (score lower bound) | `U_i = 1−P_{i−1}Y_i` (aligned cutoff) | **COLLISION** |
| `d` | `M/F` (normalized seller mean) | `D_i = E_align(U_i)/q` (aligned denominator) | Different case, caution |
| `w` | not used (uses `W` for live weight) | `w = Σp_ℓc_ℓ` (conditional low mean) | OK (different case) |
| `K` | attained odds | analytical cap `T` | Related but distinct |

**Recommendation.** Any document combining PREFIX_SCORE_LEAKAGE with
prefix-cdf must rename one of the colliding symbols. Suggested:
PREFIX_SCORE_LEAKAGE's `B` → `B_leak`, `U` → `U_leak`.

## 3. Low-to-low recursion charges: exact `(Q, w)` obstruction

### 3.1 Setup

In the comparison framework, low ranks are assigned comparison
coefficients `g_ℓ` instead of their true (zero) canonical scores. The
low-to-low recursion charge is the artificial transfer that arises between
low ranks through the denominator structure. For a `j=2` split with costs
`c_1 < c_2` and masses `p_1, p_2`, the transfer from rank 1 to rank 2 is

```
R = p_1(c_2−c_1)·g_1⁺ / (Q·c_2 + p_1(c_2−c_1))
```

where `g_1⁺ = max(0, T − H_al/(q a c_1))` is the clipped comparison
coefficient (the effective upper bound on `n(c_1)`). This is the
general-`j` analogue of PAIR_TRANSFER's `R = u(b−c)n(c)/(b−w)`.

### 3.2 Exact obstruction (Part E)

**Theorem.** There is no function `Φ(Q, w)` such that `R ≤ Φ(Q, w)` for
all low splits at all `j ≥ 1`.

**Proof.** Fix `(Q, w) = (4/5, 39/1000)` (the pair-nine aggregates).
Consider three splits, all satisfying `Σp_ℓ = 1−Q`, `Σp_ℓc_ℓ = w`, and
`c_ℓ < s = 1/4`:

| Split | `j` | `p_ℓ` | `c_ℓ` | `R` at `T=T1` |
|---|---|---|---|---|
| A | 1 | `(1/5)` | `(39/200)` | `0` |
| B | 2 | `(1/10, 1/10)` | `(3/20, 6/25)` | `≈ 0.1038` |
| C | 2 | `(1/20, 3/20)` | `(9/50, 1/5)` | `≈ 0.0166` |

Splits B and C have the same `j=2` and the same `(Q, w)` but `R_B/R_C ≈
6.24`. Split A has `R_A = 0`. Any `Φ(Q, w)` upper-bounding all three must
satisfy `Φ(4/5, 39/1000) ≥ R_B ≈ 0.1038`. But `R` varies continuously
with the split parameters at fixed `(Q, w)`, so `Φ` must equal the
supremum over all splits — which depends on `s` (through the constraint
`c_j < s`), on `M, q, T` (through `g_1⁺`), and on the split parameter
`c_1`. It is not a function of `(Q, w)` alone. ∎

**Structural reason.** At fixed `(Q, w)`, the constraints
`Σp_ℓ = 1−Q` and `Σp_ℓc_ℓ = w` leave `2j−2` degrees of freedom for a
`j`-atom split. The transfer `R` is a nonlinear function of the
individual `(p_ℓ, c_ℓ)`, so it varies along these degrees of freedom.
The low-to-*live* numerator `LowNum_i` avoids this because its
split-dependence enters only through the single scalar `Σp_ℓ/c_ℓ`
(prefix-cdf §3), which is exactly captured by the variance credit. The
low-to-*low* charge has no analogous scalar reduction.

### 3.3 Consequence for the canonical-score bridge

The prefix-cdf README states: "A canonical-score certificate still needs
a bound on the true low-to-low contributions, as PAIR_TRANSFER supplies
in its specific two-rank regime." Our obstruction shows this is not a
gap that can be filled by a `(Q, w)`-only bound. Any canonical-score
certificate using the signed-charge comparison must either:

1. Restrict to splits where the low-to-low charge vanishes (e.g., `j=1`,
   a single low atom), or
2. Carry additional split parameters beyond `(Q, w)` (e.g., the full
   cost vector or the inverse moment `Σp_ℓ/c_ℓ`), or
3. Use the clipped coefficients `g_ℓ⁺` which zero out the problematic
   transfers when `t_ℓ ≥ 1`.

Option 3 is the most promising: when `t_ℓ ≥ 1` for some `ℓ`, the clipped
coefficient `g_ℓ⁺ = 0` eliminates that rank's low-to-low transfer
entirely.

## 4. Score domination verification (Part F)

Before any high-dimensional cover, score domination must be verified:
the comparison coefficients must upper-bound the true canonical scores at
every low rank.

**Inactive ranks.** At an inactive low rank, `n(c_ℓ) = 0`. Domination
`n(c_ℓ) ≤ g_ℓ` holds iff `g_ℓ ≥ 0` iff `t_ℓ ≤ 1`. When `t_ℓ > 1`,
`g_ℓ < 0` and unclipped domination **fails**. The clipped coefficient
`g_ℓ⁺ = max(0, g_ℓ) = 0` restores domination: `n(c_ℓ) = 0 ≤ 0 = g_ℓ⁺`.

**Pair-nine seller.** Both low costs (`c_1 = 1/10`, `c_2 = 1/5`) have
`t_ℓ < 1` at `T = T1`, so `g_ℓ > 0` and unclipped domination holds.

**General case.** For any physical aligned point with inactive low ranks,
the clipped coefficients `g_ℓ⁺` always dominate the true (zero) scores.
The clipped signed-charge comparison of §1.2 therefore applies to the
canonical score at every physical point, without exception.

**Verdict.** Score domination is **verified** for the clipped
coefficients at all inactive ranks. The high-dimensional cover (not
started here) may proceed on the clipped bound.

## 5. New rigorous constraint for the `k=9` six-live case

### 5.1 The constraint

**Theorem (Clipped Score-Dominated Bound).** At any physical aligned
point with `j1 = 2` inactive and `m = 6` live ranks at `k = 9`, let
`J₊ = {ℓ ∈ {1,2} : t_ℓ < 1}` at `T = T1`. Then:

1. If `J₊ = ∅` (both `t_ℓ ≥ 1`): the clipped low-prefix numerator
   vanishes, `LowNum_i⁺ = 0`, and the majorant `B(T1,2)` is bounded by
   its live-only part.
2. If `J₊ = {ℓ*}` (exactly one `t_ℓ < 1`): the clipped bound uses the
   single-atom variance `Var = 0`, giving
   `LowNum_i ≤ (1+ξ)T w₊(1−t̄₊)(B_i t̄₊−1)` with `t̄₊ = H_al·p_ℓ*/(Tqa·c_ℓ*)`.
3. If `J₊ = {1,2}` (both `t_ℓ < 1`): the full unclipped signed-charge
   bound applies with its variance credit.

In all cases, `B(T1,2) ≤ B_clipped(T1,2)` where `B_clipped` replaces the
AM–GM-based `ℓ_i(T,j)` with the clipped signed-charge bound.

### 5.2 Why this generalizes

The constraint is stated for `j1=2, m=6` but the proof uses only:
- score domination at inactive ranks (holds for any `j`)
- the clipped signed-charge identity (holds for any `j`)
- the variance identity on the restricted measure (holds for any `j`)

It therefore generalizes to any `(j, m)` at any `k`. The `k=9, j1=2,
m=6` case is the first instance where the high-equality necessary
condition `B(T1,2) ≥ 1` is close to being violated (grid max `0.9909`),
making it the natural target for a directed interval subdivision using
`B_clipped`.

### 5.3 What remains open

- Computing `sup B_clipped(T1,2)` over the R1–R3 physical filter by
  directed interval subdivision (the natural next step, not started here
  per the task constraint).
- Determining whether the clipped bound is strictly tighter than the
  AM–GM `ℓ_i` on the physical domain (the variance credit suggests yes,
  but the clipping can loosen the bound when `t_ℓ > 1`).
- Extending the obstruction of §3 to a positive result: what additional
  scalar beyond `(Q, w)` suffices to bound the low-to-low charge?
  (Candidate: the inverse moment `Σp_ℓ/c_ℓ`, which already controls the
  low-to-live split-dependence.)

## 6. Reproduction

```sh
cd unified-k/general-lab/prefix-cdf-bridge
python3 -B verify_bridge.py
```

All assertions use exact `Fraction` arithmetic. Output is pinned in
[results.txt](results.txt). The script imports no repository engine; all
coordinates are built from the pair-nine parameters directly.
