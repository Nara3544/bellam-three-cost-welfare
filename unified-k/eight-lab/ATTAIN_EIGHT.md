# ATTAIN_EIGHT — Resolving residual R1: the attainment bridge at k=8

Worker: research sub-agent (attainment bridge). Scope: `unified-k/eight-lab/ATTAIN_EIGHT.md`
and `attain_eight*` only. No git, no delegation, single core, ≤2 agent hours.
Date: 2026-12-20.

---

## Resolution after comparing the two arguments

Use the attained odds K*=γ₈/(1−γ₈) throughout the branch
partition. [ADJACENT §§1–2](../../continuous/ADJACENT.md) and
[ATTAINMENT.md](ATTAINMENT.md) give the attaining seller and its
canonical high equality at K*. If the milestone fails, then
K*<204903/45097<K₊. The high score is strictly below one for
two or more inactive ranks by [MAP_R5 §11](MAP_R5.md), including
the positive debit in §9. Exactly one inactive rank is excluded
by the wave3 results collected in [ONE_INACTIVE](ONE_INACTIVE.md)
at these same odds. Thus any minimizing pair below the milestone
has full activation, subject to those dependencies. Transporting
a branch between K* and K_τ is unnecessary.

The compactness sketch below mentions that the top buyer value
is fixed at 1. Its probability can vary, so that normalization
alone gives no lower bound on the benchmark. ATTAINMENT derives
a uniform positive seller mean from the gap to γ₇. It also takes
the sequence of failing loss levels to 1−γ₈, which directly
gives optimality of the limit. The original discussion below
records the alternative fixed-milestone route.

## 0. Executive summary

**Residual R1** (ONE_INACTIVE.md §6): the wave3 chain (LIVE_BLOCK /
INACTIVE_STATIONARY / STRICT_RECORD / SHARED_RECORD / WEIGHTED_PENALTY) proves
exclusion of the l=1 branch for **attaining sellers** at the attaining odds
`K* = γ_8/(1−γ_8)`. The canonical finite-test framework
(PREFIX_REDUCTION Thm 3) produces an **arbitrary** normalized seller with high
test failure `S > 1` at the milestone odds `K_τ = 204903/45097 ≈ 4.543606`.
No proved bridge connects these two frameworks.

**This note's conclusions:**

1. **Compactness of canonical finite witnesses is rigorous.** The witness buyer
   from finite-support/THEOREM.md (E)–(F), after normalizing the high value to
   1, has all support in `[0,1]` (Theorem: support bound below). Loss is upper
   semicontinuous under weak seller+buyer convergence at each fixed reserve
   (ATTAINMENT.md §§2–3). First-best is continuous. So the slack
   `Slack(C,V,R) = E[L_C(R,V)] − λ_τ E[W_C(V)]` is upper semicontinuous in
   `(C,V)` at each fixed `R`, and the uniform strict slack `≥ ε > 0` survives
   to any weak limit pair.

2. **But compactness of witnesses does NOT yield an attaining seller.** The
   limit of failing sellers is a "maximal failing seller," not a seller
   attaining `γ_8`. The set `{C : S(C; K_τ) > 1}` is not the same as the set of
   near-minimizers for `γ_8`. Taking weak limits inside the former does not
   land in the latter.

3. **The attaining seller itself fails the high test at K_τ.** By SUPPORT.md §2,
   at the attaining seller `C*` (which exists with exactly 8 costs by
   ATTAINMENT.md + ADJACENT.md), the canonical test at any `λ < λ* = 1−γ_8`
   must fail at some high value `v > c_7`. Since `γ_8 < τ` implies
   `λ_τ = 1−τ < λ*`, the test fails at `λ_τ`. After normalizing the failing
   high value to 1, `S(C*; K_τ) > 1`. So the attaining seller **is** a failing
   seller at `K_τ` — but the wave3 chain evaluates stationarity at `K*`, not at
   `K_τ`.

4. **The K* vs K_τ gap is the precise residual.** The inactive prefix at `K_τ`
   is a subset of the inactive prefix at `K*` (since `n_K` is nondecreasing in
   `K`). The wave3 exclusions at `K*` do not transfer to `K_τ` without an
   additional monotonicity argument. If `r* = 0` at `K*` then `r = 0` at `K_τ`
   (cannot become inactive as K increases). If `r* = 1` at `K*` the wave3 chain
   excludes it. But if `r* ≥ 2` at `K*`, the value of `r` at `K_τ` can be
   `0, 1, …, r*` — and `r = 1` at `K_τ` is **not** excluded by the wave3 chain
   at `K*`.

5. **Stationary local maximization of the high score does not reproduce the
   wave3 stationarity conditions.** The wave3 variations (TERMINAL_GLOBAL's
   top-mass and top-price motions, INACTIVE_STATIONARY's affine price map) use
   the global attaining property: no variation can strictly improve the welfare
   ratio. Local maximality of `S(·; K_τ)` gives different derivative signs,
   because `S` is not the welfare ratio — it is the canonical high-test score,
   related to the welfare ratio only through the canonical envelope.

6. **Early lemma proposed in §7.** It isolates the exact monotonicity property
   that would close the bridge, stated so other agents can challenge it.

---

## 1. The two frameworks and the exact gap

### 1.1 Framework A: canonical finite test (arbitrary seller)

PREFIX_REDUCTION.md Theorem 3 (`[PROVED]`, all `k ≥ 2`, `τ < γ_{k−1}`):

if `γ_k < τ` then there exists a `k`-cost seller with distinct costs
`0 = c_0 < c_1 < … < c_{k−1} < 1`, strictly positive masses `f_i > 0`, shifted
mean `M > 0`, such that:

- `c_1 > ℓ_C = M/(f_0 K)` (lower activation gap),
- `N_K(c_{k−1}) < 1` (low prefix test passes),
- **High test fails at H = 1:** `S(C; K) := Σ_{i=1}^{k−1} f_i(1−c_i) n_K(θ_i(1)) > 1`.

The seller here is **arbitrary** — any seller that admits some buyer defeating
`τ` uniformly. No attainment, no stationarity.

### 1.2 Framework B: wave3 attaining-seller chain

TERMINAL_GLOBAL.md, LIVE_BLOCK.md, INACTIVE_STATIONARY.md, STRICT_RECORD.md,
SHARED_RECORD.md, WEIGHTED_PENALTY.md all begin with:

> "Take an **attaining seller** at k≥8 with the finite one-high buyer of
> continuous/ADJACENT §2, normalized high value 1…"

The attaining property is used for:

- **Existence of the finite one-high buyer** (ADJACENT.md §2, SUPPORT.md §2):
  requires global attainment of `γ_k`.
- **Stationarity variations**: TERMINAL_GLOBAL varies the top mass `b` and top
  profit `x`; INACTIVE_STATIONARY varies the first hazard via an affine price
  map. Each variation argues "the welfare ratio cannot strictly improve, since
  the seller already attains the infimum," yielding derivative sign conditions.

The output: certain inactive-prefix configurations are **impossible for an
attaining seller at `K* = γ_8/(1−γ_8)`**.

### 1.3 The gap

| | Framework A (PREFIX_REDUCTION) | Framework B (wave3) |
|---|---|---|
| Seller | Arbitrary with `S > 1` | Attaining `γ_8` |
| Odds | `K_τ = 204903/45097` | `K* = γ_8/(1−γ_8)` |
| Tool | Canonical envelope `n_K` | Stationarity variations |
| Output | High test failure exists | Certain `l` values excluded |

**R1**: No proved implication from " Framework A seller with `S > 1` and
inactive prefix `l`" to "Framework B seller with the same `l`" (or directly to
a contradiction).

---

## 2. What compactness of witnesses actually proves

### 2.1 Uniform support bound for canonical witnesses

**Theorem (support bound).** Let `C` be a normalized seller (`0 = c_0 < … <
c_7 < 1`, `f_i > 0`) and let the high test fail at `H = 1`:
`S(C; K) > 1`. Then the finite witness buyer `Q` from finite-support/THEOREM.md
(E)–(F), normalized to a probability measure `V`, has all support in `[0, 1]`.

*Proof.* The converse construction (F) builds `Q_x` recursively:
`Q_x = [δ_u + Σ_i Δ_i(u) Q_{T_i(u)}]/E(u)` where `u ≤ x` is a maximizer and
`T_i(u) ≤ d_i < u` are child thresholds. Values strictly decrease along every
edge. For the high-test failure at `v = 1 > c_7`, the root is `δ_1` and all
children are at `T_i(1) ≤ c_i < 1`. Every descendant is bounded by its parent.
Hence `supp(V) ⊆ [0, 1]`. The support size is at most `1 + Σ_{i=2}^7 2^{i−2} =
2^6 = 64` atoms (merged). ∎

**Consequence.** The normalized witness buyers form a tight family on the
compact interval `[0,1]`. No mass escapes to infinity. The "disappearing costs"
problem (`f_7 → 0` blowing up the `d_k/f_k` bound from THEOREM.md's attainment
section) is **avoided** by normalizing the high value to 1 *before* constructing
the witness, rather than after.

### 2.2 Upper semicontinuity of slack

**Theorem (USC of slack at fixed reserve).** Let `(C_n, V_n)` be normalized
seller-buyer pairs with `C_n → C` weakly on `[0,1]` and `V_n → V` weakly on
`[0,1]`. Then for every fixed `R ≥ 0`:

```
limsup_n  E[L_{C_n}(R, V_n)]  ≤  E[L_C(R, V)]
lim_n     E[W_{C_n}(V_n)]     =  E[W_C(V)]          (if means converge)
```

*Proof.* The first inequality is ATTAINMENT.md §3 (eq. after (2)): the proof
uses only weak convergence of both marginals, the bound `L ≤ v`, and the
uniform integrability of loss from the first-moment bound. On `[0,1]` all
supports are uniformly bounded, so the tail estimate (2) of ATTAINMENT.md is
trivially uniform. The second equality holds because `W_C(v) = m_C + E_C(v)`
with `E_C(v) = Σ f_i(v−c_i)^+` continuous in `(C, v)` under weak convergence on
a compact interval, and `m_C → m_C` when first moments converge (which they do
on `[0,1]` under weak convergence, since the identity function is bounded
continuous on `[0,1]`). ∎

**Corollary (slack USC).** For `Slack(C,V,R) := E[L_C(R,V)] − λ E[W_C(V)]`:

```
limsup_n Slack(C_n, V_n, R) ≤ Slack(C, V, R)   for each fixed R.
```

### 2.3 What the limit gives — and what it does not

Take a sequence `(C_n, V_n)` of normalized 8-cost sellers with witnesses
`Slack(C_n, V_n, R) ≥ ε > 0` for all `R ≥ 0`. Extract weak limits
`C_n → C*`, `V_n → V*` on `[0,1]`. By §2.2:

```
Slack(C*, V*, R) ≥ ε > 0   for all R ≥ 0.
```

So the limit pair also has a uniform strict witness. Now classify `C*`:

- **Case (a):** `C*` has 8 distinct costs with positive masses. Then `C*` is
  itself a normalized 8-cost seller with `S(C*; K_τ) > 1`. It is a "maximal
  failing seller" but **not necessarily an attaining seller for `γ_8`**.

- **Case (b):** `C*` has `≤ 7` effective costs (collapsed atoms or zero masses).
  Then the seven-cost guarantee `γ_7 > τ` applies: for the buyer `V*`, there
  exists `R*` with `E[L_{C*}(R*, V*)] < (1−γ_7) E[W_{C*}(V*)]`. Since
  `1−γ_7 < 1−τ = λ_τ`, this gives `Slack(C*, V*, R*) < 0`, contradicting
  `Slack ≥ ε`. **Provided `E[W_{C*}(V*)] > 0`.**

- **Case (c):** `E[W_{C*}(V*)] = 0` (zero-benchmark limit). Then `C* = 0`
  a.s. and `V* = 0` a.s., so `L ≡ 0` and `Slack ≡ 0`, contradicting
  `Slack ≥ ε > 0`. This case is **excluded automatically** by the uniform
  positive slack.

**What this proves:** the set of normalized seller-witness pairs with uniform
slack `≥ ε` is **compact** (closed under weak limits), and any limit point
either has 8 distinct costs or contradicts `γ_7 > τ`.

**What this does NOT prove:** that the limit seller `C*` attains `γ_8`. The
limit maximizes the slack `ε` (or the high score `S`), not the welfare ratio
`sup_R W_R/W*`. These are different optimization problems.

---

## 3. Why compactness does not yield the attaining-seller bridge

The attaining seller `C*` for `γ_8` minimizes `β(C) := sup_G inf_R
E[L_C(R,V)]/E[W_C(V)]` over 8-cost sellers. The failing sellers in §2 maximize
`S(C; K_τ)` (or the slack `ε`). These are different functionals:

- `β(C)` is defined by a **sup-inf** over buyers and reserves.
- `S(C; K_τ)` is the **canonical high-test score** at a fixed odds `K_τ`,
  defined by the recursive envelope `n_K`.

The canonical test (finite-support/THEOREM.md) connects them: `β(C) ≤ λ` iff
the canonical test passes at `λ`. But the **score** `S(C; K)` is not equal to
`β(C)`; it is one side of the test (the high-value clause). A seller can have
`S(C; K_τ) > 1` while `β(C)` is much larger than `λ_τ` (the low test might
fail too, or the high test might fail at a different value).

**Concrete obstruction.** Consider the set
`F = {C normalized 8-cost : S(C; K_τ) > 1}`. Its weak closure `
F̄` contains sellers with `≤ 7` costs (excluded by `γ_7 > τ` as in §2.3) and
sellers with 8 costs. The sellers in `F̄` with 8 costs maximize `S(·; K_τ)`
but have no reason to minimize `β(·)`. The attaining seller for `γ_8` minimizes
`β`, which is a different variational problem.

---

## 4. The attaining seller fails at K_τ — but wave3 evaluates at K*

### 4.1 The attaining seller exists and has exactly 8 costs

By ATTAINMENT.md §§1–4 (adapted to the `≤ 8`-cost class per ADJACENT.md §1),
`γ_8` is attained at a pair `(C*, V*)`. By ADJACENT.md (strict decrease
`γ_8 < γ_7`), `|supp(C*)| = 8` exactly. By SUPPORT.md §2, we can take `V*`
finite with exactly one value `H > c_7` above the top cost and all other values
`≤ c_7`. Normalize `H = 1`.

### 4.2 The canonical test at λ_τ fails for C*

SUPPORT.md §2 proves: at the attaining seller with fixed-seller optimum
`λ* = 1−γ_8`, for any target `λ < λ*` the canonical test **must fail** at some
high value `v > c_7`. The argument: the canonical reserve law at `λ` satisfies
all buyers `v ≤ c_7` (since `N_λ(c_7) < 1` by continuity from `N_{λ*}(c_7) <
1`); if it also satisfied all `v > c_7`, the fixed-seller optimum would be
`≤ λ < λ*`, contradiction.

Since `γ_8 < τ` implies `λ_τ = 1−τ < 1−γ_8 = λ*`, the test fails at `λ_τ`.
After normalizing the failing high value to 1: **`S(C*; K_τ) > 1`**.

So the attaining seller **is** a failing seller at `K_τ`. This is progress: we
do not need to construct a bridge from an arbitrary failing seller to an
attaining one — the attaining seller itself fails.

### 4.3 The K* vs K_τ gap

The wave3 chain evaluates stationarity at `K* = γ_8/(1−γ_8)`, not at `K_τ`.
The inactive prefix is defined by `n_K(θ_i(1)) = 0`. Since `n_K` is
nondecreasing in `K` (SHARP.md §6: `n_{K'}(u) ≥ n_K(u) + (K'−K)` wherever
`n_K(u) > 0`), the inactive set **shrinks** as `K` increases:

```
inactive(K_τ) ⊆ inactive(K*)   when K_τ > K*.
```

Let `r*` be the inactive prefix length at `K*` and `r` at `K_τ`. Then `r ≤ r*`.

The wave3 chain excludes certain values of `r*` at `K*`:

| `r*` at `K*` | wave3 exclusion | Source |
|---|---|---|
| 1 | Excluded | STRICT_RECORD + SHARED_RECORD + WEIGHTED_PENALTY (ONE_INACTIVE.md §0) |
| 2 | Excluded under JOINT_GAIN + LIVE_JENSEN | AUDIT_C2 §2.1 |
| 3 | Excluded under THREE_LIVE | AUDIT_C2 §2.1 |
| 4..6 | Excluded under LIVE_BLOCK (≥3 live) | LIVE_BLOCK.md |

But we need exclusions for `r` at `K_τ`. Since `r ≤ r*`:

- If `r* = 0`: then `r = 0`. The fully active branch at `K_τ`.
- If `r* = 1`: excluded by wave3. So this case cannot occur.
- If `r* ≥ 2`: `r` can be `0, 1, …, r*`. The value `r = 1` at `K_τ` is
  **not excluded** by the wave3 chain at `K*`.

**This is the precise residual.** The wave3 chain at `K*` does not constrain
`r = 1` at `K_τ` when `r* ≥ 2` at `K*`.

---

## 5. Why stationary local maximization of S does not replace the bridge

One might hope to avoid the attaining-seller framework entirely: fix `K_τ`,
consider `S(C) := S(C; K_τ)` on the normalized seller space, take a seller `C*`
maximizing `S`, and derive stationarity conditions at `C*`. If `S(C*) > 1`,
the stationarity conditions might contradict `S(C*) > 1`.

**Why this fails to reproduce wave3.** The wave3 variations use the global
attaining property in an essential way. For example, TERMINAL_GLOBAL's
top-mass variation (vary `b` keeping `x` and the conditional law below `c_m`
fixed) argues:

> "At the attaining seller the bound equals one. All nearby sellers have high
> test ≤ 1 at this same K by the definition of γ_k and finite-support/THEOREM
> (D)–(F)."

This uses: at the attaining odds `K*`, **every** seller has high test `≤ 1`
(because `γ_8` is the infimum, no seller can have a buyer defeating `λ*`).
The variation then shows that moving `b` would create a seller with high test
`> 1` at `K*`, contradiction.

At a local maximum of `S(·; K_τ)`, the analogous argument would be: moving `b`
creates a seller with `S > S(C*)` at `K_τ`, contradicting local maximality.
But the wave3 inequalities are derived from the **specific algebraic form** of
the variation at `K*` (e.g., the derivative `d' = 1/[q(1−b)] − x` in
TERMINAL_GLOBAL eq. (1)), which depends on `K*` through the canonical envelope
`n_{K*}`. At `K_τ`, the envelope `n_{K_τ}` is different, and the derivative
identities change.

More fundamentally: the wave3 chain proves `S(C*; K*) ≤ 1` for the attaining
seller (the high test passes at the attaining odds). We need `S(C; K_τ) ≤ 1`
for **all** sellers. These are different inequalities at different odds. Local
maximality of `S(·; K_τ)` gives stationarity of `S` at `K_τ`, but the wave3
algebra is done at `K*`.

---

## 6. Boundary case analysis (compactness of the normalized seller)

The task asks specifically about: collapsed atoms, disappearing or all-small
costs, zero-benchmark limit, and the uniform gap to `γ_7`. Here is the
disposition of each:

### 6.1 Collapsed atoms (`c_i^n → c_{i+1}^n`)

The limit seller has a merged atom with mass `f_i* + f_{i+1}*`. The effective
cost count drops by 1. If the total effective count is `≤ 7`, §2.3 Case (b)
applies: `γ_7 > τ` gives a reserve beating `λ_τ`, contradicting uniform slack
`≥ ε`. **Handled by the `γ_7` gap.**

### 6.2 Disappearing costs (`f_i^n → 0`)

If `f_7^n → 0` (top cost disappears), the limit has `≤ 7` effective costs.
Same as §6.1. If an interior `f_i^n → 0`, the limit has a gap in the cost
sequence; the effective count is still `≤ 7` if any mass vanishes. **Handled
by the `γ_7` gap.**

The subtle sub-case: `f_i^n → 0` but the **witness support** might concentrate
near the disappearing cost. This is covered by §2.1: the witness support is in
`[0,1]` regardless of `f_i^n`, so weak convergence of `V_n` is unaffected.

### 6.3 All-small costs (`c_i^n → 0` for all `i`)

The limit seller is a point mass at 0. For any buyer `V`, reserve `R = 0`
achieves first best (all costs are 0, bidding 0 trades at price 0, buyer gets
full value). So `β(C*) = 0`, `γ_1 = 1 > τ`. The slack at `R = 0`:
`E[L_{C*}(0, V*)] = 0 < λ_τ E[W_{C*}(V*)]` (provided the benchmark is
positive). This contradicts uniform slack `≥ ε`. **Handled.**

### 6.4 Zero-benchmark limit (`E[W_{C*}(V*)] → 0`)

On `[0,1]` with high value normalized to 1, the buyer has an atom at 1 with
positive mass (the root `δ_1` in the witness construction). So
`E[W_{C*}(V*)] ≥ Pr(V* = 1) · W_{C*}(1) ≥ Pr(V* = 1) · 1 > 0` (since
`W_C(1) = m_C + E_C(1) ≥ E_C(1) ≥ f_0 · 1 > 0`). The benchmark is uniformly
positive. **Cannot occur** under the high-value-1 normalization.

### 6.5 Uniform gap to γ_7

`γ_7 > 82224/100000 ≈ 0.8222453` and `τ = 204903/250000 = 0.819612`. The gap
`γ_7 − τ > 0.002633` is **uniform** (independent of the seller). This is what
makes §6.1–6.2 work: any limit seller with `≤ 7` effective costs has a reserve
achieving loss ratio `< 1−γ_7 < 1−τ`, which is strictly better than `λ_τ`,
contradicting the uniform slack. The gap size does not matter for the logical
structure — only its positivity.

---

## 7. Early lemma (proposed for challenge)

The following lemma isolates the exact property that would close R1. It is
stated so that other agents can challenge either its proof or its necessity.

> **Lemma A8.1 (K-monotonicity of the inactive prefix at an attaining seller).**
> Let `C*` be an attaining seller for `γ_8` with exactly 8 costs, normalized
> high value 1, and let `K* = γ_8/(1−γ_8) < K_τ = 204903/45097`. Let `r*` be
> the inactive prefix length at `K*` and `r` the inactive prefix length at
> `K_τ` (both defined by `n_K(θ_i(1)) = 0`). Then:
>
> **(a)** If `r* = 0` then `r = 0`.
> **(b)** If `r* ≥ 2` then `r ≠ 1`.
>
> Moreover, the high score satisfies `S(C*; K_τ) ≥ S(C*; K*) + (K_τ − K*) ·
> Σ_{i: n_{K*}(θ_i(1)) > 0} f_i(1−c_i)`.

**Status of (a):** **Proved.** `n_K` is nondecreasing in `K`, so
`n_{K_τ}(θ_i(1)) ≥ n_{K*}(θ_i(1))`. If `n_{K*}(θ_i(1)) > 0` for all `i` (i.e.,
`r* = 0`), then `n_{K_τ}(θ_i(1)) > 0` for all `i`, so `r = 0`.

**Status of (b):** **Open.** This is the exact residual. If `r* ≥ 2` at `K*`,
the ranks `1..r*` are inactive at `K*`. At `K_τ > K*`, some of these may
activate. The claim is that they cannot activate in a pattern that leaves
exactly one inactive rank. This requires understanding how `n_K(θ_i(1))`
crosses zero as `K` increases from `K*` to `K_τ`.

**Status of the score inequality:** **Proved** by SHARP.md §6's increment
bound: `n_{K'}(u) ≥ n_K(u) + (K'−K)` wherever `n_K(u) > 0`. Summing over the
high test gives the result.

**Why this lemma matters.** If (b) holds, then at the attaining seller `C*`:

- `r* = 0` → `r = 0` (fully active branch at `K_τ`)
- `r* = 1` → impossible by wave3 (ONE_INACTIVE.md)
- `r* ≥ 2` → `r ≠ 1` by Lemma A8.1(b), and `r ≥ 2` is covered by MAP_R5 §11,
  `r = 0` is the fully active branch.

So the only remaining branches at `K_τ` would be `r = 0` (fully active) and
`r ≥ 2` (covered by MAP_R5). The l=1 branch at `K_τ` would be **excluded**.

**Challenge invitations.**

1. Is (b) true? Can one construct an attaining seller with `r* = 2` at `K*`
   where exactly one of the two inactive ranks activates at `K_τ`, leaving
   `r = 1`?
2. Is (b) **necessary**? Could one instead prove directly that `r = 1` at
   `K_τ` implies `r* = 1` at `K*` (the contrapositive of activation
   patterns)?
3. Does the wave3 chain at `K*` already imply something about `n_{K_τ}` via
   the increment bound, making (b) provable from existing results?

---

## 8. Cross-critique of ONE_INACTIVE.md's dependence list

ONE_INACTIVE.md §0 lists hypotheses H1–H6. This section cross-critiques each.

### H1 (attainment) — **correctly identified as the residual**

> "H1 (attainment). The seller attains the optimum and the stationarity
> variations of INACTIVE_STATIONARY/INACTIVE_BYPASS are valid."

**Critique:** Correct that this is the load-bearing unproved hypothesis. But
§6's proposed bridge ("take a sequence of near-optimal sellers approaching the
supremum, extract a convergent subsequence, and show the limit attains and
satisfies stationarity") is **not the right compactness argument**. As §3 of
this note shows, the limit of near-optimal sellers attains `γ_8` (ATTAINMENT.md
already proves this), but the limit of **failing** sellers does not. The two
sequences are different. The correct starting point is: the attaining seller
**itself** fails at `K_τ` (§4.2 of this note), so no bridge from arbitrary
failing sellers is needed — but the wave3 evaluations at `K*` do not transfer
to `K_τ` (§4.3).

### H2 (LIVE_BLOCK identification) — **conditionally correct**

> "H2 (LIVE_BLOCK identification). Inactive ranks = first raw record block;
> `l = r_0` under least-index convention."

**Critique:** This is proved in LIVE_BLOCK.md **for attaining sellers**. For
arbitrary sellers (Framework A), the inactive set is still a prefix
(PREFIX_REDUCTION Prop 4) but the identification with the first raw record
block uses the attaining-seller stationarity. At `K_τ` for an arbitrary
seller, `l = r_0` is not asserted. This is consistent with the framework gap.

### H3 (STRICT_RECORD) — **K-scope is broader than stated**

> "H3 (STRICT_RECORD). Y_1 > max_{i>1} Y_i is impossible for an attaining
> seller with inactive first high branch at k≥8."

**Critique:** ONE_INACTIVE.md §4 states STRICT_RECORD uses `κ = 91/20 = 4.55`
and is "valid for k ≥ 8 (K is actual odds, K ≤ κ)." Since `K_τ ≈ 4.5436 <
4.55`, STRICT_RECORD **does** cover `K_τ`. But it still requires the
**attaining seller** hypothesis — it excludes the strict first record at `K*`
for the attaining seller, not at `K_τ` for an arbitrary seller. The K-scope
being broad does not fix the attainment gap.

### H4 (SHARED_RECORD) — **k=8-specific, K-specific**

> "H4 (SHARED_RECORD). Y_1 = max_{i>1} Y_i forces t = log(1/F_1) into the
> central interval [45/128, 13/32]."

**Critique:** §4 states this is "k = 8 exactly (N=6 hardcoded)" at `κ =
91/20`. The central interval `[45/128, 13/32]` is derived at the specific
`κ`. At `K_τ < κ`, the interval bounds would shift. The exclusion is valid at
`K*` for the attaining seller but does not transfer to `K_τ` without
re-derivation.

### H5 (WEIGHTED_PENALTY) — **same K-specificity**

> "H5 (WEIGHTED_PENALTY). The closed central interval [45/128, 13/32] is
> excluded."

**Critique:** Uses `K = 568/125 = 4.544` (k=8 exactly, N=6 hardcoded). Since
`K_τ ≈ 4.5436 < 4.544`, the checker's K-bound covers `K_τ`. But like H4, the
exclusion is derived in the attaining-seller framework at the specific K, and
does not transfer to arbitrary sellers at `K_τ`.

### H6 (tie-premise coverage, O1) — **resolved within Framework B only**

> "H6 (tie-premise coverage, O1). FINITE_GAIN's tie premise holds for every
> l=1 shared-maximum configuration. Resolved in §5."

**Critique:** The §5 resolution is correct **within the attaining-seller
framework** (it uses TERMINAL_GLOBAL's block structure, which requires
attainment). It does not address whether the tie premise holds for arbitrary
sellers at `K_τ`. This is consistent with the framework gap but should be
stated explicitly.

### Summary of cross-critique

| Hypothesis | Status in ONE_INACTIVE.md | This note's assessment |
|---|---|---|
| H1 attainment | Flagged as residual R1 | Correct; but the proposed compactness bridge is misdirected (§3) |
| H2 LIVE_BLOCK | Assumed | Valid only for attaining sellers; not for Framework A |
| H3 STRICT_RECORD | Assumed, k≥8 | K-scope covers `K_τ` but attainment requirement remains |
| H4 SHARED_RECORD | Assumed, k=8 | K-specific; does not transfer to `K_τ` |
| H5 WEIGHTED_PENALTY | Assumed, k=8 | K-specific; does not transfer to `K_τ` |
| H6 tie-premise | Resolved in §5 | Resolved within Framework B only |

**Additional dependence not listed in ONE_INACTIVE.md:** the wave3 chain also
requires the **finite one-high buyer** of ADJACENT.md §2 / SUPPORT.md §2, which
itself requires global attainment (ATTAINMENT.md). This is a transitive
dependency of H1 that should be made explicit.

---

## 9. Exact residual

After the analysis above, the exact residual R1 can be stated precisely:

> **Residual R1 (precise form).** Let `C*` be an attaining seller for `γ_8`
> with exactly 8 costs, normalized high value 1. Let `K* = γ_8/(1−γ_8)` and
> `K_τ = 204903/45097`. Assume `γ_8 < τ = 204903/250000` (so `K* < K_τ`).
> Let `r*` be the inactive prefix length of `C*` at `K*` and `r` the inactive
> prefix length at `K_τ`. The wave3 chain excludes `r* = 1` and (conditionally
> on JOINT_GAIN/THREE_LIVE) `r* ∈ {2,3,4}`. MAP_R5 §11 excludes `r ≥ 2` at
> `K_τ` for **any** seller. The open case is:
>
> **`r* ≥ 2` at `K*` and `r = 1` at `K_τ`.**
>
> To close R1, one must prove this combination is impossible. Lemma A8.1(b)
> (§7) is one sufficient condition. Alternative routes:
>
> - **(Route 1)** Prove that `r = 1` at `K_τ` forces `r* = 1` at `K*` (i.e.,
>   the inactive rank at `K_τ` was also inactive at `K*`), reducing to the
>   wave3-excluded case.
> - **(Route 2)** Develop a direct polynomial certificate for the `r = 1`
>   branch at `K_τ`, analogous to MAP_R5's certificates for `r ≥ 2`, working
>   pointwise without attainment.
> - **(Route 3)** Prove that the wave3 stationarity inequalities at `K*`,
>   combined with the increment bound `n_{K_τ} ≥ n_{K*} + (K_τ − K*)` on
>   positive arguments, directly imply `S(C*; K_τ) ≤ 1` when `r = 1`.

**What is NOT residual:** the compactness of normalized witnesses (§2), the
existence of the attaining seller with exactly 8 costs (§4.1), the fact that
the attaining seller fails at `K_τ` (§4.2), the boundary case exclusions via
the `γ_7` gap (§6), and the automatic exclusion of the zero-benchmark limit
(§6.4).

---

## 10. Reproducible commands

```sh
cd /Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab

# Verify the key numerical inequalities used in this note
python3 -B attain_eight_verify.py
```

## 11. File inventory

| File | Role |
|---|---|
| `ATTAIN_EIGHT.md` | This note |
| `attain_eight_verify.py` | Exact-rational verification of numerical bounds |
