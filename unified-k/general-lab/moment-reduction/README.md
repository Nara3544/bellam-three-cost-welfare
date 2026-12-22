# Moment reduction of the inactive prefix: admissibility, invariance, and an exact obstruction

> **Scope correction.** The examples prove that the clipped two-atom
> charge varies at fixed moments. It has a common upper bound
> `R≤T`, since its multiplier is ≤1 and its coefficient is ≤T.
> The moments preserve the **unclipped** algebraic numerator.
> Clipping can change that numerator across splits. Vanishing
> clipped coefficients do not imply vanishing canonical scores.
> Neither the moment representation nor the variation of the
> algebraic charge proves cutoff admissibility or a statement
> about the full high score. See the true-score bound below.

> **Scope.** This note explores replacing an arbitrary inactive low prefix by at
> most two positive atoms at fixed zero mass `Q`, low mean `w`, and a third
> scalar aggregate (the inverse moment `I = Σ p_ℓ/c_ℓ`). It proves admissibility
> of 2-atom representatives, confirms that the low-to-**live** numerator depends
> only on `(Q, w, I)`, and proves an **exact obstruction**: the low-to-**low**
> recursion charge is not determined by `(Q, w, I)` — it varies by an unbounded
> factor across 2-atom splits at the same `(Q, w, I)`. No new exclusion of any
> `k=9` branch follows. The warning `n(θ_i(1))=0 ⇏ n(c_i)=0` is confirmed
> decisive: at an attaining seller `n(c₁) > 0`, so the low-to-low recursion runs
> on positive scores.

**What is proved here.**

1. **Admissibility (§2).** For any `(Q, w, I, s)` with `0<Q<1`, `w>0`,
   `I > (1−Q)²/w` (strict Cauchy–Schwarz), and `s > w/(1−Q)`, there is a
   one-parameter family of 2-atom distributions on `(0, s)` with mass `1−Q`,
   mean `w`, and inverse moment `I`. The costs lie on the hyperbola
   `I·c₁c₂ − (1−Q)(c₁+c₂) + w = 0`.
2. **Low-to-live invariance (§3).** The exact low-to-live numerator `LowNum_i`
   of [prefix-cdf](../prefix-cdf/README.md) §3 is invariant across all 2-atom
   (and by extension all `j`-atom) splits at fixed `(Q, w, I)`. Re-verified
   exactly on 92 distinct 2-atom splits at the pair-nine aggregates.
3. **Low-to-low obstruction (§4).** The clipped low-to-low transfer charge
   `R = p₁(c₂−c₁)g₁⁺ / (Qc₂ + p₁(c₂−c₁))` varies from `0` to `≈0.1316` across
   2-atom splits at the **same** `(Q, w, I) = (4/5, 39/1000, 21/20)` — an
   unbounded variation factor. The total one-sided bound `LowNum + p₂·R`
   varies by `≈0.0081`. The charge is not determined by `(Q, w, I)`.
4. **Signed-functional obstruction (§5).** Low-to-low gains are **quadratic**
   in the low measure (they depend on pairs of atoms `(c_ℓ, c_m)`), while
   `(Q, w, I)` are **linear** marginal moments. No signed integral
   `∫ Φ(c) dF_low(c)` with `Φ` depending only on `c` and global parameters can
   capture the low-to-low recursion.
5. **Extreme-point scope (§6).** The low-to-live functional **is** linear in
   the low measure, so its supremum over the moment-constrained set
   `M(Q,w,I)` is attained at extreme points with `≤3` positive atoms. The
   low-to-low charge is **not** linear, so the extreme-point argument does not
   extend to the total bound. The high score itself is nonlinear in the low
   measure (denominators at low nodes depend on the split).

**What is not claimed.** No exclusion of the `m=6` branch at `k=9`. No
high-dimensional cover. The supremum of `B(T1,2)` over the physical domain
remains undetermined. The 2-atom reduction is **not** a valid simplification
for the full canonical-score bound because of the low-to-low obstruction.

---

## 1. Setting and notation

Use the aligned notation of
[general-inactive-transfer](../../nine-lab/general-inactive-transfer/README.md)
§1 and [prefix-cdf](../prefix-cdf/README.md) §1. The first `j ≥ 1` positive
ranks are inactive; `q = F(c_j)`; normalized low masses `p_ℓ = f_ℓ/q` for
`ℓ = 0..j` with `Q = p₀` and `Σ_{ℓ=0}^j p_ℓ = 1`; conditional low mean
`w = Σ_{ℓ=1}^j p_ℓ c_ℓ`; first live cutoff `s = θ_{j+1}(1)` with `0 < w < s`.
The **inverse moment** is `I = Σ_{ℓ=1}^j p_ℓ/c_ℓ`.

Global parameters: `ξ = w/(1−w)`, `a = s/(s+ξ)`, `H_al = (M+ξ)/(1+ξ)`,
`T` an analytical odds cap, `M` the seller mean. At aligned live cutoff `U_i`:
`z_i = (U_i+ξ)/(1+ξ)`, `B_i = TqU_i/(M+ξ)`, comparison coefficient
`g(c) = T − H_al/(q a c) = T(1 − t(c))` with `t(c) = H_al/(T q a c)`.

**The inactive-score warning.** Inactivity means `n(θ_ℓ(1)) = 0` at the
*cutoff* `θ_ℓ(1)`, not `n(c_ℓ) = 0` at the *cost* `c_ℓ`. By
[LIVE_BLOCK](../../wave3/teamB_localization/LIVE_BLOCK.md) and
[INACTIVE_TRANSFER](../../wave3/teamB_localization/INACTIVE_TRANSFER.md), at an
attaining seller `c₁ > h = M/(qK)`, so `n(c₁) = K − M/(qc₁) > 0`. The low-to-low
recursion runs on these positive scores. Any reduction that sets `n(c_ℓ) = 0`
at inactive ranks is **invalid**.

## 2. Admissibility of 2-atom representatives

**Theorem 2.1 (existence).** Fix `Q ∈ (0,1)`, `w > 0`, `I > (1−Q)²/w`, and
`s > w/(1−Q)`. Then there exists a one-parameter family of 2-atom distributions
`{(p₁, c₁), (p₂, c₂)}` with `0 < c₁ < c₂ < s`, `p₁, p₂ > 0`,
`p₁ + p₂ = 1−Q`, `p₁c₁ + p₂c₂ = w`, `p₁/c₁ + p₂/c₂ = I`.

**Proof.** The three moment equations reduce to the hyperbola

```
I·c₁c₂ − (1−Q)(c₁ + c₂) + w = 0.    (∗)
```

Solving for `c₂` at fixed `c₁`:

```
c₂(c₁) = ((1−Q)c₁ − w) / (I·c₁ − (1−Q)).
```

The valid regime is `c₁ ∈ (0, (1−Q)/I)` (Case 2 of the sign analysis: both
numerator and denominator negative). On this interval:

- `c₂(c₁)` is continuous and strictly increasing from `w/(1−Q)` (at `c₁→0⁺`)
  to `+∞` (at `c₁→((1−Q)/I)⁻`).
- `c₂ > c₁` holds throughout because the discriminant
  `4((1−Q)² − Iw) < 0` (strict Cauchy–Schwarz), making the quadratic
  `I·c₁² − 2(1−Q)c₁ + w` always positive.
- `p₁ = (w − (1−Q)c₂)/(c₁ − c₂) > 0` since `c₂ > w/(1−Q)` and `c₁ < c₂`.
- `p₂ = (w − (1−Q)c₁)/(c₂ − c₁) > 0` since `c₁ < (1−Q)/I ≤ w/(1−Q)` (Cauchy–Schwarz).

Since `c₂(0⁺) = w/(1−Q) < s` and `c₂` is continuous, there exists `c₁ > 0`
sufficiently small with `c₂(c₁) < s`. The family is parametrized by
`c₁ ∈ (0, c₁*)` where `c₁*` is the unique solution of `c₂(c₁*) = s` (or
`c₁* = (1−Q)/I` if `c₂` never reaches `s`). ∎

**Remark.** At `I = (1−Q)²/w` (Cauchy–Schwarz equality), the only feasible
distribution is the 1-atom split at `c = w/(1−Q)`. The strict inequality
`I > (1−Q)²/w` is necessary and sufficient for a genuine 2-atom split.

**Verification.** Part A of `verify_moment_reduction.py` checks `(∗)`, the
mass/mean/inverse-moment identities, and the positivity/ordering constraints
on 92 distinct 2-atom splits at the pair-nine aggregates
`(Q, w, I, s) = (4/5, 39/1000, 21/20, 1/4)`.

## 3. Low-to-live invariance at fixed `(Q, w, I)`

The exact low-to-live numerator of [prefix-cdf](../prefix-cdf/README.md) §3 is

```
LowNum_i = Σ_{ℓ=1}^j (1+ξ) p_ℓ (z_i − c_ℓ) g(c_ℓ)
         = (ξT/w) [ z_i((1−Q) − (H_al/(Tqa))·I) − w + (H_al/(Tqa))(1−Q) ].
```

**Theorem 3.1 (split invariance).** `LowNum_i` depends on the low prefix only
through the three scalars `(Q, w, I)`. For any two low prefixes (of any support
sizes `j, j'`) sharing `(Q, w, I)`, `LowNum_i` is identical at every aligned
live cutoff `U_i`.

**Proof.** Expand the sum term by term using `g(c_ℓ) = T − H_al/(q a c_ℓ)`:

```
(1+ξ)p_ℓ(z_i−c_ℓ)g(c_ℓ)
= (1+ξ)p_ℓ [ T(z_i−c_ℓ) − (H_al/(qa))·(z_i/c_ℓ − 1) ]
= (1+ξ) [ T z_i p_ℓ − T p_ℓ c_ℓ − (H_al z_i/(qa))·(p_ℓ/c_ℓ) + (H_al/(qa))·p_ℓ ].
```

Summing over `ℓ = 1..j` and using `Σp_ℓ = 1−Q`, `Σp_ℓc_ℓ = w`,
`Σp_ℓ/c_ℓ = I`:

```
LowNum_i = (1+ξ) [ T z_i (1−Q) − T w − (H_al z_i/(qa))·I + (H_al/(qa))(1−Q) ].
```

Using `ξ/w = 1+ξ` (definition of `ξ`), this equals the stated formula.
Every term depends only on `(Q, w, I)` and global parameters. ∎

**Verification.** Part B checks that `LowNum_i` is bit-for-bit identical
(exact `Fraction` arithmetic) across all 92 two-atom splits and the original
pair-nine split at `T = T1` and all six aligned live cutoffs `U_i`.

## 4. The low-to-low obstruction at fixed `(Q, w, I)`

The low-to-low recursion charge for a 2-atom split `c₁ < c₂` is the artificial
transfer arising when comparison coefficients `g_ℓ` replace true scores.
Following [PAIR_TRANSFER](../../eight-lab/PAIR_TRANSFER.md) and
[prefix-cdf-bridge](../prefix-cdf-bridge/README.md) §3:

```
R = p₁(c₂−c₁)·g₁⁺ / (Q·c₂ + p₁(c₂−c₁)),
```

where `g₁⁺ = max(0, T(1−t₁))` is the clipped comparison coefficient at `c₁`
and `t₁ = H_al/(T q a c₁)`. The denominator `Q·c₂ + p₁(c₂−c₁) = c₂ − w` is the
low-prefix denominator at `c₂`.

**Theorem 4.1 (non-invariance).** The charge R varies among two-atom splits with the same moments. In particular,
at the fixed pair-nine aggregates `(Q, w, I) = (4/5, 39/1000, 21/20)` with
`s = 1/4` and `T = T1 = 448146/100000`, the clipped charge `R` ranges over

```
R ∈ [0, ≈0.131558]
```

across the one-parameter family of admissible 2-atom splits — an **unbounded
variation factor** (`R_min = 0` is attained whenever `t₁ ≥ 1`).

**Proof.** Part C of the verification script enumerates 92 admissible 2-atom
splits at fixed `(Q, w, I)` (parametrized by `c₁ ∈ (0, (1−Q)/I)` with
`c₂(c₁) < s`). For each, it computes `t₁`, `g₁⁺`, and `R` in exact rational
arithmetic. The results:

| `c₁` range | `t₁` | `g₁⁺` | `R` |
| --- | --- | --- | --- |
| `c₁ ≲ 0.076` | `≥ 1` | `0` | `0` |
| `c₁ ≈ 0.076` | `≈ 1` | `≈ 0` | `≈ 0` |
| `c₁ → 0.175` | `→ 0.41` | `→ 2.62` | `→ 0.1316` |

`R = 0` whenever `t₁ ≥ 1` (clipped coefficient vanishes). `R` is strictly
increasing in `c₁` on the region `t₁ < 1`, attaining its maximum at the
boundary `c₂ → s`. The original pair-nine split `(c₁, c₂) = (1/10, 1/5)` has
`R ≈ 0.007686`, strictly inside the range. Since `R` takes value `0` at some
splits and `≈0.1316` at others with the **same** `(Q, w, I)`, the moments do not determine R. ∎

**Total bound variation.** The one-sided total low-prefix bound
`LowNum_i + p₂·R` (the extra contribution of `R` is at most `p₂·R` per
PAIR_TRANSFER) varies across the same splits by

```
[LowNum, LowNum + 0.008076]  where LowNum ≈ 0.047112 (invariant).
```

The variation `≈0.0081` is entirely due to `p₂·R`; `LowNum` is constant.

**Structural reason.** `R` depends on `p₁, c₁, c₂` through the ratio
`p₁(c₂−c₁)/(Qc₂ + p₁(c₂−c₁))`, which is a **nonlinear** function of the split
parameters. At fixed `(Q, w, I)`, the constraint `(∗)` leaves one degree of
freedom (parametrized by `c₁`), and `R` varies along it. The low-to-**live**
numerator avoids this because its split-dependence enters only through the
single scalar `I = Σp_ℓ/c_ℓ` (Theorem 3.1); the low-to-**low** charge has no
analogous scalar reduction.

## 5. Why a signed functional cannot absorb the low-to-low recursion

The proposal is to write the **total** low-prefix contribution (low-to-live
**plus** low-to-low) as a single signed integral

```
S_low = ∫ Φ(c) dF_low(c)
```

with `Φ(c)` depending only on `c` and global parameters, so that `S_low` would
depend only on the moments of `F_low` that `Φ` probes.

**Theorem 5.1 (quadratic obstruction).** No such `Φ` exists that captures the
low-to-low recursion. The low-to-low gain structure is **quadratic** in the low
measure: the gain on the edge `c_ℓ → c_m` is proportional to
`p_m·(c_ℓ − c_m)₊`, which depends on the **pair** `(c_ℓ, c_m)`, not on either
cost alone. Any integral `∫ Φ(c) dF_low(c)` is **linear** in `F_low` and cannot
represent a quadratic functional.

**Proof.** Consider two 2-atom splits at the same `(Q, w, I)`:
split A with costs `(c₁, c₂)` and split B with costs `(c₁', c₂')`. The
low-to-low gain from the lower to the higher atom is `p₁(c₂−c₁)` for split A
and `p₁'(c₂'−c₁')` for split B. If `S_low = ∫ Φ dF_low` held, then

```
S_low(A) − S_low(B) = p₁Φ(c₁) + p₂Φ(c₂) − p₁'Φ(c₁') − p₂'Φ(c₂').
```

But the true low-to-low contribution difference is
`p₁(c₂−c₁)·n(c₁) − p₁'(c₂'−c₁')·n(c₁')`, which depends on the **product**
`p₁·(c₂−c₁)`, not on `p₁` and `c₂−c₁` separately through any fixed `Φ`.
Since `(Q, w, I)` fix only three scalar moments, the four parameters
`(p₁, c₁, p₂, c₂)` have one remaining degree of freedom along which the
product `p₁(c₂−c₁)` varies (Part C). No linear functional can match this
variation. ∎

**Consequence.** Any canonical-score certificate using the signed-charge
comparison must either (i) restrict to splits where the low-to-low charge
vanishes (e.g., all `t_ℓ ≥ 1` so all clipped coefficients are zero), (ii) carry
additional split parameters beyond `(Q, w, I)`, or (iii) bound the low-to-low
charge separately by a worst-case over the admissible family (which depends on
`s` and the global parameters, not just `(Q, w, I)`).

## 6. Extreme-point analysis on frozen live cutoffs

Freeze the live tree topology and the aligned live cutoffs `U_i`. The question
is whether the supremum of the high score over `M(Q,w,I)` (the set of low
measures with fixed `(Q, w, I)`) is attained at `≤2`-atom extreme points.

**What works.**

- **Low-to-live numerator is linear.** `LowNum_i = Σ_ℓ p_ℓ·φ(c_ℓ)` with
  `φ(c) = (1+ξ)(z_i−c)·T(1 − H_al/(Tqa c))`. By the classical moment theorem,
  `sup_{M(Q,w,I)} LowNum_i` is attained at an extreme point of `M(Q,w,I)`,
  which has `≤3` positive atoms (three moment constraints: mass `1−Q`, mean
  `w`, inverse moment `I`). Since `LowNum_i` is actually **invariant** on
  `M(Q,w,I)` (Theorem 3.1), every point is extremal for this functional.
- **Denominators at live cutoffs are split-invariant.** At any `v ≥ s` (above
  all low costs), `L(v) = E(v)/F` depends on the low prefix only through `q`
  and `w`: `L(v) = (q/F)(v − w) + (live terms)`. This is because
  `Σ_ℓ p_ℓ(v−c_ℓ) = (1−Q)v − w` when all `c_ℓ < v`.

**What fails.**

- **Low-to-low charge is nonlinear.** `R` involves the ratio
  `p₁(c₂−c₁)/(Qc₂ + p₁(c₂−c₁))`, which is not a linear functional of the low
  measure. The extreme-point theorem for linear functionals does not apply.
- **Low-node denominators depend on the split.** At `v = c_ℓ` (a low cost),
  `L(c_ℓ) = (q/F)[Q·c_ℓ + Σ_{m<ℓ} p_m(c_ℓ − c_m)]`, which depends on the
  individual masses and costs below `c_ℓ`, not just on `(Q, w, I)`.
- **The high score is nonlinear in the low measure.** The canonical recursion
  `L(v)n(v) = KL(v) − d + Σ g_{vu}n(u)` has coefficients `L(v)`, `g_{vu}`, `d`
  that all depend on the low distribution. Freezing the live *arguments* does
  not freeze these coefficients.

**Verdict.** The extreme-point/moment argument reduces the low-to-**live**
term to a `(Q, w, I)`-only computation (already achieved by prefix-cdf), but
**cannot** reduce the low-to-**low** term. The full canonical-score bound does
not admit a `≤2`-atom reduction at fixed `(Q, w, I)`.

## 7. Positive partial results

Despite the obstruction, three partial positive results hold.

**(a) Clipped-coefficient vanishing.** If `t_ℓ = H_al/(T q a c_ℓ) ≥ 1` for all
low ranks `ℓ`, then all clipped coefficients `g_ℓ⁺ = 0`, every transfer in that comparison expression vanishes. The actual score still requires its own bound. The condition `t_ℓ ≥ 1`
is `c_ℓ ≤ H_al/(Tqa)`: all low costs are sufficiently small.

**(b) Boundary maximum at fixed `(Q, w, I, s)`.** Although `R` is not determined
by `(Q, w, I)`, its **maximum** over the admissible 2-atom family at fixed
`(Q, w, I, s)` is computable: `R` is increasing in `c₁` on `{t₁ < 1}`, so the supremum is the one-sided limit at `c₂ = s`. This gives a valid conservative one-sided bound that
depends on `(Q, w, I, s)` and global parameters — four scalars instead of `2j`.

**(c) Split-invariant denominators at live cutoffs.** As noted in §6, `L(v)`
for `v ≥ s` depends only on `(q, w)`, not on the split. Any bound that uses
only live-cutoff denominators (e.g., the inherited majorant `B(T,j)` of
general-inactive-transfer §1) has this partial invariance.

## 8. Support and odds consequences

**For support size.** The 2-atom reduction is **not** a valid simplification
for the full canonical-score bound. The low-to-low obstruction (Theorem 4.1)
means that two inactive prefixes with identical `(Q, w, I)` can produce
different high scores. Any proof that assumes otherwise is unsound. The
extreme-point argument limits the low-to-**live** term to `≤3` atoms but says
nothing about the low-to-**low** term.

**For odds.** No new odds bound follows. The pair-nine obstruction seller has
`(Q, w, I) = (4/5, 39/1000, 21/20)` and `R ≈ 0.0077`; another 2-atom split at
the **same** `(Q, w, I)` has `R ≈ 0.1316`, a `17×` larger low-to-low charge.
An upper bound using only these moments must allow for the larger charge.

**For the `k=9` six-live case.** The clipped comparison remains an algebraic inequality. [The scope correction](../prefix-cdf-bridge/README.md) explains the remaining score-domination obligation. The present
obstruction shows that the **unclipped** signed-charge comparison cannot be
extended to a `(Q, w, I)`-only canonical-score certificate. The directed
interval subdivision proposed in prefix-cdf §7 must carry the low-to-low charge
as an explicit split-dependent term.

## 9. Reproduction

```sh
cd unified-k/general-lab/moment-reduction
python3 -B verify_moment_reduction.py
```

All assertions use exact `Fraction` arithmetic. Output is pinned in
[results.txt](results.txt). The script imports no repository engine; all
coordinates are built from the pair-nine parameters directly.

**Parts.**
- **A** — 2-atom admissibility: hyperbola `(∗)`, mass/mean/inverse-moment
  identities, positivity and ordering on 92 splits at pair-nine aggregates.
- **B** — Low-to-live invariance: `LowNum_i` bit-for-bit identical across all
  92 splits and the original at `T = T1` and all six `U_i`.
- **C** — Low-to-low obstruction: `R` ranges over `[0, ≈0.1316]` at fixed
  `(Q, w, I)`; total bound `LowNum + p₂R` varies by `≈0.0081`; original split
  has `R ≈ 0.0077`.
- **D** — Integrated-gain aggregate: `Δ(v) = Σp_ℓ·min(c_ℓ, v)` equals `w` for
  `v ≥ s` (no new information) and varies across splits for `v < s`.
- **E** — Clipped-vanishing regime: identifies the `c₁` threshold where
  `t₁ ≥ 1` and `R = 0`.

## 10. Relation to prior work

- [prefix-cdf](../prefix-cdf/README.md) proved that `LowNum_i` depends only on
  `(Q, w)` through `t̄` and on the split through `I = Σp_ℓ/c_ℓ` (the variance
  credit). This note confirms that `(Q, w, I)` fully determine `LowNum_i` and
  shows that they do **not** determine the low-to-low charge.
- [prefix-cdf-bridge](../prefix-cdf-bridge/README.md) §3 proved that `R` varies
  by factor `≥6` at fixed `(Q, w)`. This note strengthens the obstruction to
  fixed `(Q, w, I)`: the variation factor is **unbounded** (`R_min = 0`).
- [FIXED_LIVE_COLLAPSE](../../../continuous/general-inactive-collapse/FIXED_LIVE_COLLAPSE.md)
  collapses the inactive prefix to zero mass and compares at shorter-support
  odds. This note explores the complementary direction: replacing the prefix by
  `≤2` atoms at fixed aggregates rather than collapsing it. The collapse
  identity (3) remains valid; the moment reduction does not extend it.
- [PAIR_TRANSFER](../../eight-lab/PAIR_TRANSFER.md) bounds `R ≤ ku/(Q+u)` and
  then uses AM–GM `uv/(Q+u) ≤ (1−√Q)²`. This note shows that any such bound
  depending only on `(Q, w, I)` must be conservative by the full variation range
  of `R` computed in Part C.

## Endpoint bound using the true first-cost score

For two positive low costs write (a=1-Q) and keep (q) (the full
prefix mass), the original mean (M), (K,Q,w,I) and a common upper
(s>w/a) for the second cost fixed. The moment relations in §2 give

```
c₁ ≤ c* = (as−w)/(Is−a),   p₁(c₂−c₁) = a c₂−w.
```

The denominator (Is-a) is positive by (I>a^2/w) and (s>w/a).
The exact canonical score at the first cost is
((K-M/(q Q c₁))_+). Below (c₁) the only seller cost contributing
to the recursion is zero. The raw source is increasing there and
the zero floor gives this endpoint value. Any child through the
first cost from a parent at or below (c₂) has score at most this
value. In the raw comparison the multiplier of that child is
(p₁(v-c₁)_+/L(v)). It increases up to (c₂) because for
(c₁<v≤c₂), (L(v)=Qv+p₁(v-c₁)), and its derivative is
(p₁Q c₁/L(v)^2>0). So the true first-to-second contribution
is bounded by

```
 ((a c₂−w)/(c₂−w)) (K−M/(q Q c₁))₊
 ≤ ((a s−w)/(s−w)) (K−M/(q Q c*))₊.
```

Indeed the first multiplier increases with (c₂), with derivative
(Qw/(c₂-w)^2), and the first-cost score increases with (c₁).
The endpoint need only bound the strict physical interval. Using
(s=1) also gives a common upper bound without a cutoff input in the
high-value-one normalization. This one-sided bound concerns a true
score contribution in the **two-atom** case. Extending it to
arbitrary prefixes requires a bound on the deeper recursion and on
the effect of changing cutoffs.
