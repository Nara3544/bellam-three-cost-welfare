# Signed-charge low-prefix comparison indexed by the true low CDF

> **Scope correction.** The untruncated upper bound in §3 needs
> `t_ℓ≤1` for every included cost. On the stated aligned domain
> `z_i>c_j`, its charge is nonnegative because
> `B_i t_ℓ≥z_i/c_ℓ>1`. The sign change describes the extended
> algebraic expression. On the physical domain the deduction comes
> from the variance term within the nonnegative sum. Applying the
> comparison to the canonical score also requires domination of the
> true low scores by the chosen coefficients, including any extra
> low-to-low contribution. See the clipped version below.

**Scope.** This note derives a support-size independent comparison for the
inactive low prefix: the exact low-prefix numerator at each aligned live
cutoff is written as a single integral of a **signed charge** against the
**size-biased true low CDF**, instead of adding per-rank worst charges as in
[eight-lab PAIR_TRANSFER](../../eight-lab/PAIR_TRANSFER.md) §1. The bound
depends only on the scalar aggregates `(Q, w)` of the low prefix — not on the
number `j` of inactive ranks or on how the low mass is split among them. It
then places the [pair-nine](../pair-nine/README.md) obstruction against the
relaxed necessary system for attaining sellers and reports an exact search
for obstructions satisfying the high-equality necessary condition.

**What is proved here.** The signed-charge identity, its support-size
independence, the exact variance credit, and the sign pattern of the charge
(§§2–4), all verified in exact rational arithmetic on the pair-nine seller
and on re-splits with `j=1..4` (§6, Parts A–C).

**What is checked but not proved.** The obstruction satisfies the physical,
activation, and scalar necessary conditions but fails the high-equality
necessary condition `B(T1,2) >= 1` (§5). Exact grid and random searches over
two seller families found **no** physical point with `B(T1,2) >= 1` and found
that **every** positive-averaged-bracket point fails it (§6, Parts E–F).
These are finite exact searches, not covers; they are evidence, not a
certificate.

**What is not claimed.** No new exclusion of the `m=6` branch at `k=9`. No
point satisfying high equality or wave3 stationarity is exhibited. The
averaged-comparison question (§7) remains open.

## 1. Setting and notation

Use the aligned notation of
[general-inactive-transfer](../../nine-lab/general-inactive-transfer/README.md)
§1 and [PAIR_TRANSFER](../../eight-lab/PAIR_TRANSFER.md). The first `j >= 1`
positive ranks are inactive; `q = F(c_j)`; the normalized low masses are
`p_ℓ = f_ℓ/q` for `ℓ = 0..j` with `Q = p_0` and `Σ_{ℓ=0}^j p_ℓ = 1`; the
conditional low mean is `w = Σ_{ℓ=1}^j p_ℓ c_ℓ`; `s = θ_{j+1}(1)` is the
first live cutoff, `0 < w < s`. The aligned live coordinates are
`U_i, W_i, D_i, G_i` with `m' = M'/q`, `A = 1 − w/s`, and `G_i = D_i − U_i + w`.
Following PAIR_TRANSFER's direct calculation, put

```
ξ = w/(1−w),   a = s/(s+ξ),   H_al = (M+ξ)/(1+ξ),
z_i = (U_i+ξ)/(1+ξ),   B_i = T q U_i/(M+ξ),
```

where `T` is an analytical odds cap and `M` the seller mean. At aligned
cutoffs the entire low prefix is present (`z_i > c_j`), and `U_i >= s` gives
the single inequality `a(U_i+ξ) <= U_i` used below.

## 2. The signed charge indexed by the true low CDF

Define the **size-biased true low measure** on the positive low costs by

```
λ_ℓ = p_ℓ c_ℓ / w        (ℓ = 1..j),        Σ_ℓ λ_ℓ = 1.
```

This is exactly `c dF_low(c)/w`: the charge is indexed by the **true** low
CDF `F_low` (the actual masses `p_ℓ` at the actual costs `c_ℓ`), not by rank
and not by a worst-case envelope. Define the charge index and the signed
charge at aligned cutoff `U_i` by

```
t(c) = H_al / (T q a c)  ∈ (0,1)  on the positive-score domain,
χ_i(c) = ξ T (1 − t(c)) (B_i t(c) − 1).
```

**Sign pattern** (verified in Part A). Since `ξ, T, (1−t) > 0`, the sign of
`χ_i(c)` is the sign of `B_i t(c) − 1`. Because `t(c)` is strictly decreasing
in `c`,

```
χ_i(c) > 0  ⟺  t(c) > 1/B_i  ⟺  c < c*_i := U_i / (a(1+ξ)).
```

The charge is **positive at small low costs and negative at large low costs**
(whenever `B_i > 1`; if `B_i <= 1` it is nonpositive everywhere). The negative part lies outside the aligned domain where all low costs
are below z_i. On that domain the variance credit compares the sum with
the value at the average index.

## 3. Exact identity and support-size independence

Let `g_ℓ = T − H_al/(q a c_ℓ) = T(1 − t_ℓ)` be the per-rank comparison
coefficient and define the exact low-prefix numerator at cutoff `U_i` by

```
LowNum_i := Σ_{ℓ=1}^j (1+ξ) p_ℓ (z_i − c_ℓ) g_ℓ.
```

**Theorem (signed-charge comparison).** For every `j >= 1` and every low
split `{p_ℓ, c_ℓ}` with aggregates `(Q, w)`:

```
LowNum_i  =  ξT Σ_ℓ λ_ℓ (1−t_ℓ)(z_i/c_ℓ − 1)                    (exact)
         <=  ξT Σ_ℓ λ_ℓ (1−t_ℓ)(B_i t_ℓ − 1) = ∫ χ_i dλ      (one inequality)
         =  ξT [ (1−t̄)(B_i t̄ − 1) − B_i Var_λ(t) ],             (variance identity)
```

where

```
t̄ = ∫ t dλ = H_al (1−Q) / (T q a w),     Var_λ(t) = Σ_ℓ λ_ℓ (t_ℓ − t̄)² >= 0.
```

**Proof.** The first equality is exact term by term:
`(1+ξ)p_ℓ(z_i−c_ℓ)g_ℓ = λ_ℓ ξT(1−t_ℓ)(z_i/c_ℓ−1)` because `ξ/w = 1+ξ`
(definition of `ξ`) and `g_ℓ = T(1−t_ℓ)`; and
`z_i/c_ℓ = T q t_ℓ a (U_i+ξ)/(M+ξ)` by substituting `t_ℓ` and `H_al`.
The inequality uses `z_i/c_ℓ − 1 <= B_i t_ℓ − 1`, whose gap is exactly
`ξ(U_i−s)/(s c_ℓ (1+ξ)) >= 0` (the single inequality `a(U_i+ξ) <= U_i`
`⟺ U_i >= s`), multiplied by the nonnegative factor `λ_ℓ ξT(1−t_ℓ)`.
The variance identity is the polynomial identity
`Σλ_ℓ(1−t_ℓ)(Bt_ℓ−1) = (1−t̄)(Bt̄−1) − B·Var_λ(t)` for any `B`,
specialized to `B = B_i`. ∎

**Support-size independence.** The cost `c_ℓ` cancels in `t̄`:

```
t̄ = Σ_ℓ (p_ℓ c_ℓ/w)(H_al/(T q a c_ℓ)) = (H_al/(T q a w)) Σ_ℓ p_ℓ
  = H_al (1−Q)/(T q a w),
```

which depends **only on the scalars `(Q, w)`** (and the global
`H_al, T, q, a`) — not on `j`, not on the individual costs, not on the mass
split. Consequently the single-parameter bound

```
LowNum_i <= ξT (1−t̄)(B_i t̄ − 1)
```

is one exact rational for **all** low prefixes sharing `(Q, w)`, of any
support size `j`. This is the support-size independent low-prefix comparison.

**Variance credit (exact Cauchy–Schwarz form).** The split-dependence of the
exact integral enters only through the low inverse moment:

```
Var_λ(t) = (H_al/(T q a w))² · ( w · Σ_ℓ p_ℓ/c_ℓ − (1−Q)² ) >= 0,
```

nonnegative by Cauchy–Schwarz `(Σp_ℓc_ℓ)(Σp_ℓ/c_ℓ) >= (Σp_ℓ)²`, with
equality iff all positive low costs coincide (a single atom). Symmetrically,
the exact numerator itself depends on the split only through `Σ p_ℓ/c_ℓ`:

```
LowNum_i = (ξT/w) [ z_i((1−Q) − (H_al/(Tqa)) Σ p_ℓ/c_ℓ)
                    − w + (H_al/(Tqa))(1−Q) ].
```

The variance credit exactly matches this split-dependence (Parts B–C verify
both formulas exactly).

## 4. Why this is not addition of per-rank worst charges

PAIR_TRANSFER §1 bounds each inactive rank separately — `n(c) <= g_c`,
`n(b) <= g_b + R` with the transfer `R = u(b−c)n(c)/(b−w)` — and then adds
the per-rank contributions, bounding the interaction by AM–GM:
`uv/(Q+u) <= (1−√Q)²`. That AM–GM step is precisely the **worst case over
splits at fixed `Q`** of the per-rank addition; it is support-size dependent
(extra ranks add extra transfer terms) and leaves slack at every non-extremal
split.

The signed-charge comparison replaces the sum of per-rank worst charges by
one integral against the true low CDF:

- the negative part of `χ_i` (large low costs) cancels the positive part
  exactly, instead of being replaced by per-rank maxima;
- the interaction term is the **variance credit** `−ξT B_i Var_λ(t) <= 0`,
  kept explicitly instead of being bounded away by AM–GM;
- the remaining bound `ξT(1−t̄)(B_i t̄−1)` is split-invariant at fixed
  `(Q, w)` (§3).

**Quantified slack on the pair-nine seller** (Part C). At `Q = 4/5`,
`u = 1/100`, `v = 19/100`: the per-rank AM–GM worst case gives
`uv/(Q+u) = 19/8100 ≈ 0.002346` against `(1−√Q)² ≈ 0.011146` — a slack
factor `>= 4.75`. The signed-charge integral recovers this exactly: across
re-splits with `j = 1..4` at the same `(Q, w) = (4/5, 39/1000)`, the exact
`LowNum` moves (`0.04941, 0.04711, 0.04790, 0.04704` at `U_1`) while the
single-parameter bound stays fixed at `0.04941`, and the charge integral
equals the bound minus `ξT B_i Var` with `Var = 0, 0.00327, 0.00215, 0.00338`
respectively.

## 5. The pair-nine obstruction against the relaxed necessary system

The [pair-nine](../pair-nine/README.md) obstruction is an explicit finite
nine-cost seller at `K = T1` with exactly two inactive and six live ranks
(engine-verified), all six transfer brackets `β_i > 0`, and
`B(T1,2) − B(T0,1) = Σ qW_iβ_i > 0`. This defeats the **old pointwise
envelope** (pointwise `β_i <= 0`) and the pointwise transfer route.

The **relaxed necessary system** for an attaining seller with `j1 = 2`,
`m = 6`, actual odds `K <= T1` consists of the necessary conditions:

| # | Constraint | Obstruction |
|---|---|---|
| R1 | Physical aligned domain: `D_i>0`, `G_i>=0`, `U_i>=s`, `G_i=D_i−U_i+w`, `0<=ρ_i<=1`, `E(U_i)=qD_i` | holds |
| R2 | Physical activation: `A U_i/m' > 1/T1` at every live rank | holds |
| R3 | Scalar bounds: `Q > 57/100` (CONTACT_MEAN), `1−Q > 1/26` (MASS.md, two inactive ranks) | holds (`Q=4/5`) |
| R4 | **High-equality necessary condition**: `B(T1,2) >= 1 + (T1−K)qΣW_i >= 1` | **fails** (`B(T1,2) ≈ 0.883569 < 1`) |
| R5 | Wave3 stationarity (first-order variation conditions) | not checked here |

R4 follows from the inherited majorant
`S_high(K) + (T−K)qΣW_i <= B(T,j)` of general-inactive-transfer §1 at
`T = T1 >= K`: high equality `S_high(K) = 1` forces
`B(T1,j) >= 1 + (T1−K)qΣW_i`. The majorant is valid at `T1` because the
unrestricted eight-cost floor `g = 204903/250000 > T1/(1+T1)`. The obstruction
also fails high equality directly: its engine-replayed canonical high score is
`S_high(T1) ≈ 0.775973 < 1` (Part D).

**Relaxed necessary system vs actual sellers.** Every point in this note's
searches is an actual finite seller (exact costs and masses). The relaxation
is in the *constraints*: the filter imposes only necessary *inequalities*
(R1–R4). It does not impose the high-equality *equality* `S_high(K) = 1` at
the actual attained odds, nor stationarity (R5), nor — for search points —
the canonical activity replay that certifies the `j1=2/m=6` pattern (only the
pair-nine obstruction itself is engine-replayed for activity). A search point
passing R1–R4 is therefore **not proved attaining**; it is a point not
excluded by the relaxed necessary system. Conversely the pair-nine obstruction
is an actual, activity-verified seller that lies **outside** the relaxed
system (it fails R4).

## 6. Exact checks

Run `python3 -B verify_prefix_cdf.py` (exact `Fraction` arithmetic throughout;
floats only in diagnostics; imports the read-only engine
`unified-k/breaker/canonical_k.py`). Output is pinned in [results.txt](results.txt).

- **Part A** — on the pair-nine seller at both `T0` and `T1`: the exact
  identity `LowNum_i = ξTΣλ_ℓ(1−t_ℓ)(z_i/c_ℓ−1)`; the single inequality with
  exact gap `ξ(U_i−s)/(s c_ℓ(1+ξ))`; the variance identity
  `charge = single − ξT B_i Var`; the Cauchy–Schwarz form of `Var`; the sign
  pattern `χ_i(c) > 0 ⟺ c < c*_i ⟺ t(c) > 1/B_i`; and
  `t̄ = H_al(1−Q)/(Tqa w)` exactly. Here `ξ = 39/961`, `a = 961/1117`,
  `H_al = 813839935/4294967296`, `t̄(T1) = 4545296036975/12244330607886
  ≈ 0.371216`.
- **Part B** — re-splits of the low prefix with `j = 1,2,3,4` at fixed
  `(Q,w) = (4/5, 39/1000)`: `t̄` is **exactly invariant** across all four
  splits; `Var = 0` for the single atom and strictly positive otherwise.
- **Part C** — `LowNum` varies across splits and equals the exact inverse-moment
  formula of §3; the single-parameter bound is invariant; the AM–GM slack
  factor is `>= 4.75` (exact integer-square-root enclosures).
- **Part D** — the obstruction passes R1–R3 and fails R4:
  `B(T1,2) ≈ 0.883569 < 1`, `S_high(T1) ≈ 0.775973 < 1`, all six brackets
  positive, averaged bracket `≈ 0.006959 > 0`; majorant consistency
  `S_high(T1) <= B(T1,2)` and `B(T1,2) − B(T0,1) = ΣqW_iβ_i` re-verified
  against pair-nine's pinned values.
- **Part E** — exact grid of 5040 equal-hazard/equal-profit family points:
  1217 pass R1–R3; **max `B(T1,2) = 0.990889 < 1`**; 246 have positive
  averaged bracket, **all** with `B(T1,2) < 1`; **zero** points satisfy
  `B(T1,2) >= 1`.
- **Part F** — 4000 random exact samples over general families (unequal
  hazards `a_i`, decreasing profits `Y_i`): 454 pass R1–R3; max
  `B(T1,2) = 0.693020`; **zero** points satisfy `B(T1,2) >= 1`.

## 7. Interpretation and open questions

**Where the obstruction sits.** The pair-nine obstruction defeats the old
pointwise envelope on the physical domain (R1–R3) but lies outside the
high-equality necessary condition (R4). Under the relaxed necessary system
*with* R4 imposed, no sampled point — positive-bracket or not — survives at
all in either family searched. So the searches neither recover the averaged
comparison nor exhibit an obstruction satisfying high equality; they show the
R4 filter is extremely restrictive on these families (equal-family max
`0.990889` comes close to 1, so the supremum over the full physical domain is
not determined by this search).

**Two readings, both open.**

1. *Direct-certificate reading.* If `B(T1,2) <= 1` held on the whole physical
   active domain (a superset of which is the R1–R3 filter), then no attaining
   seller with `j1=2`, `K < T1` exists — the `m=6` branch would be excluded
   **directly**, without the transfer and without the missing predecessor
   cube. The signed-charge comparison of §3 sharpens the low-prefix term
   `ℓ_i(T,j)` inside `B` (it replaces the per-rank low AM–GM envelope by the
   exact integral with its variance credit), and is a candidate tool for such
   a certificate. The searches above are consistent with this reading but do
   not prove it; the equal-family max `0.990889` shows the margin is thin.
2. *Averaged-comparison reading.* The transfer question — does high equality
   plus stationarity force the averaged bracket `ΣqW_iβ_i <= 0` on the
   attaining domain — is not decided. No sampled point satisfies R4, so the
   searches contain no test case for it. An obstruction satisfying R4 (and
   ideally R5) would need `B(T1,2) >= 1`, which neither family reached.

**Next steps.** (i) Determine `sup B(T1,2)` over the R1–R3 filter by directed
interval subdivision (as in five-live-transfer for `m=5`), using the
signed-charge form of `ℓ_i`; (ii) add the wave3 stationarity conditions (R5)
to the filter and re-run the search; (iii) engine-replay the activity pattern
of any R4-surviving search point to separate relaxed-system points from
actual `j1=2/m=6` sellers.

## 8. Reproduction

```sh
cd unified-k/general-lab/prefix-cdf
python3 -B verify_prefix_cdf.py
```

Cross-checks against pinned upstream values: the majorants and brackets
reproduce [pair-nine/results.txt](../pair-nine/results.txt)
(`B(T0,1) ≈ 0.876610028208339`, `B(T1,2) ≈ 0.883569311492202`, difference
`≈ 0.00695928328386284`, score SHA-256
`b7b6e898...c43ed894` via the same engine replay in Part D).

## Clipped coefficients and the remaining comparison

Replace the algebraic comparison coefficient by `T(1−t_ℓ)₊`.
Let `J₊={ℓ:t_ℓ<1}`, `P₊=Σ_{J₊}p_ℓ` and `w₊=Σ_{J₊}p_ℓ c_ℓ`.
If J₊ is empty, the clipped numerator vanishes. Otherwise use probability
weights `λ_ℓ⁺=p_ℓ c_ℓ/w₊` on J₊. The same variance identity gives

```
LowNum_i ≤ (1+ξ)T w₊ [(1−t̄₊)(B_i t̄₊−1) − B_i Var_{λ⁺}(t)],
t̄₊ = H_al P₊/(T q a w₊).
```

The global alignment and denominator still use w from the full prefix.
The clipped bound uses the mass and first moment of a tail of the low
distribution, so the full pair (Q,w) alone does not specify its value.
This calculation bounds the comparison numerator. A canonical-score
certificate still needs a bound on the true low-to-low contributions,
as PAIR_TRANSFER supplies in its specific two-rank regime.
