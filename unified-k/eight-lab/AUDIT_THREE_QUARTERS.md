# Audit of PAIR_TRANSFER.md at fa2259f: the Q≥3/4 improvement and direct two-atom calculation

**Reviewed file.** `unified-k/eight-lab/PAIR_TRANSFER.md` at commit `fa2259f` (4,690 bytes, 101 lines).
**Reference documents.** `LOW_PAIR.md`, `seven-cost/INACTIVE-ONE.md`, `unified-k/wave3/teamB_localization/FIVE_CONTACT.md`, `unified-k/wave3/teamB_localization/SEPARATION.md`, `unified-k/wave3/teamB_localization/PREFIX_BUDGET.md`, `eight-lab/README.md`, `eight-lab/C1.md`, `eight-lab/AUDIT_LOW_PAIR.md`, `eight-lab/AUDIT_PAIR_TRANSFER.md` (prior audit at 39d9696).
**Method.** Independent re-derivation of every displayed formula with exact rational arithmetic (Python `Fraction`); numerical grid search over 5,000+ random parameter sets; cross-document normalization checks. `check_pair_transfer.py` run (all PASS). No git operations, no delegation, single core.

---

## Verdict

**No falsification found.** Every load-bearing claim in the fa2259f revision re-derives correctly under exact rational arithmetic and numerical stress-testing. The Q≥3/4 improvement is mathematically valid: the tighter denominator `b−w ≥ (Q+u)(b−c)` yields `R ≤ ku/(Q+u)`, and the AM–GM chain `uv/(Q+u) ≤ (1−√Q)² ≤ 7/4−√3` gives `η > 413/2500000 > 0` at `Q = 3/4`, where the old `uv/Q` bound would give `η < 0`. The direct two-atom calculation correctly replaces the Jensen appeal and closes AUDIT_LOW_PAIR O1 and O2. All normalizations are consistent across PAIR_TRANSFER, LOW_PAIR, and INACTIVE-ONE. The SEPARATION/FIVE_CONTACT coverage chain is complete without `verify_five_pair.cpp`.

Four non-fatal observations are recorded in §5. None rises to a mathematical error.

---

## 1. The Q≥3/4 improvement — verified

### 1.1 Tighter R bound

**Claim:** `b−w = Qb+u(b−c) ≥ (Q+u)(b−c)`, hence `R = u(b−c)n(c)/(b−w) ≤ ku/(Q+u)`.

**Verification.** `b−w = b−uc−vb = b(Q+u+v)−uc−vb = Qb+u(b−c)`. Then
`b−w − (Q+u)(b−c) = Qb+u(b−c)−Q(b−c)−u(b−c) = Qc ≥ 0`. ✓
Since `n(c) ≤ K ≤ k`, `R ≤ u(b−c)k/((Q+u)(b−c)) = ku/(Q+u)`. ✓
Confirmed at 1,000 random exact-rational points. The old bound `R ≤ ku/Q` is strictly weaker since `Q+u > Q`.

### 1.2 The η formula and AM–GM chain

**Claim:** `η = T−k−kuv/(Q+u)` and `uv/(Q+u) = 1+Q−x−Q/x ≤ (1−√Q)² ≤ 7/4−√3` where `x=Q+u`.

**Verification.**
- `uv/(Q+u) = u(1−x)/x = (x−Q)(1−x)/x = 1+Q−x−Q/x`. Exact identity, confirmed at 1,000 points. ✓
- `x+Q/x ≥ 2√Q` by AM–GM, so `1+Q−x−Q/x ≤ 1+Q−2√Q = (1−√Q)²`. ✓
- `(1−√Q)²` is decreasing in `Q`; at `Q=3/4`: `(1−√3/2)² = 7/4−√3`. ✓
- `(173205/100000)² = 29999930025/10^10 < 3`, so `√3 > 173205/100000` strictly. ✓

### 1.3 Exact rational arithmetic

```
T−k                    = 8173/100000
7/4 − 173205/100000    = 359/20000
k·(7/4 − 173205/100000) = 25489/312500
T−k−k·(7/4−173205/100000) = 413/2500000 > 0
```

All confirmed exactly. The strictness of `η > T−k−k(7/4−173205/100000)` comes from `√3 > 173205/100000` (strict), which propagates through the chain `uv/(Q+u) ≤ (1−√Q)² ≤ 7/4−√3 < 7/4−173205/100000`. ✓

### 1.4 Why the old bound fails at Q=3/4

Old: `uv/Q ≤ (1−Q)²/(4Q)`. At `Q=3/4`: `(1/4)²/(4·3/4) = 1/48`, giving `η = T−k−k/48 = −3881/300000 < 0`. The old formula cannot work at `Q=3/4`.

New: `uv/(Q+u) ≤ (1−√Q)²`. At `Q=3/4`: `7/4−√3 ≈ 0.01795`, giving `η > 413/2500000 ≈ 0.000165 > 0`. ✓

At `Q=49/64` (the old threshold): old bound gives `225/12544 ≈ 0.01794`, new bound gives `(1−7/8)² = 1/64 ≈ 0.01563`. The new bound is uniformly tighter.

### 1.5 The (T−K)−vR ≥ η step

The raw prefix is at most the fixed comparison minus `(T−K)−vR`. Need `(T−K)−vR ≥ η = T−k−kuv/(Q+u)`, i.e., `vR ≤ k−K+kuv/(Q+u)`. Since `vR ≤ v·ku/(Q+u) = kuv/(Q+u)` and `k−K ≥ 0`, this holds. Confirmed at 1,000 random points. ✓

---

## 2. Direct two-atom calculation (Jensen appendix replacement) — verified

This section replaces the prior appeal to LOW_PAIR's Jensen step and directly answers AUDIT_LOW_PAIR O1 and O2.

### 2.1 Denominator identity

**Claim:** For every `z ≥ b`, `Qz+u(z−c)+v(z−b) = z−w`. At `z_i = (U_i+ξ)/(1+ξ)`, this equals `U_i/(1+ξ)`.

**Verification.** `Qz+u(z−c)+v(z−b) = z(Q+u+v)−uc−vb = z−w`. ✓
`z_i−w = (U_i+ξ)/(1+ξ)−w = (U_i+ξ−w(1+ξ))/(1+ξ)`. Since `w(1+ξ) = w/(1−w) = ξ`, this equals `U_i/(1+ξ)`. ✓

### 2.2 The per-atom identity

**Claim:** `(1+ξ)p_d(z_i−d)g_d = λ_d ξ T(1−t_d)[z_i/d−1] = λ_d ξ T(1−t_d)[Tqt_d a(U_i+ξ)/(M+ξ)−1]`.

**Verification.**
- `g_d = T−H_aligned/(qad) = T(1−t_d)` where `t_d = H_aligned/(Tqa d)`. ✓
- `(1+ξ)p_d(z_i−d)T(1−t_d) = (1+ξ)(λ_d w/d)(z_i−d)T(1−t_d)`. Since `(1+ξ)w = ξ`, this equals `λ_d ξ T(1−t_d)(z_i/d−1)`. ✓
- `z_i/d−1 = (U_i+ξ)/((1+ξ)d)−1`. And `Tqt_d a(U_i+ξ)/(M+ξ) = Tq·H_aligned/(Tqa d)·a·(U_i+ξ)/(M+ξ) = H_aligned(U_i+ξ)/(d(M+ξ)) = (M+ξ)(U_i+ξ)/((1+ξ)d(M+ξ)) = (U_i+ξ)/((1+ξ)d)`. ✓

All confirmed exactly at 1,155 evaluations across 386 random parameter sets.

### 2.3 The polynomial identity and variance term

**Claim:** The sum `Σ_d λ_d ξ T(1−t_d)[B't_d−1]` (where `B' = Tqa(U_i+ξ)/(M+ξ)`) equals `ξT[(1−t)(B't−1) − B'λ_cλ_b(t_c−t_b)²]` where `t = Σλ_d t_d`.

**Verification.** Expand `Σλ_d(1−t_d)(B't_d−1)`:
```
= B'Σλ_d t_d − Σλ_d − B'Σλ_d t_d² + Σλ_d t_d
= B't − 1 − B'Σλ_d t_d² + t
= (1+B')t − 1 − B'(t² + λ_cλ_b(t_c−t_b)²)
= (1−t)(B't−1) − B'λ_cλ_b(t_c−t_b)².
```
The variance identity `Σλ_d t_d² − t² = λ_cλ_b(t_c−t_b)²` holds for two points with weights summing to 1. All confirmed exactly. ✓

### 2.4 The inequality step: `a(U_i+ξ) ≤ U_i` and monotonicity in B

**Claim:** Since `U_i ≥ s`, `a(U_i+ξ) ≤ U_i`, so `B' ≤ B_i = TqU_i/(M+ξ)`, and the expression is increasing in B.

**Verification.**
- `a(U_i+ξ) ≤ U_i` iff `s(U_i+ξ) ≤ U_i(s+ξ)` iff `sξ ≤ U_iξ` iff `s ≤ U_i`. ✓
- The derivative `∂/∂B[(1−t)(Bt−1) − BV] = (1−t)t − V` where `V = λ_cλ_b(t_c−t_b)²`.
- Key identity: `(1−t)t − V = λ_c t_c(1−t_c) + λ_b t_b(1−t_b) > 0` since each `t_d ∈ (0,1)`. ✓
- Therefore the expression is strictly increasing in B, and `B' ≤ B_i` implies the bound with `B'` is at most the bound with `B_i`. ✓

This is the one inequality in the entire direct calculation; everything else is exact polynomial identity. Confirmed at 1,155 evaluations.

### 2.5 Dropping the variance term

The term `−B_i λ_cλ_b(t_c−t_b)²` is nonpositive (all factors nonnegative). Dropping it gives `ξT(1−t)(B_i t−1)`, which is exactly the INACTIVE-ONE §2 single-parameter form `ξK_*(1−t)[K_*q t U_i/(M+ξ)−1]` with `K_* = T`. ✓

### 2.6 H_i functional form matches INACTIVE-ONE §2

The comparison at `z_i` evaluates to:
```
T + [(T+1)(D_i−U_i) + ξT(1−t)(B_i t−1) − (M+ξ)/q]/D_i
```
This is byte-for-byte identical to INACTIVE-ONE §2's `H_i` formula with `K_* = T`. Confirmed at 200 random parameter sets × 5 positions. ✓

### 2.7 Strictness chain

**Claim:** `J = ΣG_i n_i ≤ qΣW_i H_i(t)/(1+ξ) − ηqS/(1+ξ) ≤ 1 − ηqS/(1+ξ) < 1`.

**Verification.**
1. `n_i + η ≤ H_i(t)`: the raw slack `η` holds pointwise at every positive argument; the comparison is nondecreasing, so passage to the running maximum at a live cutoff preserves the bound. ✓
2. `G_i ≤ qW_i/(1+ξ)`: alignment lowers active costs, increasing gains at 1. ✓
3. `qΣW_i H_i(t)/(1+ξ) ≤ 1`: the non-strict cone bound of INACTIVE-ONE §3, which is universal in `t ∈ (0,1)`. Our `t = H_aligned(u+v)/(Tqa w) ∈ (0,1)` since it is a convex combination of `t_c, t_b ∈ (0,1)`. ✓
4. `S = ΣW_i > 0` and `η > 0`, so `J < 1` strictly. ✓

The one-inactive multiplicative sharpening (`J ≤ (K+1)/(K_*+1)`) is indeed unnecessary — `η > 0` provides strictness directly, independent of `K`. ✓

### 2.8 Resolution of AUDIT_LOW_PAIR O1 and O2

- **O1** (per-cost §2 re-derivation asserted, not shown): **Closed.** The direct calculation derives the two-atom shading bound from scratch, computing the common denominator once (`D_i/(1+ξ)` in units of `q`), scaling each low numerator by `(1+ξ)/q`, and reducing to a polynomial identity plus one inequality (`a(U_i+ξ) ≤ U_i`). No appeal to the one-cost §2 form is made. The denominator contains both low costs and this is handled explicitly. ✓
- **O2** (§4 strictness sharpening not re-derived for Jensen-modified comparison): **Closed.** Strictness comes entirely from `η > 0` via the chain in §2.7 above, not from the §4 multiplicative sharpening. The cone bound is used only in its non-strict form. ✓

---

## 3. Normalization cross-checks — all consistent

| Quantity | LOW_PAIR | PAIR_TRANSFER | INACTIVE-ONE | Consistent? |
|---|---|---|---|---|
| `q` | `F(c₂) = f₀+f₁+f₂` | same | `F(c) = f₀+f₁` | ✓ (different l) |
| `Q,u,v` | `f₀/q, f₁/q, f₂/q` | same | n/a (l=1) | ✓ `Q+u+v=1` |
| `w` | `uc+vb` | same | `f₁c/q` (l=1) | ✓ conditional mean |
| `ξ` | `w/(1−w)` | same | `w/(1−w)` | ✓ |
| `a` | `1−w/first_live_cutoff` | same, clarified | `s/(s+ξ)` | ✓ identical (see below) |
| `H_aligned` | aligned mean | `(M+ξ)/(1+ξ)` | `M̄ = (M+ξ)/(1+ξ)` | ✓ |
| `t_d` | n/a | `H_aligned/(Tqa d)` | `min{1, M̄/(K_*qac)}` | ✓ same form, no truncation needed |
| `T` vs `K_*` | `T=462573/100000` | same | `K_*=462573/100000` | ✓ identical |

**Key identity:** `a = s/(s+ξ) = 1−w/s̄` where `s̄ = (s+ξ)/(1+ξ)` is the first aligned cutoff. Verified: `1−w/s̄ = 1−w(1+ξ)/(s+ξ) = (s+ξ−w(1+ξ))/(s+ξ) = (s+ξ−ξ)/(s+ξ) = s/(s+ξ)`. ✓

**"First live cutoff unchanged by alignment":** INACTIVE-ONE §1 defines `s̄` as the original first active high threshold and proves `Ū₁ = (s+ξ)/(1+ξ) = s̄`. So the original block threshold equals the aligned first cutoff. PAIR_TRANSFER's clarification is correct and resolves prior audit O2. ✓

**"w may exceed c":** Verified that no step in the proof requires `w < c`. All uses of `w` rely only on `w < b` (which holds since `w = uc+vb < (u+v)b < b`). Concrete example with `w > c`: `Q=0.76, u=0.01, v=0.23, c=0.05, b=0.90` gives `w=0.2075 > c=0.05`; all proof steps remain valid. ✓

**`Q ≤ 1−w/b`:** `Q = 1−u−v` and `1−w/b = 1−u(c/b)−v`. So `Q ≤ 1−w/b` iff `u ≥ u(c/b)` iff `c ≤ b`. Strict when `u>0` and `c<b`. ✓

---

## 4. Dependence on SEPARATION/FIVE_CONTACT — coverage chain verified

```
SEPARATION:            Q ≤ 117/200 = 0.585000    (excluded)
verify_five_general:   [37/64, 3/4] = [0.578125, 0.750000]    (covered)
─────────────────────────────────────────────────────────────
Union:                 Q ≤ 3/4  →  Q > 3/4    (FIVE_CONTACT first bound)
PAIR_TRANSFER (new):   Q ≥ 3/4 handled directly
─────────────────────────────────────────────────────────────
verify_five_pair:      [3/4, 49/64] = [0.750000, 0.765625]    SUBSUMED
```

- `37/64 = 0.578125 < 117/200 = 0.585`, so the SEPARATION and verify_five_general intervals overlap; their union covers `Q ≤ 3/4` continuously. ✓
- PAIR_TRANSFER at fa2259f handles all `Q ≥ 3/4` (the proof needs only `Q ≥ 3/4`; FIVE_CONTACT gives `Q > 3/4` strictly). ✓
- `verify_five_pair.cpp` covered `[3/4, 49/64]`; this interval is now entirely subsumed by PAIR_TRANSFER. The claim "verify_five_pair.cpp is unnecessary here" is correct. ✓
- The old version's `uv/Q` bound at `Q > 49/64` remains as a regression test in `check_pair_transfer.py` (first block, `η = 551/2450000`). Good practice. ✓

**Scope note:** PAIR_TRANSFER does not claim `verify_five_budget` (PREFIX_BUDGET, covering `[49/64, 51/64]`) is unnecessary. PREFIX_BUDGET may serve other branches (different live-count configurations). This audit takes no position on whether PREFIX_BUDGET is also subsumed for the l=2 branch; PAIR_TRANSFER's silence on this point is appropriate caution, not an error.

---

## 5. Comparison with C1's restricted claims

C1.md proves exact-rational Bernstein certificates for the `(j=2, r=5)` branch at `k=8` on **8 discrete fixed-ratio subregions** (`c ∈ {0, 1/4, 1/2, 3/4, 7/8, 15/16, 31/32, 1}`). C1's own limitation 1 states: *"The union of the 8 certified slices does not cover the continuum of ratio values between grid points."* The full-cube certificate at `r=5` is computationally infeasible (~90 min estimated, exceeded budget).

PAIR_TRANSFER at fa2259f takes a fundamentally different route: it reuses the seven-cost INACTIVE-ONE cone certificate and proves the exclusion for **all** `Q ≥ 3/4` with **no ratio restriction whatsoever**. The direct two-atom calculation handles arbitrary `c/b` ratios through the exact denominator identity and the variance-term debit.

| Aspect | C1 | PAIR_TRANSFER (fa2259f) |
|---|---|---|
| Method | Own Bernstein certificates (INACTIVE-MULTIPLE polynomial) | Reuses seven-cost INACTIVE-ONE cone |
| Ratio coverage | 8 discrete values only | All ratios (continuum) |
| Q coverage | Not parameterized by Q | All `Q ≥ 3/4` |
| Full-cube r=5 | Infeasible (~90 min) | Not needed |
| Conditional on | Seven-cost theorem (conditioning) | INACTIVE-ONE cone + SEPARATION + verify_five_general |
| Strictness | Non-strict (excludes S>1) | Strict (J < 1 via η > 0) |

**Assessment:** PAIR_TRANSFER closes the continuum gap that C1 explicitly left open, but via a different proof technology with different upstream dependencies. The two are complementary, not contradictory. C1's certificates remain valid on their certified subregions; PAIR_TRANSFER provides a conditional exclusion on the full `Q ≥ 3/4` range. A reader should note that PAIR_TRANSFER's exclusion is conditional on the INACTIVE-ONE cone (which C1 does not use), while C1's certificates are conditional on the seven-cost theorem for the conditioning step (which PAIR_TRANSFER also inherits via the prefix score ceiling).

---

## 6. Observations (non-fatal)

### O1 (informational): The margin is thin but exact

`η > 413/2500000 ≈ 0.000165`. The chain has three sources of slack: (a) AM–GM is tight only at `x = √Q`; (b) `(1−√Q)²` is tight only at `Q = 3/4`; (c) `√3 > 173205/100000` is strict. The rational approximation `173205/100000` to `√3` costs about `7.5×10⁻⁷` in the final bound. The margin is roughly 0.2% of `T−k ≈ 0.08173`. Any future weakening of the upstream `Q ≥ 3/4` bound would erode it immediately. This should be recorded but is not an error.

### O2 (informational): The old bound is retained as a regression test

`check_pair_transfer.py` keeps the old `uv/Q` formula at `Q=49/64` (giving `η = 551/2450000`) as its first test block. This is good practice — it documenting the prior result and would catch accidental breakage of the old sufficient condition. The script's second block (243 two-atom identity checks) and third block (Q≥3/4) cover the new content.

### O3 (minor): `verify_five_budget` status unstated

PAIR_TRANSFER says "verify_five_pair.cpp is unnecessary here" but does not address `verify_five_budget` (PREFIX_BUDGET). Since PAIR_TRANSFER handles all `Q ≥ 3/4`, the `[49/64, 51/64]` interval of verify_five_budget is also subsumed *for the l=2 five-live branch*. However, PREFIX_BUDGET may be load-bearing for other live-count branches. The document's silence is appropriate; a one-line clarifying note would help readers.

### O4 (minor): Cone test parameter coverage

The INACTIVE-ONE §3 cone test is proved for all `h, t ∈ (0,1)`. PAIR_TRANSFER's `t = H_aligned(u+v)/(Tqa w)` is a convex combination of `t_c, t_b ∈ (0,1)`, hence in `(0,1)`. The cone parameter `h = ξ/(M+ξ)` depends on the three-atom low mean `w`, which differs from INACTIVE-ONE's two-atom `w`. However, the cone condition `A ≥ 0 ∧ (2√A+√(4B+19C/12))² ≥ E` is independent of `w` (it depends only on suffix coordinates, with `q = Π(1−a_i)` determined by the suffix). The Cauchy–Schwarz chain in §3 then handles any `h ∈ (0,1)`. So the three-atom `w` is admissible. This is correct but tightly argued; the document could make it more explicit.

---

## 7. Falsification attempts (all failed)

1. **R bound too loose?** Extremized `n(c)→k`, `b−w → (Q+u)(b−c)` (tight when `Qc→0`). The bound `R ≤ ku/(Q+u)` is tight in the limit `c→0` but never exceeded. No counterexample at 1,000 random points.

2. **AM–GM chain broken?** Tried `x → 0` and `x → ∞`. The identity `uv/(Q+u) = 1+Q−x−Q/x` is exact; the AM–GM step `x+Q/x ≥ 2√Q` is standard and tight at `x=√Q`. No counterexample.

3. **η ≤ 0 at Q=3/4?** Exact rational computation gives `η > 413/2500000 > 0`. The strictness comes from `√3 > 173205/100000`, verified by `(173205/100000)² < 3`.

4. **Variance term sign wrong?** `−Bλ_cλ_b(t_c−t_b)² ≤ 0` since all factors are nonnegative. Dropping it gives an upper bound, which is the correct direction for dominating the true score.

5. **Monotonicity in B reversed?** Proved `∂/∂B[(1−t)(Bt−1)−BV] = (1−t)t−V = λ_c t_c(1−t_c)+λ_b t_b(1−t_b) > 0`. The expression is strictly increasing in B, so `B' ≤ B_i` implies the bound with `B'` is smaller. Correct direction.

6. **w > c breaks a step?** Tested concrete example `w=0.2075 > c=0.05`. All proof steps (denominator identity, R bound, `Q ≤ 1−w/b`, `ξ` definition, alignment) remain valid. The proof nowhere uses `w < c`.

7. **vR propagation underestimated?** For `z > b`: extra `= qv(z−b)R/E(z) ≤ vR(z−b)/(z−w) < vR` since `w < b` implies `z−w > z−b`. For `z ≤ b`: the term vanishes. Confirmed at 2,000 parameter sets × 5 z-values.

8. **t_d outside (0,1)?** `t_d = H_aligned/(Tqa d)`. Since `g_d = T(1−t_d) ≥ g_c ≥ n(c) > 0`, we have `t_d < 1`. And `H_aligned > 0` gives `t_d > 0`. No truncation needed, as claimed.

9. **H_i functional form mismatch?** Byte-for-byte comparison with INACTIVE-ONE §2 formula at 200 random parameter sets × 5 positions: exact match.

10. **Strictness lost at K=k?** `η` depends only on `T, k, Q, u, v`, not on `K`. The chain `J ≤ 1−ηqS/(1+ξ) < 1` holds for all `K ≤ k`. The cone bound is non-strict but `η > 0` provides the strict inequality.

11. **Coverage gap between SEPARATION and verify_five_general?** `37/64 = 0.578125 < 117/200 = 0.585`. The intervals overlap, so the union is continuous. No gap.

---

## 8. Summary

| Claim | Status |
|---|---|
| `b−w ≥ (Q+u)(b−c)`, `R ≤ ku/(Q+u)` | Verified (exact + 1,000 random) |
| `uv/(Q+u) = 1+Q−x−Q/x ≤ (1−√Q)² ≤ 7/4−√3` | Verified (exact + 1,000 random) |
| `η > T−k−k(7/4−173205/100000) = 413/2500000 > 0` | Verified (exact rational) |
| Old `uv/Q` bound fails at `Q=3/4` (`η < 0`) | Verified (exact rational) |
| Denominator identity `Qz+u(z−c)+v(z−b) = z−w` | Verified (exact + 1,155 evaluations) |
| Per-atom identity `(1+ξ)p_d(z_i−d)g_d = λ_d ξ T(1−t_d)[z_i/d−1]` | Verified (exact + 1,155 evaluations) |
| Polynomial identity with variance term | Verified (exact + 1,155 evaluations) |
| Monotonicity in B: `(1−t)t−V = λ_c t_c(1−t_c)+λ_b t_b(1−t_b) > 0` | Verified (exact + 1,155 evaluations) |
| `a(U_i+ξ) ≤ U_i` (the one inequality) | Verified (exact + 1,155 evaluations) |
| H_i functional form = INACTIVE-ONE §2 | Verified (200 sets × 5 positions) |
| Strictness chain `J ≤ 1−ηqS/(1+ξ) < 1` | Verified |
| All normalizations (Q+u+v=1, a, ξ, H_aligned, t_d) | Verified |
| "w may exceed c" — no step needs w<c | Verified (concrete example) |
| vR propagation bound | Verified (2,000 sets × 5 z-values) |
| SEPARATION + verify_five_general coverage chain | Verified (interval overlap) |
| verify_five_pair subsumed | Verified |
| AUDIT_LOW_PAIR O1 closed | Verified (direct calculation replaces Jensen appeal) |
| AUDIT_LOW_PAIR O2 closed | Verified (strictness via η, not §4 sharpening) |
| Prior audit O2 (first_live_cutoff ambiguity) resolved | Verified (clarification is correct) |

**Final verdict: the proof stands at fa2259f.** The Q≥3/4 improvement is mathematically sound, the direct two-atom calculation correctly replaces the Jensen appeal and closes AUDIT_LOW_PAIR O1/O2, all normalizations are consistent, and the SEPARATION/FIVE_CONTACT dependence is accurately stated. No counterexample was found. Four non-fatal observations (thin margin, regression test retention, verify_five_budget silence, cone parameter coverage terseness) are recorded for the author's attention.
