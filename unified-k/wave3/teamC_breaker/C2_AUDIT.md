# C2 Audit: Motion 3 Apparent Counterexamples — Exact Hypothesis Verification

**Auditor:** Team C breaker (independent exact-rational audit)
**Date:** 2026-12-20
**Source data:** `c2_results.json` (`c2a_motion_disjunction`)
**Theorem under audit:** [PROJECTION_AND_VARIATION.md](../../prover/PROJECTION_AND_VARIATION.md) Theorem 3, eq. (10) and Motion 3 eq. (15)
**Exact checker:** [`verify_c2_m3_exact.py`](verify_c2_m3_exact.py) (pure `fractions.Fraction`, zero floats)

---

## 1. Bottom line

**All 5 apparent Motion 3 counterexamples in `c2_results.json` (where `rhs10 > 0`, i.e. `eq10_holds = false`) fail hypothesis (H2) exactly.** When (H2) is verified to hold exactly (16 cases across `selected_all_raise` and `min_dtau_opt`), eq. (10) is satisfied (`rhs10 < 0`) in every case. There are **zero genuine counterexamples** to Theorem 3 in the C2a dataset.

The separation is perfect and exact (zero-width rational intervals):

| H2 status (exact) | # cases | rhs10 sign | eq.(10) |
|---|---|---|---|
| H2 **fails** (S_X > 1) | 5 | all `> 0` | "violated" but theorem **does not apply** |
| H2 **holds** (S_X ≤ 1, P(R₀) ≤ 1) | 16 | all `< 0` | satisfied |

---

## 2. Strongest apparent counterexample (audited in full)

**Case:** `c2a_motion_disjunction.sample_all_lower[3]`
**Parameters:** k = 3, j = 2, tag = `multi_drop`

| Quantity | Float (from JSON) | Exact (Fraction) |
|---|---|---|
| γ_lp | 0.8670383646493304 | 7809587311901297/9007199254740992 |
| λ = 1−γ_lp | 0.1329616353506696 | 1197611942839695/9007199254740992 |
| K = γ/λ | 6.5209664604577515 | 7809587311901297/1197611942839695 |
| M3 step t | 1.0826682648547342e−03 | 2496463049812809/2305843009213693952 |
| rhs10 (float) | +7.319566694941049e−05 | — |
| **S_X at K_lp (exact)** | 1.0005505022 | **> 1 exactly** (zero-width interval) |
| **P(R₀) at K_lp (exact)** | 0.8882930541 | **≤ 1 exactly** (zero-width interval) |

### 2.1 Motion 3 parameter constraints — all satisfied exactly

- B₁ = (1−c₁)F₁ = 0.4900712551930250… > B₂ = (1−c₂)F₂ = 0.3839543360900221… (strict drop: **True**)
- t_max = min(1, (B₁−B₂)/B₁) = 0.21653365297094695…
- 0 < t = 0.0010826682648547342 < t_max: **True**

### 2.2 H2 verification — fails exactly

**(H2) condition 1:** P(R₀) ≤ 1 where P = λ·n_X, R₀ = c₂ ≈ 0.6160456639099778

```
n_X(R₀) = 6.6808222668…   (exact, zero-width)
P(R₀)   = λ · n_X(R₀) = 0.8882930541… ≤ 1   →  HOLDS
```

**(H2) condition 2:** S_X ≤ 1 where S_X = Σᵢ fᵢˣ(1−cᵢ)·n_X(θᵢˣ(1))

```
S_X = q_X · Σᵢ aᵢˣ Yᵢˣ n_X(θᵢˣ(1))
    = 1.0005505022…  (exact, zero-width interval [1.0005505022, 1.0005505022])
    > 1   →  FAILS
```

Per-term breakdown (exact):

| i | θᵢˣ(1) | term = q_X·aᵢˣ·Yᵢˣ·n_X(θᵢˣ(1)) |
|---|---|---|
| 1 | 0.1909487907… | 0.8225665983… |
| 2 | 0.5868369822… | 0.1779839039… |
| **Sum** | | **1.0005505022… > 1** |

### 2.3 Conclusion for this case

Since (H2) condition 2 fails **exactly** (S_X > 1 with mathematical certainty, not a floating-point artifact), Theorem 3's hypotheses are not satisfied. The apparent eq. (10) violation (`rhs10 = +7.32e−05 > 0`) is **not a genuine counterexample** — the theorem simply does not apply to this (F_old, X, M₁, λ) configuration.

This is consistent with the theoretical role of (H2): it requires the competitor X's canonical prefix P to define a reserve law ν_P achieving loss ≤ λW_X against M₁. When S_X > 1 at the given K, the competitor X is "too strong" at this λ — its own optimal γ*_X would require a different (lower) K — and the reserve law ν_P no longer certifies the loss bound.

### 2.4 Additional context: X's own canonical K*

Exact interval bisection gives K*_X ≈ 6.5182206871 < K_lp ≈ 6.5209664605, so γ*_X ≈ 0.8669898050 < γ_lp(F_old) ≈ 0.8670383646. This confirms the float report `d_gamma_vs_lp = −4.856e−05` (Motion 3 **lowers** γ), consistent with this being an `all_lower` case where F_old is near a local optimum.

---

## 3. Full dataset scan (all 21 M3 entries)

Exact H2 verification was run on every M3 entry in `c2_results.json`:

### 3.1 Apparent violations (rhs10 > 0) — all 5 fail H2 exactly

| Case | k | j | rhs10 (float) | S_X (exact) | S_X > 1 | P(R₀) ≤ 1 | H2 |
|---|---|---|---|---|---|---|---|
| sample_all_lower[0] | 3 | 2 | +3.638e−06 | 1.0000258162 | **True** | True | **FAILS** |
| sample_all_lower[1] | 3 | 2 | +8.204e−08 | 1.0000005623 | **True** | True | **FAILS** |
| sample_all_lower[2] | 3 | 2 | +1.933e−06 | 1.0000132450 | **True** | True | **FAILS** |
| sample_all_lower[3] | 3 | 2 | +7.320e−05 | 1.0005505022 | **True** | True | **FAILS** |
| sample_all_lower[4] | 3 | 2 | +1.314e−07 | 1.0000008809 | **True** | True | **FAILS** |

All five are k=3, j=2 cases from the `all_lower` category (all three motions lower γ). In every case, H2 condition 1 (P(R₀) ≤ 1) holds but condition 2 (S_X ≤ 1) fails.

### 3.2 H2-satisfying cases — all 16 have rhs10 < 0 (eq. 10 holds)

| Case | k | j | rhs10 (float) | S_X (exact) | H2 (exact) |
|---|---|---|---|---|---|
| selected_all_raise[0] | 3 | 2 | −7.056e−06 | 0.9999454729 | holds |
| selected_all_raise[1] | 3 | 2 | −3.013e−06 | 0.9999700148 | holds |
| selected_all_raise[2] | 4 | 2 | −4.840e−07 | 0.9999968021 | holds |
| selected_all_raise[3] | 4 | 2 | −1.386e−05 | 0.9998762445 | holds |
| selected_all_raise[4] | 5 | 2 | −1.494e−06 | 0.9999901808 | holds |
| selected_all_raise[5] | 5 | 2 | −1.185e−06 | 0.9999898552 | holds |
| selected_all_raise[6] | 6 | 2 | −9.866e−08 | 0.9999994073 | holds |
| selected_all_raise[7] | 6 | 2 | −2.764e−04 | 0.9977549200 | holds |
| selected_all_raise[8] | 7 | 2 | −1.753e−08 | 0.9999998986 | holds |
| selected_all_raise[9] | 7 | 2 | −4.628e−07 | 0.9999960193 | holds |
| selected_all_raise[10] | 8 | 4 | −2.790e−07 | 0.9999982904 | holds |
| selected_all_raise[11] | 8 | 2 | −1.679e−05 | 0.9998949735 | holds |
| selected_all_raise[12] | 8 | 6 | −8.849e−07 | 0.9999931432 | holds |
| min_dtau_opt[3] | 3 | 2 | −5.058e−06 | 0.9999642450 | holds |
| min_dtau_opt[4] | 4 | 2 | −1.566e−06 | 0.9999899126 | holds |
| min_dtau_opt[5] | 5 | 2 | −1.886e−07 | 0.9999987648 | holds |

In all 16 cases, both H2 conditions hold exactly (zero-width intervals) and rhs10 < 0, confirming eq. (10).

---

## 4. Interpretation

The exact verification reveals a clean dichotomy:

- **S_X > 1 at K_lp** ⟺ **rhs10 > 0** (apparent violation, but H2 fails so theorem doesn't apply)
- **S_X ≤ 1 at K_lp** ⟺ **rhs10 < 0** (H2 holds, eq. 10 satisfied)

This is not coincidental. The quantity `rhs_direct = new_exc − old_exc` in `evaluate_eq10` measures the excess difference E_{ν_P,M₁}[L_X − λW_X] − E_{ν_P,M₁}[L_{F_old} − λW_{F_old}]. When S_X > 1, the competitor X violates the loss bound at λ under its own canonical reserve law, which is precisely the content of (H2) condition 2. The positive rhs10 is a symptom of H2 failure, not an independent violation of the theorem's conclusion.

**No genuine counterexample to Theorem 3 exists in the C2a Motion 3 dataset.**

---

## 5. Caveats and scope

1. **H1 not independently verified.** H1 (F_old incurs loss ≥ λW_{F_old} against M₁ at every reserve R) is guaranteed by the LP construction (M₁ is the worst buyer, γ_lp is the min-max ratio). This audit did not re-derive M₁ exactly from the LP; it relies on the float LP solution for γ_lp and K. The exact verification uses `Fraction(float64_value)` for all inputs, so results are exact **for those specific rational inputs**.

2. **K_lp is a float64 approximation.** The exact K* for F_old may differ slightly from the float64 K_lp used here. However, the H2 failure margin (S_X − 1 ≈ 5.5e−04 for the strongest case) is orders of magnitude larger than float64 epsilon, so the conclusion is robust.

3. **First-order conditions (eq. 12, 13, 15) also fail** for the audited case (`hatJ_prev_plus = −0.061`, `hatJ_curr_minus = +0.830`, `KP − RHS15_r = −0.068`), but these are derived from eq. (10) under H1+H2 and inherit the same H2 failure. They are not independent counterexamples.

4. **Scope:** This audit covers only the M3 (Motion 3) entries in `c2a_motion_disjunction`. The C2b hole-flattening results and M1/M2 motions were not audited here.

---

## 6. Reproduction

```sh
cd unified-k/wave3/teamC_breaker
python3 verify_c2_m3_exact.py
```

Requires: Python 3.12+, `canonical_k.py` from `../../breaker/` (pure stdlib for exact path; numpy/scipy only for the float path which is not used by the exact checker).
