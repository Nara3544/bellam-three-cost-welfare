# C1 Reassessment: Coordinated (a, Y) Strict-Drop Attack on H4 at k = 8, 9, 10

**Author:** Team C breaker (independent follow-up to `attack_c1_h4_k8_9_10.py`)
**Date:** 2026-12-20
**Script:** [`c1_joint.py`](c1_joint.py) — results in [`c1_joint_results.json`](c1_joint_results.json)
**Scope:** k = 8, 9, 10 only. No git operations. No tracked files outside this directory modified.

---

## 1. Bottom line

**H4 (γ_k = τ_D^(k)) survived every coordinated attack at k = 8, 9, 10**, including attacks at K strictly *below* the refined diagonal benchmark. The staircase baseline remained the best score found in every experiment. Zero candidates with S > 1 + 1e-11.

The reassessment adds three things beyond the original C1 run:

1. **True diagonal benchmark uncertainty is now quantified** (numerically): the diagonal Hessian at the C1-refined optimum is positive definite, giving a *local* lower bound K_D^true ≥ K_refined − δ_K with δ_K ≤ 2.6e-12.
2. **The diagonal is a jump discontinuity of S, not a smooth critical point.** One-sided finite-difference derivatives scale like 1/h (jump size ~0.03 for k = 8), so gradient-following optimizers are structurally blind at the diagonal. This is the adverse-tie kink that Motion 3's RHS_l / RHS_r distinction addresses.
3. **A structurally independent attack** using coordinated (a, Y) moves that respect the tie combinatorics — cost-preserving, mean-preserving, step-drop + hazard compensation, and SLSQP with explicit strict-drop constraints — found no direction that increases S.

---

## 2. Exact vs numerical distinctions

| Claim | Status | Evidence |
|---|---|---|
| Diagonal Hessian positive definite at refined optimum (k = 8, 9, 10) | **Numerical** (float64 central FD, h = 1e-5) | min eigenvalue 3.17e-3 / 2.54e-3 / 2.08e-3; all eigenvalues > 0 |
| Local bound K_D^true ≥ K_refined − δ_K | **Numerical** (float64; depends on grad_inf from C1 and FD Hessian) | δ_K = 7.7e-13 / 1.9e-12 / 2.6e-12 for k = 8 / 9 / 10 |
| Fresh Nelder-Mead re-optimization finds zero improvement | **Numerical** (float64) | ΔK = 0.0 (to machine precision) for all three k |
| S has a jump discontinuity at the exact diagonal | **Numerical** (float64 one-sided FD; consistent with the exact adverse-tie kink analysis in WAVE2_FINDINGS.md §4) | One-sided derivatives scale as 1/h; jump size ~0.03 (k = 8, Y_1 drop) |
| S(K_D + δ) = 1 + 0.291174·δ near K_D (k = 8) | **Numerical** (float64) | Linear to machine precision for \|δ\| ≤ 0.1; dS/dK identical from both sides |
| All coordinated attacks fail to beat baseline | **Numerical** (float64, n_grid ≤ 512) | See §4–§5 |
| H4 survives at K < K_D | **Numerical** (float64) | See §5 |
| **No exact (Fraction) certificate was produced in this reassessment.** All results are float64 numerical evidence, not proofs. The local benchmark bound is not a rigorous lower bound on the global infimum τ_D^(k) — a distant diagonal point with lower τ is not excluded. | | |

---

## 3. True diagonal benchmark uncertainty

The C1-refined staircases have grad_inf(τ) ~ 1.3e-8 – 1.9e-8. We computed the diagonal Hessian of τ in logit coordinates (central FD, h = 1e-5):

| k | K_refined | min eigenvalue | max eigenvalue | pos. def. | local δ_K | fresh re-opt ΔK |
|---|---|---|---|---|---|---|
| 8 | 4.543614636232928 | 3.166e-3 | 3.067e-2 | yes | 7.7e-13 | 0.0 |
| 9 | 4.481459137068817 | 2.539e-3 | 2.812e-2 | yes | 1.9e-12 | 0.0 |
| 10 | 4.432814364819338 | 2.077e-3 | 2.612e-2 | yes | 2.6e-12 | 0.0 |

The local bound uses the standard inequality: if ‖grad τ‖ ≤ g and the Hessian has minimum eigenvalue μ > 0, then τ_D^true ≥ τ_refined − g²/(2μ) *in a neighborhood*. Converting via dK/dτ = (1+K)² gives δ_K above.

**Critical caveat:** this is a *local* bound only. It says the true diagonal optimum *near the refined point* is within ~1e-12 in K. It does **not** exclude a distant region of the diagonal parameter space with strictly lower τ. Closing this gap globally requires either a global diagonal optimization certificate or an analytic lower bound on τ_D^(k) — both remain open.

**Attack implications:** we attacked at both K = K_refined and K = K_refined − δ_K (the lowest K consistent with the local bound). A candidate with S > 1 at K ≤ K_refined − δ_K would be strong numerical evidence against H4; one with S > 1 only inside (K_refined − δ_K, K_refined] would be inconclusive. No candidate exceeded baseline at either level.

---

## 4. The jump discontinuity at the diagonal

On the exact diagonal, all high-buyer profits are tied: B_i = (1−c_i)F_i = q·Y_i = q(1−s) for all i. Under the adverse-tie rule (buyer picks the smallest optimal price), the thresholds θ_i(1) depend discontinuously on Y at the tie point. Consequences measured numerically:

- **One-sided FD derivatives diverge as 1/h.** For k = 8, lowering Y_1 by h changes S by ≈ −0.031 *regardless of h* (h = 1e-4, 1e-5, 1e-6 all give the same ΔS). This is a jump, not a gradient.
- **The jump is always negative** (S decreases) for every unilateral Y perturbation direction tested (drop and bypass, all indices, k = 8, 9, 10).
- **S is perfectly linear in K near K_D:** dS/dK = 0.291174 (k = 8), identical from both sides. At K_D − 0.001 the baseline drops to S = 0.99970883.

This kink is exactly the RHS_l / RHS_r one-sided distinction of Motion 3 (PROJECTION_AND_VARIATION.md eq. 15; WAVE2_FINDINGS.md §4). It means **standard smooth calculus cannot prove local optimality of the staircase** — any proof must handle the adverse-tie kink explicitly.

---

## 5. Coordinated attack design and results

Unlike C1's generic optimizers on independent (a, Y), this attack uses moves that respect the tie combinatorics:

| Attack family | Description | Result (k = 8, 9, 10) |
|---|---|---|
| Cost-preserving single-index | Perturb a_i, recompute Y = (1−c)/P keeping all c_i fixed | All decrease S |
| Cost-preserving pair-index | Perturb a_i, a_j with opposite signs, keep c fixed | All decrease S |
| Step-drop + hazard compensation | Lower tail Y (i ≥ j) by ε, scale tail hazards by (1+δ); grid over j, ε, δ | All decrease S |
| SLSQP + strict-drop constraint | Maximize S s.t. Y_{j−1} − Y_j ≥ 1e-4 and cost-preserving or mean-preserving equality | Converges to baseline or below |
| Random coordinated restarts | 300 (k ≤ 9) / 200 (k = 10) samples: cost-preserving, strict-drop, mean-preserving | No improvement over baseline |
| NM polish of best candidate | Nelder-Mead from best non-baseline point at each K level | Returns to baseline |

**Below-K_D attack** (separate experiment, 25–60 NM restarts per cell from cost-preserving / random / strict-drop / pinch-pair starts):

| k | K = K_D − 1e-4 | K = K_D − 1e-3 | K = K_D − 1e-2 |
|---|---|---|---|
| 8 | survives (base = best) | survives | survives |
| 9 | survives | survives | survives |
| 10 | — | survives | survives |

In every cell the staircase baseline was the best score found. No perturbation — coordinated or otherwise — came within 1e-6 of beating it.

**Structural observation on cost-preserving moves:** changing a_1 alone (cost-preserving) keeps Y_1 = Y_2 exactly (the ratio (1−c_1)/(1−c_2) · P_2/P_1 is invariant). Creating a strict drop Y_1 > Y_2 requires decreasing a_2, which decreases S roughly linearly with the drop size (dS ≈ −0.65 × drop for k = 8). Strict drops are costly in every direction tested.

---

## 6. Next key obstruction to H4 (for Astra)

Numerical evidence now strongly supports H4 at k = 8, 9, 10 — the staircase is a strict local maximum of S at K_D with a jump discontinuity that penalizes every perturbation direction. The obstacles to *proving* H4 are:

1. **The adverse-tie jump discontinuity blocks smooth local analysis.** Since S is discontinuous at the diagonal, no gradient/Hessian argument can establish local optimality. A proof must work with one-sided limits (the RHS_l / RHS_r framework of Motion 3) or with the exact telescoping identity directly. This is not a technicality — the jump size (~0.03) is orders of magnitude larger than the benchmark uncertainty (~1e-12), so the kink *dominates* the local landscape.

2. **Candidate A's 55% plateau blocks the uniform-k_1 asymptotic argument.** |RHS_r/LHS| at j = 2 plateaus at ~55% (exact Fraction values 0.554, 0.551, 0.553 for k = 6, 7, 8; float 0.556, 0.560 for k = 9, 10) instead of decaying as O(1/k). The discrete correction term at the first drop does not vanish asymptotically, so Motion 3's bound cannot be closed by a naive large-k argument. A proof must either sharpen the bound at j = 2 or handle the non-vanishing term explicitly.

3. **Link 2 (global hazard localization) remains the central open problem.** The pinch-pair mechanism refutes single-crossing (Thm. 4(3)) strictly inside (K_D^(k), K_D^(k−1)) for all k = 3..7, but every tested failure sits well above K_D^(k) (≥ 11% of the gap for k = 3, 46–79% for k = 4..7), and at K = K_D^(k) exactly, zero failures were found across all waves. The mechanism appears to "turn off" precisely at the benchmark. Proving that it cannot activate *at* K_D^(k) — rather than merely near it — requires ruling out skewed/pinched hazards globally, which is exactly Link 2.

4. **The benchmark lower bound is local only.** Our δ_K ~ 1e-12 bound relies on the FD Hessian at one point. A global lower bound on τ_D^(k) (excluding distant better diagonal points) is still missing. Without it, even a numerical S > 1 finding near K_refined could not be certified as an H4 refutation.

**Recommended priority:** item 1 (kink-aware local rigidity) and item 3 (hazard localization at K_D) are the two load-bearing obstructions. Item 1 is attackable with the exact Fraction infrastructure already in `canonical_k.py` (ExactCanonicalEnv gives zero-width intervals on monotone segments); item 3 likely requires a new analytic idea beyond the current projection/variation toolkit.

---

## 7. Reproduction

```sh
cd unified-k/wave3/teamC_breaker
python3 c1_joint.py          # benchmark uncertainty + coordinated attack (~40s)
```

Requires: Python 3 with numpy + scipy, and `canonical_k.py` from `../../breaker/`.
All results are float64 numerical evidence. No exact Fraction certificates were produced in this reassessment.
