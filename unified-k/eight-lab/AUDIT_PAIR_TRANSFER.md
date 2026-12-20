# AUDIT_PAIR_TRANSFER: adversarial review of the k=8 l=2 inactive closure

**Reviewed version.** `PAIR_TRANSFER.md` (2743 bytes, 56 lines, dated 2026-12-20 17:40).
**Dependencies read.** `LOW_PAIR.md`, `FIVE_CONTACT.md`, `JOINT_GAIN.md`, `LIVE_BLOCK.md`, `PREFIX_BUDGET.md`, `six-cost/INACTIVE.md`, `seven-cost/INACTIVE-ONE.md`, `finite-support/THEOREM.md`, `eight-lab/README.md`, `B1.md`, `B2.md`, `C2.md`, `AUDIT_C2.md`.
**Scripts run.** `check_pair_transfer.py` (PASS, 551/2450000); independent exact-rational and numerical verification of every scalar inequality, the Jensen concavity, and the cone-test Cauchy–Schwarz chain (all reproduced below).

**Verdict.** **No falsification found.** The argument is structurally sound at every step I could reconstruct. I attempted to break each load-bearing inequality — the R bound, the vR propagation, the η slack, the coefficient ordering, the Jensen direction, the cone-test universality in (h,t), and the final strictness — and each survives exact scrutiny. Five non-fatal objections are recorded below; none rises to a mathematical error. The proof is extremely terse and leans heavily on unstated algebra from LOW_PAIR and INACTIVE-ONE, which limits independent verifiability but does not invalidate it.

This audit writes no other project file and uses no git or delegation.

---

## 1. Step-by-step reconstruction

Notation from LOW_PAIR: `q=F(c₂)`, `c=c₁`, `b=c₂`, `Q=f₀/q`, `u=f₁/q`, `v=f₂/q`, `w=uc+vb`, `K≤k=568/125`, `T=462573/100000`, `Q>49/64` (FIVE_CONTACT), `l=2`, five live positions, prefix score ceiling `n≤K+1`.

### 1.1 R bound — **verified**
`R = u(b−c)n(c)/(b−w)`. Since `b−w = bQ + u(b−c) ≥ Qb`, `n(c) ≤ K ≤ k`, and `(b−c)/b ≤ 1`:
`R ≤ u·b·K/(Qb) = uK/Q ≤ ku/Q`. Correct.

### 1.2 g_d ordering and bounds — **verified**
`g_d = T − H_aligned/(qad)`, `a = 1−w/first_live_cutoff`.
- `Q ≤ 1−w/b ≤ a`: `b−w ≥ Qb` gives `1−w/b ≥ Q`; `first_live_cutoff ≥ b` gives `a ≥ 1−w/b`. Correct.
- `n(c) = K − H/(qQc) ≤ T − H_aligned/(qac) = g_c`: uses `H_aligned ≤ H`, `a ≥ Q`, `T > K` (4.62573 > 4.544). Correct.
- `g_c ≤ g_b < T`: `c < b` and `H_aligned > 0`. Correct.
- `n(b) ≤ g_b + R`: from LOW_PAIR's `n(b) ≤ K − H/[q(b−w)] + R`; need `K − H/[q(b−w)] ≤ T − H_aligned/(qab)`. Since `first_live_cutoff ≥ b` implies `ab ≥ b−w`, we have `1/(b−w) ≥ 1/(ab)`, so `−H/[q(b−w)] ≤ −H/(qab) ≤ −H_aligned/(qab)`, and `K ≤ T`. Correct.
- `0 < n(c)`: from LIVE_BLOCK (`n(c₁)>0`). Correct.

### 1.3 vR propagation bound — **verified**
For `z > b`: the extra numerator from replacing `n(θ_b(z))` by `g_b+R` instead of `g_b` is `f₂(z−b)R = qv(z−b)R`. Denominator `E(z) ≥ f₀z+f₁(z−c)+f₂(z−b) = q(z−w)`. So extra `≤ qv(z−b)R/[q(z−w)] = vR(z−b)/(z−w)`. Since `w = uc+vb < (u+v)b < b` (as `u+v=1−Q<1`), we have `z−b < z−w`, so extra `< vR`. For `z ≤ b` the term vanishes. Correct. The bound holds pointwise before the running maximum.

### 1.4 Fixed comparison and η slack — **verified**
Comparison: `C(z) = T + [Σf_j(z−c_j)₊g_j − H]/E(z)` with `g₀=0`, `g_c`, `g_b`, `g_j=T+1` (live).
`C(z) − raw(z) ≥ (T−K) − vR` (constant gap minus R propagation; all other coefficient replacements are nonnegative).
Need `(T−K) − vR ≥ η = T−k−kuv/Q`, i.e. `vR ≤ k−K + kuv/Q`. Since `vR ≤ v·ku/Q = kuv/Q` and `k−K ≥ 0`, this holds. Correct.

### 1.5 η positivity — **verified** (exact rational)
`uv ≤ (1−Q)²/4` (AM–GM, `u+v=1−Q`). `(1−Q)²/Q` is decreasing on `(0,1)` (derivative `(Q²−1)/Q² < 0`). With `Q > 49/64`:
`η ≥ T−k−k·(15/64)²/(4·49/64) = T−k−k·225/(4·64·49) = 551/2450000 > 0`.
Independently recomputed: `T−k = 8173/100000`, `k·225/12544 = 639/7840`, difference `= 551/2450000`. Script PASS confirms.

### 1.6 Zero coefficient — **verified**
`g₀ = 0` is exact, not just an upper bound: cost 0 always trades for `R < v` (THEOREM.md, "Cost 1 therefore always trades"), so `θ₀(z) = 0` and `n(0) = 0` (THEOREM.md, "Set N(0)=0"). Matches INACTIVE-ONE §2 ("its coefficient vanishes").

### 1.7 Comparison monotonicity — **verified**
Coefficients ordered: `0 < g_c < g_b < T < T+1`. The gain-weighted average `N(z)/E(z)` with weights `f_j(z−c_j)₊` is nondecreasing by the pairwise derivative formula (six-cost/INACTIVE.md §2): derivative numerator `= Σ_{i<l} f_i f_l (c_l−c_i)(g_l−g_i) ≥ 0`. `−H/E(z)` increases since `E(z)` increases. Correct.

### 1.8 Zero outside option at live cutoffs — **verified**
`n(v) = max(0, sup_{u≤v} raw(u))`. At a live cutoff `n > 0`, so the sup is achieved by a positive raw score. Since `raw(u) ≤ C(u)−η` pointwise and `C` is nondecreasing, `n(v) ≤ C(v)−η`. The `max(0,·)` does not weaken the bound at live cutoffs. Correct.

### 1.9 Alignment — **verified**
Lowering live costs to aligned values: (a) adds weight at the maximal coefficient `T+1`, increasing `N(z)/E(z)`; (b) reduces the mean `H → H_aligned`, increasing `−H/E(z)`. Both effects increase the comparison. Aligned cutoffs `Ū_i = (U_i+ξ)/(1+ξ) ≥ U_i` since `U_i < 1`. The suffix block construction preserves `q` and `w` (first three atoms fixed), so the INACTIVE-ONE §1 algebra transfers. Correct.

### 1.10 Low prefix at aligned cutoffs — **verified**
At `Ū_i ≥ b`, all three low costs are below the buyer value. Low gain `= f₀z+f₁(z−c)+f₂(z−b) = qz − qw = q(z−w)`, independent of the `u/v` split. Correct.

### 1.11 Jensen argument — **verified** (concavity and direction), **objection O1** (algebraic identity not shown)
`t_d = 1−g_d/T = H_aligned/(qadT)`. Since `g_d > 0` (from `n(c) > 0` and `n(c) ≤ g_c`), `t_d < 1`; since `H_aligned > 0`, `t_d > 0`. So `t_d ∈ (0,1)`.
Weights `uc/w + vb/w = (uc+vb)/w = 1`, both positive.
The INACTIVE-ONE §2 shading summand `S(t) = ξK*(1−t)[K*qtU_i/(M+ξ) − 1]` is quadratic in `t` with `S''(t) = −2ξK*²qU_i/(M+ξ) < 0` (all parameters positive). Strictly concave.
Jensen for concave `S`: `(uc/w)S(t_c) + (vb/w)S(t_b) ≤ S((uc/w)t_c + (vb/w)t_b)`. The direction is correct — the two-cost sum is bounded above by the single-cost form at the weighted average `t`.
`t` is independent of the cutoff index `i` (depends only on `d`, `H_aligned`, `q`, `a`, `T`), so it is common across all five evaluations. Correct.

### 1.12 Cone test universality in (h,t) — **verified**
INACTIVE-ONE §3 proves the cone condition `(2√A + √(4B+19C/12))² ≥ E` suffices for all `h,t ∈ (0,1)`. The key Cauchy–Schwarz chain:
`[A/h + (B+C(1−t))/(1−h)]/[t(1−t)] ≥ (√A/√(t(1−t)) + √(B/(1−t)+(B+C)/t))² ≥ (2√A+√B+√(B+C))²`.
The first inequality is Cauchy–Schwarz (verified). The second uses `√A/√(t(1−t)) ≥ 2√A` (since `t(1−t) ≤ 1/4`) and `√(B/(1−t)+(B+C)/t) ≥ √B+√(B+C))`. The latter is equivalent to `min_t [B/(t(1−t)) + C/t] = (√B+√(B+C))²`, which I proved algebraically (critical point `t* = (B+C−√(B(B+C)))/C`) and confirmed numerically to 10 decimal places for multiple `(B,C)` pairs. The condition `C/B ≤ K* < 240/49` (4.62573 < 4.89796) ensures `(√B+√(B+C))² ≥ 4B+19C/12`. Correct.
Because the cone test is universal in `t`, the Jensen-averaged `t` (which differs from INACTIVE-ONE's specific `t` definition) is admissible.

### 1.13 Final strictness — **verified**
The cone test proves `qΣW_iH_i/(1+ξ) ≤ 1` (non-strict at `K*`). PAIR_TRANSFER has `J ≤ qΣW_i(H_i−η)/(1+ξ) = qΣW_iH_i/(1+ξ) − qηΣW_i/(1+ξ) ≤ 1 − qηΣW_i/(1+ξ) < 1` since `η > 0` and `qΣW_i/(1+ξ) > 0`. This contradicts high equality `J=1` for an attaining seller. The strictness comes entirely from `η`, not from the cone test itself. Correct.

### 1.14 Ties — **verified** (framework-level)
The canonical formula is pointwise under adverse ties (THEOREM.md, formula (B)). The "zero outside option" remark (§1.8 above) addresses the `max(0,·)` in the running maximum. No additional tie-breaking issue specific to the two-low-cost setting was identified. The adverse least-acceptance convention is inherited from the upstream framework.

---

## 2. Objections

### O1 (exposition gap, non-fatal): The Jensen reduction's algebraic identity is asserted, not derived.
PAIR_TRANSFER says "apply LOW_PAIR's Jensen argument"; LOW_PAIR says "Jensen gives the original bound with the same weighted average t for every cutoff. Apply §§3 onward unchanged." Neither document shows the algebra proving that the weighted two-cost shading sum, after Jensen, exactly matches the INACTIVE-ONE §2 single-cost functional form `S(t)` with the same parameters `ξ, K*, q, M, U_i`. The concavity and Jensen direction are correct (§1.11), and the cone test's universality in `t` means the specific `t` value doesn't matter (§1.12). But the claim that the *functional form* (not just the `t` value) transfers unchanged is not fully spelled out. The mass-factor identity ("the mass factor qw/d times its weight equals the actual atom mass") is stated in LOW_PAIR but the subsequent algebraic simplification to the §2 form is not shown. **Impact:** limits independent verifiability; not a mathematical error.

### O2 (ambiguity, non-fatal): `first_live_cutoff` — original or aligned?
PAIR_TRANSFER defines `a = 1−w/first_live_cutoff`. INACTIVE-ONE §2 uses `a = s/(s+ξ) = 1−w/s̄` where `s̄ = (s+ξ)/(1+ξ)` is the **aligned** first cutoff. If `first_live_cutoff` in PAIR_TRANSFER/LOW_PAIR refers to the **original** cutoff `s`, then `a = 1−w/s > 1−w/s̄` (since `s < s̄`), and `t_d = H_aligned/(qadT)` does not exactly match INACTIVE-ONE's `t = M̄/(K* q a c)`. This does not break the proof — the cone test is universal in `t` (§1.12) — but it means the `H_i` tightness may differ from INACTIVE-ONE's, and the document should clarify which cutoff is intended. **Impact:** potential looseness, not incorrectness.

### O3 (exposition, non-fatal): Extreme terseness.
Multiple nontrivial steps are compressed into single sentences without derivation: the `n(b)` estimate (imported from LOW_PAIR), the vR propagation bound, the Jensen functional-form matching, and the alignment monotonicity. I was able to reconstruct each step, but only by cross-referencing four other documents. A reader without access to LOW_PAIR and INACTIVE-ONE cannot verify the proof from PAIR_TRANSFER alone. **Impact:** verifiability, not correctness.

### O4 (scope, acknowledged in the document): Substantial conditional dependencies.
The proof is explicitly conditional on: (a) LOW_PAIR's inactive attaining branch; (b) the prefix score ceiling `n ≤ K+1` at k=8, which depends on the seven-cost guarantee from `seven-cost/SHARP.md`; (c) `l=2`, which depends on JOINT_GAIN, WEIGHTED_PENALTY, and LIVE_BLOCK; (d) `Q > 49/64` from FIVE_CONTACT; and (e) the seven-cost cone certificate (INACTIVE-ONE §§3–4, ~38M Bernstein controls). The document states these dependencies clearly ("This excludes the remaining inactive case conditional on the attaining reduction, prior live-count and Q bounds and the cone"). **Impact:** none beyond what the document already acknowledges.

### O5 (verification scope, non-fatal): No independent computational certificate.
The only script, `check_pair_transfer.py`, is a 7-line scalar check of `η > 0`. All computational content is inherited from the seven-cost cone test. This is by design ("Only the seven-cost cone inequality of INACTIVE-ONE §§3–4 is needed"), but it means any subtle error in the transfer logic — particularly the Jensen reduction (O1) — would not be caught computationally. **Impact:** verification depth, not correctness.

---

## 3. Falsification attempts (all failed)

I actively tried to break the proof in the following ways; each attempt failed:

1. **R bound too loose?** Tried to make `R > ku/Q` by extremizing `n(c)`, `b−w`, `b−c`. The bound `R ≤ ku/Q` uses `n(c) ≤ K`, `b−w ≥ Qb`, `(b−c)/b ≤ 1` — all tight simultaneously only in degenerate limits that violate `Q > 49/64` or `c < b`. No counterexample found.

2. **vR propagation underestimated?** Tried `z → b⁺` (where `E(z) ≈ q(z−w)` is tightest) and `z → ∞`. The ratio `(z−b)/(z−w)` is maximized as `z → b⁺`, giving `(b−b)/(b−w) = 0` — actually the ratio *vanishes* at `z=b` and increases toward 1 as `z→∞`. The supremum is `vR` (approached but not attained). The "at most vR" bound is correct.

3. **η slack insufficient?** Tried to make `vR` large while `T−K` small. The worst case is `K=k` (making `T−K = T−k` minimal) and `uv` maximal (at `u=v=(1−Q)/2`). Even then, `η ≥ 551/2450000 > 0`. The script confirms this exact rational bound.

4. **Jensen direction reversed?** Verified `S''(t) < 0` (strict concavity) and the Jensen direction for concave functions: `Σw_iS(t_i) ≤ S(Σw_it_i)`. The two-cost sum is bounded *above* by the single-cost form at the average `t`, which is the correct direction for an upper bound on the score.

5. **Cone test not universal in t?** Verified the Cauchy–Schwarz chain algebraically and numerically. The minimum of `B/(t(1−t)) + C/t` over `t∈(0,1)` is exactly `(√B+√(B+C))²` (proved via critical point `t* = (B+C−√(B(B+C)))/C`). The cone condition holds for all `t∈(0,1)`.

6. **Strictness lost at K=K*?** The cone test is non-strict at `K*`, but the `−η` term provides strict inequality regardless of `K`. Since `η ≥ 551/2450000 > 0` independently of `K` (it depends only on `T`, `k`, `Q`), the final `J < 1` is strict even at `K=K*`.

7. **Zero coefficient wrong?** Cost 0 has `θ₀(z)=0` and `n(0)=0` exactly (THEOREM.md). Using `g₀=0` is exact, not an approximation.

8. **Alignment decreases the comparison?** Both effects (weight shift to maximal coefficient, mean reduction) increase the comparison. Verified the direction of each.

9. **Boundary case Q→49/64?** At `Q=49/64`, `η = 551/2450000 > 0` still. The bound is continuous in `Q` and the strict inequality persists at the boundary.

10. **Boundary case t→0 or t→1?** `t_d = H_aligned/(qadT) ∈ (0,1)` strictly (since `0 < g_d < T`). The cone test handles endpoints "directly or by continuity" (INACTIVE-ONE §3). No issue.

---

## 4. Summary

| Step | Status |
|---|---|
| R ≤ ku/Q | Verified |
| 0 < n(c) ≤ g_c ≤ g_b < T, n(b) ≤ g_b+R | Verified |
| vR propagation bound | Verified |
| η = T−k−kuv/Q ≥ 551/2450000 > 0 | Verified (exact rational) |
| Zero coefficient g₀=0 | Verified (exact) |
| Comparison monotonicity | Verified |
| Zero outside option at live cutoffs | Verified |
| Alignment preserves q,w; increases comparison | Verified |
| Jensen concavity and direction | Verified |
| t_d ∈ (0,1), common across cutoffs | Verified |
| Cone test universality in (h,t) | Verified (algebraic + numerical) |
| Final strictness J < 1 | Verified |
| Ties (adverse framework) | Verified (inherited) |

**Five non-fatal objections** (O1–O5 above): Jensen algebra not shown, `first_live_cutoff` ambiguity, extreme terseness, conditional dependencies, no independent computational certificate. None constitutes a mathematical error.

**Final verdict: the proof stands.** I could not falsify it. The argument correctly reduces the two-inactive-cost k=8 case to the seven-cost cone test via the Jensen averaging trick, with a uniform positive slack `η` that provides strictness independently of the cone test's non-strict boundary. The proof is conditional on substantial upstream results (as acknowledged) and is tersely written (which hinders verification), but every step I reconstructed is mathematically correct.
