# INACTIVE_MASS.md independent audit

Target: [INACTIVE_MASS.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/INACTIVE_MASS.md)  
Target SHA-256: `4992624925630526b2cda36873dbd0b6d87b510c0a6076846f002916aead23cb`  
Script: [verify_inactive_mass.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_inactive_mass.py)  
Script SHA-256: `e4160392a678b2dc662db28a7501ba57ef5ef534f8c2c916ab0bd0fcbd54a39a`

Checked against: [LIVE_BLOCK.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/LIVE_BLOCK.md), [INACTIVE_TRANSFER.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/INACTIVE_TRANSFER.md), [TERMINAL_GLOBAL.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/TERMINAL_GLOBAL.md), [EXPOSURE.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/EXPOSURE.md), [finite-support/THEOREM.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/finite-support/THEOREM.md) (B)–(F), [continuous/ADJACENT.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/continuous/ADJACENT.md) §2, [LIVE_REVIEW.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/LIVE_REVIEW.md), [INACTIVE_GAP.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/INACTIVE_GAP.md) (downstream consumer).

## Verdict

**Sound, with five minor objections (wording, endpoint convention, one imprecise monotonicity citation). No sign error, reversed inequality, or unsound rejection found.** Every displayed inequality was re-derived from THEOREM.md (C)/(F) and TERMINAL_GLOBAL's unfolding convention. The hole treatment (the r/P argument) was verified analytically and empirically with exact rational arithmetic on random sellers, including 3046 genuine hole cases. The script's interval arithmetic was checked direction-by-direction analytically and by 20,000 random box/interior-point bracketing samples (0 violations). Exact replay reproduces `PASS 22519`.

## 1. Setup and the first display

- Notation: h = M/(qK) = d/(QK) with d = M/F, Q = q/F is consistent: d/(QK) = (M/F)/((q/F)K) = M/(qK). ✓
- l > 0 implies n(θ₁(1)) = 0 (cutoffs nondecreasing in rank, n nondecreasing, n(θ_l(1)) = 0), so INACTIVE_TRANSFER applies: h < c₁ and every positive selected value exceeds h. ✓
- E(h)/F = Qh: at v = h < c₁ all positive-cost gains (v−c_i)₊ vanish, so E(h) = f₀h = qh. ✓
- Slope bound: dE/dv = Σ_{c_i<v} f_i ≤ 1, so E/F has slopes ≤ 1/F = C, giving L_v − Qh ≤ C(v−h) for v > h. ✓
- "C/K = Σ w(L_v−Qh)": LIVE_BLOCK's exact sum C = KΣwL_v − dH was re-derived from the frozen equation E(v)(n_v−K) = −M + Σ_{i≥1} G_vi n_child (THEOREM (C); the child sum excludes rank 0, which is never missed) with weights w_child = w_parent·G_edge/E(child); summing over nonroots leaves Σ_first w_iL_in_i = Σ z_i n_i = C (high equality, ADJACENT §2). Subtracting Qh·H = (d/K)H gives C/K. ✓
- Edge cancellation Σ_nonroot wv ≤ z/Q was re-derived: L_v = Qv + Σ_{i≥1} g_vi in F-normalization; multiplying by w and cancelling retained edges (w_v g_vu = w_u L_u) leaves QΣwv = Σ_first w_iL_i − (discarded gains) ≤ Σ z_i = z. "Discarded gains only reducing the left side" is exactly right. ✓
- Hence C/K ≤ C(z/Q − hH), and multiplying by QK/C (using QKh = d) gives dH ≤ Kz − Q. ✓

## 2. Source bound and inequality (1)

The q-variation source was re-derived from the frozen equation: with q′ = 1, f₁′ = −1 (costs, selected values fixed), E′(v) = v − (v−c₁)₊ = min(v,c), M′ = −c₁, G′_{v1} = −(v−c₁)₊, G′_{vj} = 0 (j ≥ 2), giving source = c + (K−n_v)min(c,v) − (v−c)₊n₁(v) — exactly INACTIVE_TRANSFER's formula. ✓

Supporting facts re-derived: for selected v ≤ c₁ the child sum vanishes and E(v) = qv, so K−n_v = d/v (q-normalized d = M/q); the rank-1 child is selected at ≤ T₁(v) ≤ c₁, so n₁(v) ≤ K−d/c = K(1−h/c); n_v ≤ K+1 always. ✓

The sharper bound source ≥ h(K+1−n_v) − K(1−h/c)(v−h) checks in both cases:
- h < v ≤ c: source = c+d, and LHS−RHS = (c−h) + Kh(1−h/v) + K(1−h/c)(v−h) > 0.
- v > c: source = c(K+1−n_v) − (v−c)n₁(v) ≥ h(K+1−n_v) − K(1−h/c)(v−c) ≥ h(K+1−n_v) − K(1−h/c)(v−h), using c > h, K+1−n_v ≥ 0, n₁ ≤ K(1−h/c), v−c ≤ v−h. ✓

Summing with INACTIVE_TRANSFER's identity (2) — re-derived: the scaling variation gives local source 1−q−q(K−n_v) at nonroots (using (K−n_v)E + ΣG n_child = M), root source 1, stationarity yields Σw(K+1−n_v) = (1+H)/q — plus the zero root source for the q-variation (the root term is −(1−c₁)n(θ₁(1)) = 0 since l > 0), nonnegative leaf motion, radial stationarity ≤ 0, and edge cancellation gives, after multiplying by qC (using qC/Q = 1 and qCh = Qh·CF = d/K):

    hC(1+H) ≤ (1−h/c)(Kz−dH).                                    (1) ✓

## 3. First-level bound and hole treatment

- θ_i(1) < c_i: THEOREM.md states I_i(v) ⊆ [0,d_i). ✓
- θ_i(1) ≥ c_l for live i > l: c_l is a high contact (LIVE_BLOCK), so at reserve c_l the adverse-optimal bid is exactly c_l < c_i, i.e. c_l ∈ I_i(1). This precondition is load-bearing: it forces the winning missed bid's price P ≥ c_l, hence r ≥ l, which the μ/z_j decomposition of E(P) requires. ✓
- The identity E(P)/F = 1−μ+Σ_{l<j≤r} z_j − F_r(1−P)/F is exact algebra (uses F = F_l; verified symbolically and on 52,000+ random instances, zero mismatches). ✓
- The winning missed bid at the cutoff has price P ≥ θ_i(1), acceptance F_r with r < i, and profit (1−P)F_r ≥ F_i(1−c_i) = F·y_i (it must match the feasible bid c_i). Hence E(θ_i(1))/F ≤ E(P)/F ≤ 1−μ+p_i−y_i, and v_i ≤ θ_i(1) with E nondecreasing gives L_{v_i} ≤ 1−μ+p_i−y_i. ✓
- Hole case confirmed real and handled: in 3046 of 29,797 random precondition cases some cost c_j with l < j < i lies strictly above the cutoff θ_i(1); there the naive signed expansion Σ_{j<i}(f_j/F)(θ−c_j) strictly underestimates E(θ) (exactly the failure the doc warns about), while the r/P bound still held in 29,797/29,797 cases. The corollary F_{i−1}(1−θ_i(1)) ≥ F·y_i also held 29,797/29,797. ✓

## 4. Cauchy chain, D*, inequality (2)

- Σs_i = C (high equality over live ranks; inactive ranks contribute n = 0), s_i ≤ Lz_i (n ≤ K+1 ≤ L), Σa_i ≤ t = log C (LIVE_BLOCK's C ≥ exp(a)). ✓
- Σs_i/y_i = Σ a_i n_i ≤ Lt, so Cauchy gives Σs_i y_i ≥ C²/(Lt). ✓
- z−p_i = Σ_{j≥i} z_j ≥ Σ_{j≥i} s_j/L, and Σ_{i≤j} s_i s_j = (C²+Σs_i²)/2 ≥ C²/2, giving Σs_i(z−p_i) ≥ C²/(2L). ✓
- Σs_i L_{v_i} ≤ (1−μ)C + Σs_i p_i − Σs_i y_i ≤ C(1−μ+z−C/(2L)−C/(Lt)) = C·D*; D* > 0 is necessary (else the positive left side is ≤ 0). ✓
- Σ_first w n_v = Σ s_i/L_{v_i} (w_i = z_i/L_{v_i}, n(v_i) = n(θ_i(1)) since v_i maximizes on (0,θ_i(1)]) ≥ C²/(C·D*) = C/D* by Cauchy. ✓
- (2): the radial identity gives (C/Q)(1+H) = Σw(K+1−n_v) ≤ (K+1)H − Σ_first wn_v ≤ (L−C/Q)H − C/Q, so H ≥ (C/Q+C/D*)/(L−C/Q), using K+1 ≤ L and L−C/Q > 0 (C/Q = 1/q < L by INACTIVE_TRANSFER's q(K+1) > 1, re-derived from (2) and H > 0). ✓

## 5. Exact exclusion logic

- The two conclusions (q > 1/3, Q > 9/20) are proved by contradiction. If either fails: Q ≤ 9/20 directly, or q ≤ 1/3 gives Q = qC ≤ C/3; with Q ≤ 1 always, Q ≤ min(1, max(9/20, C/3)). ✓
- All necessary conditions fed to the script (C < LQ, C ≤ Lz, h < c, D* > 0, dH ≤ Kz−Q, (1), (2)) were derived unconditionally for l > 0 — none uses the conclusions — so the contradiction is valid. ✓
- Domain: C/Q = 1/q < L and Q ≤ 1 give C < L = 111/20, so t = log C < log(111/20) ≈ 1.714 < 2; t > 0 since F = F_l < 1. The script's rectangle [0,2]×[0,1] covers this (c₁ ∈ (0,1) since c₁ ≤ c_l < 1). ✓

## 6. Script audit (verify_inactive_mass.py)

- `bounds(x)`: degree-12 partial sum ≤ exp(x) for x ≥ 0 (all terms positive); tail ≤ x¹³/(12!(13−x)) via 13!/(13+j)! ≤ 13^{−j} (geometric), valid for x < 13. Verified numerically against math.exp on a 2001-point grid over [0,2]: lo ≤ exp ≤ hi everywhere. ✓
- Pointwise bounds: z ≤ t(1−c) (z ≤ (1−c_l)a ≤ (1−c₁)t, a ≤ log C); μ ≥ (1−Q)c (inactive costs ≥ c₁); d ≥ exp(t)−1−t+tc+(1−Q)c. Box minima: exp(t)−1−t+tc is increasing in t (∂/∂t = exp(t)−1+c ≥ 0) and in c (∂/∂c = t ≥ 0), so evaluating at (t_lo, c_lo) is correct; the (1−Q)c term is minimized at Q_hi, c_lo. ✓
- Every interval direction in `reject` was checked analytically (C_lo, Q_hi, z_hi, μ_lo, d_lo, h_lo = d_lo/(K_hi·Q_hi), D_hi, H_lo all bracket in the sound direction; K → 91/20 only ever widens a right side or shrinks h) and empirically: 20,000 random box/interior-point pairs, 0 bracketing violations for C, Q, z, μ, d, h, D, H. ✓
- Rejections map to strict violations of necessary conditions: C_lo ≥ L·Q_hi violates C < LQ; C_lo > L·z_hi violates C ≤ Lz; h_lo ≥ c_hi violates h < c; D_hi ≤ 0 violates D* > 0; d_lo·H_lo > K_hi·z_hi−Q_hi violates dH ≤ Kz−Q; h_lo·C_lo(1+H_lo) > (1−h_lo/c_hi)(K_hi·z_hi−d_lo·H_lo) violates (1) — the last chain needs the pointwise factors nonnegative, which holds at any valid point (h < c; Kz−dH ≥ 0 else (1) fails since its left side is positive), and the script's own factors are positive after the earlier tests (h_lo < c_hi; K_hi·z_hi−d_lo·H_lo ≥ Q_hi ≥ 9/20 after the dH test passes) — exactly as the doc states. ✓
- No division by zero: Q_hi ≥ 9/20; D_hi > 0 and C_lo < L·Q_hi are tested before H is formed. ✓
- Subdivision is exact rational bisection of [0,2]×[0,1] along the wider side; a surviving box under width 10⁻⁵ raises ValueError (the doc's abort); the run completed without abort, so the whole rectangle is covered by rejected boxes. ✓
- The Q_hi bound is the only input conditioned on the failed-conclusion assumption, and every use of Q_hi is as an upper bound — consistent with the proof-by-contradiction structure. ✓

## 7. Exact replay and numerical spot-checks

- `python3 -B verify_inactive_mass.py` → `PASS 22519` in 1.2 s, matching the doc exactly. ✓
- Exact-rational spot-checks on random sellers (4,000 + 3,000 sellers, m = 3..7, cutoffs computed exactly from all critical reserves): bound L_{v_i} ≤ 1−μ+p_i−y_i held 29,797/29,797 (including 3,046 hole cases); the E(P) identity was exact in 52,084/52,084 evaluations; E(θ) ≤ E(P), P ≥ θ, and F_r(1−P) ≥ F_i(1−c_i) held 22,304/22,304 with the winning bid evaluated at the cutoff; rank i was missed at R = θ_i(1) itself in 22,304/22,304 cases under the adverse rule. ✓

## Summary of objections

1. **"A bid missing i must match at least F y_i" is loosely worded.** Literally, an arbitrary missing bid need not match F·y_i; the intended subject is the adverse-optimal (winning) bid at the cutoff, which misses i under adverse ties and must match the feasible bid c_i. The next sentence derives the corollary F_{i−1}(1−θ_i(1)) ≥ F·y_i, but the E(P) chain actually uses the winning bid's own profit (1−P)F_r ≥ F·y_i. Both follow from the same optimality; the writeup merges two uses into one sentence.
2. **Endpoint convention unstated.** E(θ_i(1)) ≤ E(P) uses the winning missed bid at reserve exactly θ_i(1); THEOREM.md allows I_i to be open at the top ([0,T) ⊆ I_i ⊆ [0,T]). Under the adverse rule the endpoint lay in I_i in all 22,304 random tests, but the doc does not argue it. Repair without any convention: for R ∈ [c_l, θ_i(1)) ∩ I_i the chain gives E(R)/F ≤ 1−μ+p_i−y_i directly (only P(R) ≥ R is needed), and R ↑ θ_i(1) with E continuous yields the bound at the cutoff; v_i ≤ θ_i(1) finishes. The conclusion is robust; only the intermediate phrasing needs the convention.
3. **Imprecise monotonicity citation.** The doc says "using monotonicity of exp(t)−1−t", but the function whose box minimum is taken at (t_lo, c_lo) is exp(t)−1−t+tc = exp(t)−1−t(1−c), increasing in t (∂/∂t = exp(t)−1+c ≥ 0) and in c (∂/∂c = t ≥ 0). The script is correct; the cited function alone says nothing about c.
4. **Positivity of L−C/Q not noted at (2).** Inequality (2) divides by L−C/Q, which is positive only because C/Q = 1/q < L (INACTIVE_TRANSFER's q(K+1) > 1); this is mentioned only later, in the exclusion section.
5. **Transitive dependencies.** INACTIVE_TRANSFER.md has no review file of its own; INACTIVE_MASS inherits its unreviewed variation-feasibility arguments (one-sided stationarity for the q-variation, both-signs equality for the scaling variation, zero root source, nonnegative leaf motion) and LIVE_BLOCK's l = l′ block identification (LIVE_REVIEW objections 1–4 apply transitively, including the uncited zero-threshold property of the envelope). This audit re-derived the source formula, identity (2), K−n_v = d/v, n₁ ≤ K−d/c, the edge cancellation, and the exact sum from THEOREM.md (C)/(F) — all check out — but did not re-prove the variation-feasibility steps.

## Reservations

- External dependencies (THEOREM.md (B)–(F), ADJACENT §2's high equality, TERMINAL_GLOBAL's frozen-certificate framework, LIVE_BLOCK's setting facts, INACTIVE_TRANSFER's variation arguments) were checked for consistency and re-derived where feasible, not re-proved from scratch.
- The empirical spot-checks validate the algebra and bid comparisons on arbitrary sellers, not the attaining-seller hypotheses themselves; they are auxiliary evidence, not a proof.
- Downstream: [INACTIVE_GAP.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/INACTIVE_GAP.md) consumes q > 1/3, (1) and (2); its use is consistent with this audit (its "t < log 3 by q > 1/3" follows from C/Q = 1/q < 3 and Q ≤ 1).
- This review covers SHA-256 `49926249…ad23cb` (doc) and `e4160392…54a39a` (script). Any subsequent edit requires re-review.
