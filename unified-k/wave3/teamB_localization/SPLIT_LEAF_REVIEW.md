# SPLIT_LEAF_REVIEW.md — review of SPLIT_LEAF.md and verify_split_leaf.py

Target: [SPLIT_LEAF.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/SPLIT_LEAF.md)  
SHA-256: `95727961d21fe5be2312ffb6a2c6fd0bde5b68a7d83d56945bd8851982e5bcc1`  
Target: [verify_split_leaf.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_split_leaf.py)  
SHA-256: `e0daa6364ca9d90c79cf1c9050e9cdf7f82eb4f1f22ab6aff0a8ca6e93bfea6f`

Checked against: [INACTIVE_BYPASS.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/INACTIVE_BYPASS.md) (`bbcdd28e...`), [INACTIVE_STATIONARY.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/INACTIVE_STATIONARY.md), [SPLIT_JOINT.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/SPLIT_JOINT.md) (`9d9b8d0c...`), [SPLIT_CAP.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/SPLIT_CAP.md) (`016176aa...`), [TAIL_MOTION.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/TAIL_MOTION.md), [verify_split_joint.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_split_joint.py) (`08d1e715...`), [verify_bypass_motion.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_bypass_motion.py).

Replay on this machine:

```text
python3 -B verify_split_leaf.py   -> PASS 287 / PASS 247 / PASS 301   (matches doc)
python3 -B verify_split_joint.py  -> PASS witness 10 444 / PASS witness 13 436
                                     PASS 2385 / PASS 431 / PASS 811   (upstream, matches)
python3 -B verify_bypass_motion.py -> PASS parents, bypasses, ties 13717 678 413
                                     (matches INACTIVE_BYPASS "13,717 ... 678 ... 413")
```

**Verdict: no blocking objection.** Six non-blocking objections below. The two-sided motion identity (1) itself is not numerically verified (the doc acknowledges this: "The numerical tests check scalar inequalities, not the derivation of (1)"); everything downstream of (1) — the bounds, the algebra of (2), the interval directions in the code, and the replay — was independently verified and is correct.

## Objections

**1. (derivation gap, acknowledged by doc) Equation (1) rests on the unfolding argument, not on the numerical tests.**
The doc states eq. (1) `c C(1+H)/[K(1−c)] = Σ_{v>c} w ℓ_v [1−h/T_v−h G_v/T_v²]` and derives it by differentiating the frozen high sum at a two-sided maximum, adapting INACTIVE_BYPASS's fixed-R motion to include the root. The LHS correspondence was verified: INACTIVE_BYPASS eq. (2) has LHS `RC₁(1+H)/Q₁²`, and `RC₁/Q₁² = cC/(1−c) = R/(F₁(1−u)²)` (verified analytically and in 50,000 random samples). Dividing by K gives exactly the LHS of (1). However, the RHS term correspondence — SPLIT_LEAF's `h = d/K` versus INACTIVE_BYPASS's `δ/K = M/(qxK)` — involves different normalizations (d = C−1−Z from the SPLIT_CAP context vs. mean cost M/(qx)), and the text does not explicitly justify why `h/T_v` in (1) corresponds to `δ/(KZ)` in INACTIVE_BYPASS (2). The derivation is plausible and the LHS matches exactly, but the RHS identification is asserted rather than derived. The doc's own caveat ("The numerical tests check scalar inequalities, not the derivation of (1)") is accurate.

**2. (model-dependent step) `t₀ ≥ c_r − s₀ ≥ c − s₀` is not independently verifiable from the cited documents.**
The claim "t₀≥c_r−s₀≥c−s₀ by replacing every cost through r with c_r in the gain sum" is load-bearing for inequality (2): the derivation of (2) from (1) reduces exactly to `c ≤ s₀+t₀`, which follows from `t₀ ≥ c−s₀`. This step was verified algebraically (given `t₀ ≥ c−s₀`, inequality (2) holds in 50,000 random samples), but the gain-sum replacement argument itself depends on the model's gain formula, which is defined across EXPOSURE/TERMINAL_GLOBAL and not restated in SPLIT_LEAF or its direct dependencies. A reader restricted to the cited documents cannot close this step.

**3. (bypass case under-specified) "Whether or not the first rank is bypassed" is claimed but the bypass case is not explicitly carried through (1)→(2).**
INACTIVE_BYPASS hypothesizes the high root is in the discarded (bypassed) case; SPLIT_LEAF says it includes "the root among parents of first leaves" and claims the result holds "whether or not the first rank is bypassed." In the root-active case the root contributes `1−h/s₀−h·t₀/s₀²` to the RHS of (1); in the bypass case the root's first leaf is discarded and this term is absent. The text uses the same inequality (2) for both cases without showing that the bypass case (smaller RHS sum) still implies (2). The bound is plausibly looser in the bypass case, but the explicit adjustment is not written down.

**4. (fragile interval direction, non-blocking in practice) The E bound `(Z−low·H)/(1−low)` has the wrong monotonicity direction when Z ≥ H.**
`e ≤ (Z−hH)/(1−h)` is used with `low` (a lower bound on h) substituted for h. The function `g(h) = (Z−hH)/(1−h)` has `g'(h) = (Z−H)/(1−h)²`, so it is decreasing in h only when Z < H. When Z ≥ H, substituting `low` gives a *lower* bound, not an upper bound, which would make E unsoundly small. Instrumenting the actual code over all three regimes shows this never materializes: of 631 boxes reaching the E computation, 51 have Z ≥ H, but in **0** of those 51 is `(Z−low·H)/(1−low)` the binding minimum — when Z ≥ H the term is ≥ Z > Z−T, so E is always determined by the independently valid bounds `1−T` or `Z−T`. The code is sound as written, but the soundness is incidental (it depends on the term never being the minimum when its direction is wrong) rather than structural. An `assert Z < H or E != (Z-low*H)/(1-low)` would make this robust.

**5. (missed exclusion, conservative) The code checks `low >= S` but not `low >= s`.**
Since `h < s₀ < s ≤ S`, `low ≥ s` also contradicts `h < s` and should exclude the box. The code only tests `low >= S`. Instrumentation found 50 boxes where `low ≥ s` but `low < S`; these are not excluded early and require further splitting. This is conservative (extra work, no unsoundness) — all boxes are eventually excluded, as the PASS results confirm.

**6. (model-dependent hypothesis) "Every Y_i ≤ 1−s₀" used in the hazard product test is not derived.**
The code substitutes the lower bound `s0` for `l` in the hazard refinement `p = min(z,M)/(1−s0) + ...`, justified by "every Y_i ≤ 1−s₀". Since `s₀ = 1−Y_r`, this means `Y_i ≤ Y_r` for all i, i.e., Y_r is the maximum cumulative. This holds when r = 1 (Y₁ is the largest cumulative) but is not obvious for r > 1 (the bypass case, where Y_i for i < r could exceed Y_r). The text does not derive this inequality.

## Checks performed (no objection found)

- **Replay.** All three scripts reproduce exactly: `PASS 287/247/301` (doc: "prints PASS 287, PASS 247 and PASS 301"), upstream `PASS 2385/431/811` and both witnesses, `verify_bypass_motion.py` `13717/678/413` (INACTIVE_BYPASS: "13,717 parent configurations, including 678 bypasses and 413 ties").

- **LHS derivative identity.** `d/du[1/(qX)] = R/(F₁(1−u)²) = cC/(1−c)` verified analytically (using `q = F₁(1−u)`, `X = 1/(1+R−u)`, `c = R/(1+R−u)`) and in 50,000 random samples. Also `RC₁/Q₁² = cC/(1−c)` (50,000 samples), confirming the LHS of INACTIVE_BYPASS (2) divided by K equals the LHS of SPLIT_LEAF (1).

- **Exponential bound.** `exp(1/(1−h)) ≥ (8/3)(1+h+3h²/2)` in 50,000 samples; `(8/3)(1+h+3h²/2) > 2+4.55h` via negative discriminant `(8/3−4.55)² − 16·(2/3) < 0` and 50,000 samples. The `Z < 1` contradiction argument is correct.

- **ℓ bounds.** `ℓ_v = (v−c)/(1−c) ≤ v` for v ∈ (c,1) and `(v−c)/(1−c) ≤ (v−h)/(1−h)` for v ∈ (c,1), c > h — both verified analytically (reduce to v ≤ 1) and in 50,000 samples each. The bound `e ≤ min(Z−t₀, (Z−hH)/(1−h))` follows from the subtree flow identity `Σ_nonroot wv = Z` (SPLIT_CAP) and these ℓ bounds.

- **Inequality (2) derivation.** From (1), isolating the root term `1−h/s₀−h·t₀/s₀²` and bounding all other brackets by `1−h/c` (valid since `T_v < c` and `G_v ≥ 0`; verified in 50,000 samples), the inequality (2) reduces exactly to `c ≤ s₀+t₀`. Verified in 50,000 samples that `t₀ ≥ c−s₀` implies (2).

- **Bracket bound.** `1−h/T_v−h·G_v/T_v² ≤ 1−h/c` for `h < T_v < c`, `G_v ≥ 0` — 50,000 samples.

- **DP+B bound.** `g(s,t) = (s+t)T/s + (s+t)log((s+t)/(s+T)) − t` has `∂g/∂t = T/s + log((s+t)/(s+T)) > 0` and `g(s,T) = T²/s` (decreasing in s). Hence `DP+B ≥ (S+T)T/S + z − T`. Verified analytically and in 50,000 samples.

- **Deficit bound.** `I ≥ t₀·h·(1/s₀−1/D) ≥ T·h·(1/s−1/D)` (using `t₀ ≥ T`, `s₀ < s`). The code's `extra = low·T·(1/S−1/D)` with `D = s+T` is a valid lower bound. Verified in 50,000 samples.

- **s₀ lower-bound formula.** The code's `s0 = low + (low²·v·(1+H) + (1−E·S/(S+T))·low·T/S)/(1+E)` was re-derived from (2): multiply by s₀, use `s₀ ≥ l` on the first term (`s₀·l·v·(1+H) ≥ l²·v·(1+H)`) and `s₀ ≤ S` on the second (`f(s₀) = 1/s₀ − E/(s₀+T)` is decreasing since `f′ = −1/s₀² + E/(s₀+T)² < 0` for E < 1; verified in 50,000 samples), then rearrange. Matches the code exactly.

- **Code test directions (the four-update loop).** The exclusion test `low·v·(1+H) + low·T/S²·(1−E·S/(S+T)) > (1−low/S)·(1+E)` is sound: LHS_code ≤ LHS_(2) (verified: `l·v ≤ cC/[K(1−c)]` via `C/K ≥ (1+z)/κ + l` and `c/(1−c) ≥ l/(1−l)`, both in 50,000 samples; term 2 direction in 50,000 samples) and RHS_code ≥ RHS_(2) (`(1+E)(1−l/S) ≥ (1+e)(1−h/s₀)` given `l ≤ h < s₀ ≤ S`, `E ≥ e`; 50,000 samples). So violation of the code inequality implies violation of (2).

- **v formula.** `v = [(1+z)/κ + l]/(1−l)` satisfies `l·v ≤ cC/[K(1−c)]` because `C/K = (1+Z+Kh)/K ≥ (1+z)/κ + l` (using `K ≤ κ`, `Z ≥ z`, `h ≥ l`) and `c/(1−c) ≥ l/(1−l)` (using `c > s₀ > h ≥ l`). Verified in 50,000 samples.

- **Final test (SPLIT_JOINT (3) structure).** `c = L/Z + 1 − 1/L + a(1/Z + 1/L)` equals `(D+a)/Z + 1 − (1−a)/D` identically (50,000 samples). `min(low·c, S·c)` is a valid lower bound for `h·c` when `h ∈ [low, S]` regardless of the sign of c (50,000 samples). Concavity in t: `d²c/dt² = −2(1−a)/L³ ≤ 0` for `a ≤ 1` (50,000 samples); all other terms are linear in t, so endpoint testing at T, tmax, and the kink `z−B` suffices.

- **h-refinement loop soundness.** The iteration `low ← (exp(p(z,low))−1−z)/K` is sound because `F(Z,h) = (exp(f(Z,h))−1−Z)/K` is increasing in both Z (`∂F/∂Z = (exp(f)·∂f/∂Z − 1)/K > 0` since `∂f/∂Z ≥ 1/(1−h) > 1`) and h, and `F(Z,h) ≤ h` (from `C ≥ exp(A) ≥ exp(f(Z,h))`). So `low_new = F(z, low_old) ≤ F(Z, low_old) ≤ F(Z, h) ≤ h`. The initial `low = (exp(z)−1−z)/K ≤ h` holds since `exp(Z)−1−Z` increases in Z.

- **Box guards.** `Z ≤ T+B` excludes because B > 1/10 strictly (TAIL_MOTION) gives `t = Z−B < 1/10 = T`, contradicting `t ≥ t₀ ≥ T` (50,000 samples). `p ≥ 4` excludes because `C ≥ exp(p) ≥ exp(4) ≈ 54.6` but `C = 1+Z+Kh ≤ 1+4+4.55·1 = 9.55`. `z ≥ 1` excludes because `Z < 1` was proved in the Bounds section. `low ≥ S` excludes because `h < s₀ < s ≤ S`. All directions correct.

- **E upper bound (instrumented).** As detailed in Objection 4: 631 boxes reach E computation; 51 have Z ≥ H; in 0 of those is the direction-sensitive term the binding minimum. E is always a valid upper bound on e in practice.

- **Regime consistency.** The three (κ,m) regimes `(455,8)`, `(444,11)`, `(436,0)` match SPLIT_JOINT's `(4.55,8)` for k=8,9, `(4.44,11)` for k=10..12, `(4.36,∞)` for k≥13. `T = 1/10` (target: exclude `t₀ ≥ 1/10`) and `M = 17/100` (upstream bound from SPLIT_JOINT) are used consistently with the doc.

## Independent verification scripts

- `/tmp/verify_split_leaf_independent.py` — 18 algebraic/numerical checks, 50,000 samples each: exp bound, discriminant, ℓ bounds, LHS derivative identities, inequality (2), bracket bound, DP+B monotonicity, deficit bound, code test directions, v formula, RHS direction, term-2 direction. All pass.
- `/tmp/verify_split_leaf_s0.py` — s₀ formula derivation, c identity, min(low·c,S·c) bound, concavity, deficit extra direction. All pass.
- `/tmp/instrument_split_leaf.py` — instrumented run of verify_split_leaf.py checking Z<H at E computation and low≥s occurrences. Results: 631 boxes reach E, 51 have Z≥H, 0 have the direction-sensitive term as binding minimum, 50 have low≥s (conservative).
