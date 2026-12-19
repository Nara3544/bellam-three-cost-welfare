# STRICT_REVIEW.md — independent audit of STRICT_RECORD.md and verify_strict.cpp

## Scope and verdict

Reviewed the current versions of [STRICT_RECORD.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/STRICT_RECORD.md) and [verify_strict.cpp](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_strict.cpp), with the cited notes RECORD_CAP, ADAPTIVE_REINSERT, INACTIVE_BYPASS, INACTIVE_STATIONARY, INACTIVE_REENTRY, REENTRY_MARGIN, RECORD_GAP, RECORD_MASS, RECORD_PRICE, RECORD_REINSERT, DEEP_WEIGHT, FIRST_GLOBAL, QUADRATIC, THREE_LIVE, INACTIVE_MASS, LIVE_BLOCK, TERMINAL_GLOBAL, and the predecessor checkers verify_price.py / verify_reinsert.py / verify_record_gap.py.

- `STRICT_RECORD.md` SHA-256: `57d53d583c3b9dd5a34dad6c52cd7add00678f006c158434ff3957a9dc3dde71` (md5 `330800529d6a31d9eda22a79d9c0a0fe`, revised 04:21 to add the Verification section; an earlier 04:19 draft without that section was superseded during this review)
- `verify_strict.cpp` SHA-256: `a5a24f2a9bab08bd9f38b89812602268441ad1d0b2f0927b7a7896ce0e1ae578` (md5 `5f36b9f1c1dd271752b751712da99a73`)

**Verdict: no soundness objection found.** Every inequality in the note was re-derived, every interval direction in the checker was checked against its one-sided role, the adaptive comparison chain was verified symbolically and numerically, all 17 uses of the constant `K = κ = 91/20` in place of the actual odds were confirmed one-sided valid, and the checker was reproduced exactly, including the nextafter replay.

Reproduced:

```text
clang++ -std=c++17 -O3 -ffp-contract=off verify_strict.cpp -o /tmp/bstrict && /tmp/bstrict
-> PASS 3152895            (7.1 s, matches the note)

nextafter replay (lo = nextafter(x,-inf), hi = nextafter(x,+inf)), /tmp variant:
-> PASS 3152895            (20.5 s, matches the note's replay claim, same node count)
```

## Objections

**Blocking objections: none.**

Non-blocking documentation objections:

1. **Uncited box endpoint.** The Verification section justifies the box by "9/40<t<14/25, c<3/25, u<13/50, H>1" plus `H≤κ²/(2t)<128`, but the lower endpoint `c ≥ 1/256` needs a lower bound on c. The needed fact `c > 1/200` (from `KQc > KQh ≥ t²/2`, `t > 9/40`, giving `c > t²/(2κ) ≥ 0.00596 > 1/200`) appears only in RECORD_MASS.md's checker paragraph, not as a cited theorem here. Coverage holds (`1/256 < 1/200`), but the citation should be added.

2. **H-notation transfer from QUADRATIC is implicit.** "QUADRATIC gives H≤κt/(4h)" — in QUADRATIC/THREE_LIVE lineage H is the *total* nonroot weight (THREE_LIVE.md: "with H the total nonroot weight"), i.e. this note's T, not this note's H (suffix). The bound transfers because H_suffix ≤ T, and `4hC(1+H) ≤ KE ≤ Kz` with `z ≤ t`, `C ≥ 1`, `K ≤ κ` gives `T < κt/(4h) ≤ κ²/(2t) < 46.01 < 128`; but the note should state the transfer explicitly. Direction is correct as used.

3. **DEEP_WEIGHT import mapping asserted, not derived.** "DEEP_WEIGHT in suffix units gives H≥log(1+a/(R+s₀))−(t−a)/M²" asserts a parameter mapping (B→R, z→a, AΔ→t−a, W₀→H). I verified the template matches DEEP_WEIGHT's shifted product estimate (`s₀ = shift²/(R+2shift)` is exactly DEEP_WEIGHT's `s=(M−B)²/(2M−B)` at `M=B+shift`, and `n[(1+x)^(1/n)−1] ≥ log(1+x)` is cited), and the code implements exactly the displayed bound with correct one-sided directions; but the mapping, in particular `AΔ → t−a`, is not derived in the note.

4. **Unflagged implicit facts and weakenings** (all verified valid, but unstated):
   (a) `w₀ = 1−s > 0` is asserted. It follows from `Z > Rb` at active parents, giving `ℓ < 1/τ`, hence `s = uj/(RH) < u/(Rτ) = v < 1`. Should be stated, since the Jensen step `T ≥ H+uj/(Rw₀)` depends on it.
   (b) The reinsertion estimate `uy(1−b/w₀) ≥ KR[r²(1+j)+C(u−Rr)(1+H)/(KQ)]` drops the factor `1/(1−Rr)` present in the true comparison; valid because `u > Rr` (from REENTRY_MARGIN's `R(1−b) < 17u/20`), but `u > Rr` is not noted here.
   (c) The adaptive upper bound writes `ub(1+T)/v` where the REENTRY_MARGIN/ADAPTIVE_REINSERT cancellation carries the suffix weight `(1+H)`; using `T ≥ H` is a valid weakening (the bracket moves up, and `e ≥ j`), but it is not flagged.

5. **Process note.** The note was revised during this review (04:19 draft → 04:21 version with the Verification section). This review covers the 04:21 version hashed above; the checker was unchanged throughout.

## Independent checks

### 1. Stationarity identities and moment bounds (all re-derived)

With `A=RC/Q²`, `j=e_J`, `y=Kj`, `Z=R−uℓ`, expectations under `wℓ/j`:

- `A(1+T) = Σ_J wℓ(K−δR/Z²) = y[1−b〈(R/Z)²〉]` — exact from INACTIVE_STATIONARY with total weight T. ✓
- `T−H = Σ_J w uℓ/Z = (uj/R)〈R/Z〉`. ✓
- `(1+u)y = 2A(1+T)+R Σ_J w n₁` — the strict case of RECORD_GAP (equality); RECORD_PRICE gives only `≥`. The note correctly flags this as the only strict-record step. ✓
- Bounds `(2+R)A(1+T) ≤ (1+u)y ≤ 2A(1+T)+RKvH`: lower via `n₁ ≥ K−δR/Z²` and `Σ_J wD ≥ Σ_J wℓD = A(1+T)` (ℓ≤1); upper via `n₁ ≤ K(1−b)` (Z≤R) and `Σ_J w ≤ H`. ✓
- Cauchy `〈ℓ〉 ≥ j/H` ✓; Jensen `T ≥ H+uj/(Rw₀)` (convexity of `R/(R−uℓ)`, `〈ℓ〉≥j/H`) ✓; `b ≤ w₀²[1−A(1+T)/y]` (Jensen on the square) ✓; `T−H ≤ uy/δ` (Z>Rb) and `T−H ≤ u√(y(y−A(1+T))/b)/(KR)` (Cauchy on `Σ wℓ/Z`, using `δR Σ_J wℓ/Z² = y−A(1+T)`) — both re-derived; the two forms agree algebraically since `y=Kj`. ✓
- `〈ℓ〉 ≤ x = (R/u)(1−√(b/[1−A(1+T)/y]))` by Jensen on the convex `(R/(R−uℓ))²`. ✓
- `loss = j[1/(R+m)−1/(R+1)]+e/(R+1) ≤ Σ_suffix wℓ/(R+ℓ)` with `m=min(1,x)`: on J, convexity of `1/(R+ℓ)` gives `E_J[1/(R+ℓ)] ≥ 1/(R+〈ℓ〉) ≥ 1/(R+x) ≥ 1/(R+m)`; off J, `ℓ≤1`. ✓ Then `C/Q²+(C/Q²−1)T ≤ Kb(H−loss)+uy/R` follows from radial stationarity with `K−n_v ≤ δ/(R+ℓ)` on suffix nonroots and the exact first-leaf term `(u/R)(Kj−RC(1+T)/Q²)`; the `Q+u=1` cancellation to `C/Q²+(C/Q²−1)T` was re-derived. ✓

### 2. Gain bound

`∫₀ᵗ p²/[2(R+p)]dp = t²/4 − Rt/2 + (R²/2)ln(1+t/R) ≤ t²/4 − 3Rt²/[4(3R+2t)]` ⟺ `ln(1+x) ≤ x(6+x)/[2(3+2x)]` for `x=t/R`; the difference has derivative with numerator `x³ ≥ 0`, so it holds with equality only at 0. The note's Jensen route (density `2p/t²`, `E[p]=2t/3`) gives the same bound. Verified analytically and numerically. `B+δT = KG+uy` (first leaves contribute exactly `uj`), `KR ≥ R(B+δT)/(G+ue)` (from `y ≤ Ke`), and the κ-replacement `B ≤ κ(G−RbT)+uy` are all correct; the replacement is valid because `G−RbT = (B−uy)/K > 0` at every feasible point (`B>1`, `uy ≤ (13/50)κ(14/25) = 0.66248 < 1`). ✓

### 3. Adaptive comparison (focus area) — fully verified

- `k'=τ/(2τ−1) ∈ (0,1)` for `τ>1`; `p=Rvk' ∈ (0,u)` since `k'<1` and `Rv<u` (τ>1). ✓
- `ℓ/(Z+dℓ) = ℓ/(R−pℓ) ≤ 1/[R(τ−vk')]` ⟺ `ℓ ≤ 1/τ`, which holds at active parents (`Z>Rb`). ✓
- `L'−d = Rτ−u = ub/v`. ✓
- Lower chain: `L'B(d)/K ≥ k'(1−k')(τ−vk')/[(1−vk')(τ−k')²] = f(τ)/[4(τ−1)]` with `f(τ) = (τ−vk')/[τ(1−vk')] = 1+v(τ−1)/[(2−v)τ−1]`; `f'` has numerator `v(1−v) ≥ 0` (increasing), and `f(3/2) = 2(1+b)/(1+3b) = 1+v/(1+3b)`. Hence `[1+v/(1+3b)]/[4(τ−1)] ≤ L'B(d)/K` for `τ>3/2`. All identities verified symbolically and on 20,000 random points (0 failures). ✓
- Upper: `L'B(d)/K ≤ j + A[ub(1+H)/v−Q]/[K(Q+d)] ≤ e + A[ub(1+T)/v−Q]/[K(Q+d)]`; `cap = e(1+ub/(Qv))` via dropping `−Q`, `A(1+T) ≤ Ke` (from `A(1+T) ≤ y(1−b) ≤ Kj ≤ Ke`) and `Q+d ≥ Q`; `cap2 = e+A[bracket]/κ` valid when the bracket is negative because `Q+d ≤ 1` and `κ ≥ K`. ✓
- Forcing: `g/[4(τ−1)] ≤ U` with `g=1+v/(1+3b)` implies `b ≥ 1−u/[R(1+g/(4U))]`, via `R(1−b)g/(4U) ≤ R(1−b)(τ−1) = u−R(1−b)`. Verified algebraically and numerically. ✓
- Code directions: `tau` is an upper bound on τ (uses `bh.h`), `cap`/`cap2` upper bounds (use `e.h`, `bh.h`, `Q.l`); the test `(4(tau−1)cap).h < 1` is sound because the actual product is `≥ 1+v/(1+3b) ≥ 1`; the b-forcing substitutions use `bh.h` in `v/(1+3b)` (decreasing in b, giving a lower numerator `g_code ≤ g_a`) and `cap.h ≥ cap_a`, both of which only lower the forced bound, preserving `b.l ≤ b_a`. ✓

### 4. Actual K versus κ = 91/20 (focus area) — all 17 code sites enumerated

The code sets `K = I(91)/20` while the note stresses K is the actual odds (`K ≤ κ`). Every site is one-sided valid:

- Lower-bound sites (κ in a denominator or subtracted term, making the bound weaker): `d/(K·R)` in the initial b; `cost = pos(u−Rr)C/(K Q r²)`; `s = u·y.l/(K R H)`; `total = H+u·y.l/(K R w)`; `a ≥ B/(K+1)`, `a ≥ B−1−R(1+K·bh.h)`, `a ≥ RH+y.l/K`; `benefit`'s `y.l/K` and `/(K Q)`; `cap2`'s `/K` (the note defines cap2 with κ explicitly); `loss`'s `y.l/K ≤ j`.
- Upper-bound sites (κ in a numerator/nonneg term, making the bound larger): `B ≤ (K+1)t` test; `Y = K·e` (only `Y.h` used); the INACTIVE_BYPASS (1) test `4(1+b)uC < KQ²(1−b)²`; `Y ≤ (2A(1+ymax)+R·K·(1−b)H)/(1+u)`; the `B+δT = KG+uy` tests; the `B ≤ κ(G−RbT)+uy` test (valid globally since `G−RbT>0`, see §2); the final radial test's `K·bh.h`.

The note's summary sentence ("Only lower d (δ), lower b, upper e, lower y and upper Y (both bounding Kj), lower total (T), upper ymax (T) and lower kr (KR) are used") was verified by enumerating every use of each variable: `e = t−RH` is used only through `.h`; `total` only through `.l`; `Y` only through `.h`; `y` only through `.l`; `kr` only through `.l`; `bh` only through `.h`; `w` only as an upper bound on `w₀`; `r` only as an upper bound on `r_a` (and it remains valid after b increases, since `r = 1−lo(√b.l) ≥ 1−√b_a`); `rl` only as a lower bound on `r_a`; `a` only through `.l`; `m` only through `.h`. No use was found that relies on a two-sided interval where only a one-sided bound is valid. ✓

### 5. Box coverage and constants

Justified ranges vs. the initial box `{{.21875,.5625},{.00390625,.125},{0,.265625},{1,128}}`:

- `t ∈ (9/40, 14/25) = (0.225, 0.56) ⊂ [7/32, 9/16] = [0.21875, 0.5625]` ✓ (INACTIVE_STATIONARY, RECORD_MASS)
- `c ∈ (1/200, 3/25) = (0.005, 0.12) ⊂ [1/256, 1/8]` ✓ (RECORD_MASS checker paragraph, RECORD_PRICE + RECORD_REINSERT chain; see Objection 1)
- `u ∈ [0, 13/50) ⊂ [0, 17/64] = [0, 0.265625]` ✓ (INACTIVE_BYPASS)
- `H ∈ (1, κ²/(2t)) ⊂ (1, 46.01) ⊂ [1, 128]` ✓ (RECORD_REINSERT `Hs>1`; QUADRATIC import, see Objection 2)

Degree-10 Taylor remainder on `[0, 9/16]`: worst case `4.69e-11 < 1e-9` (geometric tail `t¹¹/11!/(1−t/12)`), so the code's `C.h += 1e-9` padding makes the C interval contain `exp(t)`; `C.l ≤ exp(t.l)` holds since the Taylor polynomial is below exp. ✓ The initial `d` lower bound uses `C.l−1−t.l ≤ exp(t.l)−1−t.l ≤ exp(t_a)−1−t_a` (monotone), giving `d.l ≤ δ_a + a_a − t_a ≤ δ_a`. ✓ `b ≥ 1−2u/(3R)` is exactly `τ > 3/2`. ✓

### 6. Checker mechanics

Outward-rounded primitives (`lo`/`hi` pad by `2⁻⁵¹·|x| + 2⁻¹⁰⁰⁰`); signed product takes all four corners; division aborts on nonpositive denominator (loud failure, never a false PASS); the width guard prints "unresolved" and `exit(1)`; bisection reuses the midpoint on both sides. The six refinement passes apply only one-sided valid bounds, so no convergence assumption is needed, as the note states. Both the stock binary and the nextafter replay visit exactly 3,152,895 boxes and print PASS, matching the note. ✓

### 7. Numerical spot-checks (independent script, ~10⁵ random configurations, 0 failures)

Adaptive factor identities and monotonicity; the forcing inequality; the gain integral bound and `ln(1+x) ≤ x(6+x)/(2(3+2x))`; the Taylor remainder; Jensen `〈ℓ〉 ≤ x`; Cauchy `〈ℓ〉 ≥ j/H`; `〈R/Z〉 ≥ 1/w₀`; the loss bound `Σ wℓ/(R+ℓ) ≥ loss`; both `T−H` upper bounds; `b ≤ w₀²(1−A(1+T)/y)`. Script preserved in the session scratchpad as `strict_spotcheck.py`.

## Scope remark (not an objection)

The closing claim "Combined with FIRST_GLOBAL, this rules out `Y₁>max_{i>1}Y_i` ... without an activation restriction" rests on the case split `n(θ₁(1))>0` (TERMINAL_GLOBAL/FIRST_GLOBAL) versus inactive first high branch (this note). LIVE_BLOCK's `l` = "last inactive high rank (zero if none)" makes the two cases complementary, so the split is exhaustive; the note could state this explicitly.
