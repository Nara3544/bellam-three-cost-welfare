# TWO_LIVE_REVIEW.md — independent audit of the two live-branch sections

## Scope and verdict

Reviewed only the last two sections of [LIVE_BLOCK.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/LIVE_BLOCK.md) ("At least two high branches are live" and "At least three high branches are live"), plus [verify_live.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_live.py) and [verify_two_live.cpp](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_two_live.cpp). The header and "Two moment bounds" sections of LIVE_BLOCK.md were read only as dependencies, not audited.

- `LIVE_BLOCK.md` SHA-256: `184e974a8d494b709a31982662335d46ad3793690f32bf930232ff3d713ba93e`
- `verify_live.py` SHA-256: `24631cba9c961e3b33f966c65d11eca2904d6ce7931f150f9de0f8b87dfc6175`
- `verify_two_live.cpp` SHA-256: `d16ee28735e113d2a1029c7377b0b04c1c40c6ccd0d7ffd52113ac6dfbb63a83`

**Verdict: no blocking mathematical objection.** Both verifiers replay with exactly the claimed node counts, every interval bound direction in both checkers is sound under the project's `K ≤ 91/20` substitution convention, and all cited dependencies exist and are applied in valid ranges. Two non-blocking prose objections and one latent robustness note remain (below).

I reproduced, with the exact commands named in the document:

```text
python3 -B verify_live.py                                    -> PASS 2549
clang++ -std=c++17 -O3 -ffp-contract=off verify_two_live.cpp && ./a.out
                                                              -> PASS 6436311
```

Both counts match the document byte-for-byte ("PASS 2549", "PASS 6436311").

## Objections

**Blocking objections: none.**

Non-blocking:

1. **False parenthetical in the "at least three" section.** The text says "(the D upper endpoint is at least the E upper endpoint when x_lower≤y_upper)". With the code's endpoints, `D_upper − E_upper = y_lower + A − x_lower` where `A=(a·y)_upper`, so the stated condition does not imply the claim. An instrumented run of the unmodified checker counted **1,401** boxes (of 3,225,611 reaching the radial test) with `x_lower ≤ y_upper` yet `D_upper < E_upper` — exactly the boxes where `pos(1/E−1/D)` is inactive. The correct sufficient condition would be `x_upper ≤ y_lower`. This is harmless for soundness: `pos()` covers both regimes, and the `E_upper ≥ D_upper` regime is justified by `D_true ≥ E_true` (which follows from `x ≤ y`: `D−E = y(1+a)−x ≥ ay ≥ 0`), not by the parenthetical. But the sentence as written is false and should be corrected.
2. **Unstated flat-score step in both ceiling derivations.** "At its selected maximizing value v, all child scores are ≤ n, so nQv+d ≤ K L_v" (and the two-branch analog) needs more than the children bound: substituting the frozen equation `L_v n_v = K L_v − d + Σ g_vi n_child` with `Σ g_vi = L_v − Qv` and children `≤ n` gives `L_v(n_v−n) + nQv + d ≤ K L_v`, so the conclusion requires `n_v ≥ n`. Since EXPOSURE puts every non-root value at `≤ θ_m(1) = U` (so `v ≤ U`) and the envelope is nondecreasing, this forces `n(v) = n(U)` — the flat-score property EXPOSURE records as `n_K(u) = n_K(b)`. The prose states only the children bound; the equality of the node's own score should be stated explicitly. The same gap appears in "the same convexity argument" for `n = n(V)`, `N = n(U)`.
3. **Latent abort risk (robustness, not soundness).** In `verify_two_live.cpp` the `mu` division's divisor `((1+k)*Q.h − 1)` is protected only by the earlier upper-endpoint rejection `((1+k)*Q−1).h ≤ 0`; `operator/` aborts when the divisor's *lower* endpoint `≈ (1+k.l)·Q.h − 1` touches zero. A window of width ~1e-16 in `Q.h` just above `1/(1+91/20) ≈ 0.1803` would abort instead of reject. It did not trigger in the replay (PASS), and the subdivision width floor (~2.9e-6 for Q) makes it practically unreachable, but the document's "if a divisor touches zero, the corresponding ceiling is skipped" applies to the two ceilings only, not to this division.

Minor documentation note: `verify_live.py`'s width floor (`b−a < 1/10000` raises `ValueError`) is not mentioned in the "at least two" section; it aborts loudly rather than accepting, and the replay is clean.

## Replay

Both scripts were executed exactly as the document instructs (the C++ one via its own first line). Results: `PASS 2549` and `PASS 6436311`, identical to the claimed counts. No width/node-limit abort fired (`verify_two_live.cpp` used 6,436,311 of the 200,000,000 node budget; all weighted widths stayed above the 1e-6 floor). An instrumented copy (since deleted) additionally confirmed the radial test was reached 3,225,611 times and exercised both `pos` regimes (see Objection 1).

## Interval directions — verify_live.py

Notation: the box unpacks as `(b,B),(u,U),(q,Q)` = lower/upper endpoints of the `b`, `U`, `Q` intervals. Every direction checks out:

- Rejections `b ≥ 1` (lower endpoint) and `Q(K+1) ≤ 1` (upper endpoint) are sound: feasibility requires `b < 1` and `(K+1)Q > 1`. The latter holds because "only rank m live" with `m = k−1 ≥ 7` forces `l = m−1 ≥ 1`, so INACTIVE_TRANSFER gives `q(K+1) > 1` and `Q = q/F ≥ q`.
- `C = 1/(1−b)` uses the lower `b`, a lower bound on `C` (matching "C at lower endpoints"); `z = B(1−u)` uses upper `b`, lower `U`, an upper bound on `z` (matching "z at upper b and lower U"). The rejection `C > (K+1)z` compares lower `C` against upper `(K+1)z` — sound.
- `d0 = b·b·C + b·u` is a lower bound on `d₀ = b²/(1−b)+bU` (`b²/(1−b)` is increasing on (0,1); both factors at lower endpoints). `mu = d0(1−Q)/((1+K)Q−1)` with upper `Q` is a lower bound on `μ`: numerator factors lower, denominator `(K+1)Q−1` upper (larger `K` and larger `Q` both enlarge it), and the underlying bound `μ ≥ d₀(1−Q)/((K+1)Q−1)` has RHS decreasing in `K`, so substituting `K = 91/20 ≥ K_true` is safe. `d = d0+mu` lower, `D = U−mu` upper — both correct.
- `d ≥ K·Q·U` (d lower, KQU upper) and `D ≤ 0` rejections are sound.
- Radial test `(K+1−C/Q)·K·z < d(C/Q+C/D)`: LHS is an upper bound (coefficient upper via lower `C/Q` and `K = 91/20`; `z` upper), RHS a lower bound (d lower, `C/Q` lower, `C/D` lower via upper `D`). The coefficient-sign case is handled soundly without an explicit branch: when the coded coefficient is negative, `d_code > 0` is forced (large `C` implies `b_lower > 0`), so LHS`< 0 <` RHS and rejection is automatic; soundness there follows from `coeff_true ≤ coeff_code < 0` giving LHS_true `≤ 0 <` RHS_true. The document's description ("multiplies by z only when its coefficient is nonnegative, otherwise rejection is automatic") matches this effective behavior.
- Final ceiling `n·q·u + d > K·D`: LHS lower (`n = C/z` lower, `q`, `u`, `d` lower, all nonnegative), RHS upper (`K = 91/20`, `D` upper) — sound.
- `K = 91/20` substitution: each use is conservative, consistent with the project convention documented in TERMINAL_REVIEW.md (each necessary condition is easier at larger `K`). Verified individually: `C ≤ (K+1)z`, `d < KQU`, the `μ` bound (RHS decreasing in `K`), `n ≤ K+1`, the ceiling `KD` (increasing), and the radial condition — the last via coefficient-positivity propagation: if the radial inequality holds at `K_true` then `C/Q < K_true+1`, so `(K+1−C/Q)Kz` is increasing on `[K_true, 91/20]` and the inequality persists at `91/20`.

## Interval directions — verify_two_live.cpp

- The interval kernel (`lo`/`hi`/`I`/operators) is identical to verify_first_global.cpp, with no transcendental functions, as claimed.
- Initial box coverage verified. `a, b < 7/8` follows from the displayed chain `C ≤ 1/q < K+1 ≤ 111/20` (using `F ≥ q`, `q(K+1) > 1` from INACTIVE_TRANSFER with `l = m−2 ≥ 5`, `K ≤ 91/20`): `(1−a)(1−b) = 1/C > 20/111 > 1/8` forces both below `7/8`. `y ≤ 1−c_l ≤ 1`, `x ≤ y`, `Q ≤ 1` cover the remaining coordinates. The rejection `x.l > y.h` correctly enforces `x ≤ y`.
- `c = (1/(1−a.l)/(1−b.l)).l` is a lower bound on `C`; `A = (a·y).h`, `B = (b·x).h`, `z = A+B` are upper bounds; the rejections `((1+k)z−c).h < 0` and `((1+k)Q−1).h ≤ 0` compare upper against lower correctly.
- The `d₀` positive-terms identity was re-derived: `C−1 = a+b+a²/(1−a)+b²/(1−b)+abC`, hence `d₀ = C−1−ay−bx = a²/(1−a)+b²/(1−b)+abC+a(1−y)+b(1−x)` — exactly the coded expression (the code comment's `C−1−a−b` identity also checks). All terms nonnegative, all at lower endpoints (`a.l`, `b.l`, `c`, `V.l`, `1−x.h`), so `d0` is a valid lower bound, as claimed ("bounded below via positive terms").
- `mu` lower bound: denominator used at its upper endpoint `(1+k.h)Q.h−1 ≥ (1+91/20)Q−1`, numerator at lower `d0` and upper `Q.h` — sound (see Objection 3 for the abort caveat). `d` lower, `E = (V−mu).h` upper, `D = (1−x+A−mu).h` upper — all correct; the rejections `(kQV−d).h ≤ 0`, `E ≤ 0`, `D ≤ 0` are sound.
- Ceilings: the coded forms match the document exactly — `Qn ≤ K−(Kμ+d)/V` and `QN ≤ K+[K(a(y−x)−μ)−d]/U`, with `D = U+a(y−x)−μ` verified algebraically (`U+a(y−x) = 1−x+ay`). The guards `Q.l>0 && V.l>0` / `Q.l>0 && U.l>0` implement "divisor touches zero → ceiling skipped". Directions are conservative under the `K = 91/20` substitution: leading terms use `k.h ≥ 91/20`, subtracted/negative-`X` terms use `k.l ≤ 91/20`, divisors use `V.h`, `U.l`, `Q.l` in the correct directions. The `K`-monotonicity needed for the substitution holds because `μ ≤ c_l ≤ V` (i.e. `E > 0`) for the `n` ceiling and `D > 0` for the `N` ceiling — the document's "using positivity of E and D" is accurate. The high-equality check `(A·n+B·N−c).h < 0` is sound (upper bounds `A·n+B·N` against lower `c`).
- Radial test: the `coeff.h ≤ 0` guard is sound (coefficient `≤ 0` at `K = 91/20` makes the radial inequality fail there, hence at `K_true` by the propagation argument). `first = max(0, (c−B·N).l) ≤ ay·n` is a valid lower bound. The coded `rhs` is a valid lower bound on `B = C/Q + ay·n/E + bx·N/D` in **both** `pos` regimes:
  - `pos` active (`E_upper < D_upper`): the split-minimization argument works — `s'/E_u + (C−s')/D_u` is increasing in `s'`, `first ≤ ay·n`, denominators replaced upward, `c ≤ C`.
  - `pos` inactive: `rhs.l = c/Q.h + c/D_u ≤ C/Q + C/D_true ≤ B`, using `D_true ≥ E_true` (from `x ≤ y`). Sound, but justified by the true-endpoint inequality, not by the document's parenthetical (Objection 1).
- Width and node limits abort on failure, as claimed.

## Dependencies

All cited sources were read and cross-checked; the sections' algebra was re-derived against them:

- **LIVE_BLOCK header** (out of audit scope): all definitions re-verified — `d = C−1−z+μ = M/F`; `z = ay+bx`; `C = 1/((1−a)(1−b))` (since `F = (1−a)(1−b)`); `V = 1−y` and `U = 1−(1−a)x` as reserve-tie cutoffs, with `V ∈ [c_l, c_{m−1})` (from `y ≤ 1−c_l` and `a > 0`) and `U ∈ [c_{m−1}, c_m)` (from `x ≤ y` and `b > 0`); `E = V−μ`; `D = 1−x+ay−μ`; `d₀ = b²/(1−b)+bU = C−1−z`. The header displays used by the sections (`C ≤ (K+1)z`, `(1−Q)h ≤ μ`, `d < KQ c₁`, `(K+1−C/Q)H ≥ C/Q+C/D`, the live-bid-profit bound giving `U ≥ c_l` and `y ≤ 1−c_l`) are applied consistently; `c₁ ≤ U` and `c₁ ≤ V` follow via `c₁ ≤ c_l`.
- **TERMINAL_GLOBAL**: attaining seller at `k ≥ 8`, `K ≤ 91/20`, `H`, and the frozen-equation/unfolding convention — used as stated.
- **INACTIVE_TRANSFER**: `h = M/(qK) < c₁`, `q(K+1) > 1`, the minimum-value argument (every selected value exceeds `h`), and edge cancellation all exist and are applicable, since both sections have `l ≥ 1` (`m = k−1 ≥ 7`). The attribution of `q(K+1) > 1` to "radial stationarity" matches INACTIVE_TRANSFER's identity (2), which comes from the radial variation `v ↦ 1−(1+ε)(1−v)`. The derivation `μ ≥ (1−Q)h = (1−Q)d/(QK) ⟹ μ ≥ d₀(1−Q)/((K+1)Q−1)` and `H ≤ z/(Qh) = Kz/d` (from `Σwv ≤ z/Q` and `v ≥ h`) both check out.
- **EXPOSURE**: `θ_m(1) = 1−(1−c_m)/F_{m−1}` (giving `U = 1−(1−a)x`), `Y_{m−1} ≥ Y_m` (giving `0 < x ≤ y`), the high equality (giving `n = C/z` and `C = ay·n+bx·N`), and "every other value is at most `θ_m(1)`" (giving `v ≤ U` for the convexity step) — all verified in place.
- **Two moment bounds** (previous section, out of scope): the frozen equations, convexity `L_v ≤ Dv/U`, `Σwv ≤ z/Q`, and the radial identity are inherited, not re-derived here — the same reservation class as prior reviews. The two-branch radial extends the first-level contribution from `C/D` to `ay·n/E + bx·N/D`; the algebra `C/D + ay·n(1/E−1/D) = ay·n/E + bx·N/D` (using `C = ay·n+bx·N`) is verified, but the underlying "first-level scores contribute at least…" inequality is inherited.
- **verify_first_global.cpp**: interval kernel identical, as claimed.

## Reservations

This audit does not reprove the external attainment theorem, the finite-support canonical recursion, the `K ≤ 91/20` witness, the frozen maximizing certificate, the LIVE_BLOCK header displays, or the Two moment bounds section; it checks their use in the two audited sections, including all interval directions and both replays. Subject to those imported hypotheses and the three non-blocking objections above (false parenthetical, unstated flat-score step, latent `mu`-divisor abort window), the two new sections and their verifiers are valid.
