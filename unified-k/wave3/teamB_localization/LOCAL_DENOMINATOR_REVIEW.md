# Independent review of LOCAL_DENOMINATOR.md

## Verdict and scope

**No soundness objection found in the new error bound, its code implementation, the documented 157–163 application constants, the S=31/33 splits, or the cubic witness wiring, under the imported assumptions.** The monotonicity proof of the sharper `Sδ/(AK)` bound re-derives correctly and is implemented with conservative rounding in both integral paths; every documented constant maps to a source substitution whose asserted count matches; both split conditions are semantically correct one-sided tests on exact mesh boundaries; the cubic witness reuses CUBIC_CHORD's parameters with a correctly tied cap. The objections below concern underived split constants, unasserted bare replacements, a missing replay command for a named dependency, and replay claims that were not independently run.

Reviewed the 45-line `LOCAL_DENOMINATOR.md` and `verify_157.py`, against the inherited chain `verify_mean_gap.py` → `verify_cap4050.py` / `verify_tangent_price.py` → `continuous/global/{verify_projected.py, startup_independent.py, startup_check.cpp}`, plus `verify_chord.py`, `verify_cubic_chord.py`, `interior_tangent.py`, `tangent_cut.py`, `verify_band_mass.py`, and the notes INTERIOR_TANGENT, WINDOW, CUBIC_CHORD, UPPER407, CHORD_WITNESS, FINITE_PRICE, MOMENT_PRICE, TANGENT_PRICE, ABOVE_COST, ACTIVE_REDUCTION. Imported cutoff, weight, root, chord, and helper correctness is treated as assumed as requested. Methods: read-only source inspection; a full static text-level simulation of the patch chain (all string replacements and count assertions re-executed on the source texts without running any verifier logic); independent exact `Fraction` arithmetic on every affected scalar guard; direct inspection of `projected.json.gz` for mesh endpoints and record/cell counts. I did not execute any verifier, compile generated code, run the chord witness, replay projected data, mutate git, or delegate.

## 1. The new error bound

The note claims `Sδ/(AK) ≤ S_hi·e/[A₀(A₀+e)]` with `A₀=4.037`, `K=A+δ`, `δ∈[0,e]`, replacing WINDOW's `S_hi·δ/A₀²`. Re-derivation: with `f(A,δ)=δ/(A(A+δ))` on `{A≥A₀, 0≤δ≤e}`, `∂f/∂δ = A²/(A(A+δ))² > 0` and `∂f/∂A = −δ(2A+δ)/(A(A+δ))² < 0`, so the maximum over the rectangle is at `(A₀, e)`, giving `f ≤ e/(A₀(A₀+e))`; `S≤S_hi` only increases the left side. The note's two-step phrasing ("δ/(A+δ) increases with δ, then the expression decreases with A") is a correct if compressed statement of this. Numerically the new bound is genuinely sharper at fixed `e`: `e/(A₀(A₀+e)) = .00140328 < e/A₀² = .00141127` (exact `Fraction` arithmetic). "No lower bound `K≥A₀+e` is needed" is correct: the proof uses only `A≥A₀` (FAMILY, asserted in the chain as `g0/(1-g0) > 4.037`) and `δ≤e`.

Implementation mapping (verified by static simulation of the full chain): `verify_157.py`'s loop `for op in ('/','//')` replaces `md(4037*U{op}1000,4037*U{op}1000)` (= `A₀²·U`) with `md(4037*U{op}1000,4060*U{op}1000)` (= `A₀(A₀+e)·U`, since `A₀+e = 4.037+.023 = 4.060` exactly, and the product `4.037·4.060·10⁹` is an integer so the `md` floor loses nothing), in both the Python (`band[1]*U//16`) and C++ (`u.Shi*U/16`) coefficient sites; each occurs exactly once (asserted). Combined with the δ-literal chain `12000000→17000000→23000000` (= `e·U` with `U=10⁹` in the startup path), the final `[24,30)` local error reads

    mu(du(min(S, U+mu(P,U+K)), md(4037*U//1000, 4060*U//1000)) + factor, 23000000)
      - md(factor - base, min(23000000, gap))

i.e. exactly `[min(S,1+K_hi)/(A₀(A₀+e)) + F]·e − (F−price)·min(e, Δ_lo)` with `F=factor`, `price=base`. Since `min(S,1+K_hi) ≥ S` and `du`/`md` round the coefficient up and the denominator down, the computed term is `≥ S·e/(A₀(A₀+e)) ≥ Sδ/(AK)` — conservative in every rounding direction.

The "remaining term" claim also checks out: in `Fδ−(F−price)min(δ,Δ_lo)` the slope is `price` for `δ<Δ_lo` and `F` for `δ≥Δ_lo`; both are nonnegative by construction (`F=factor≥base=price≥0`, and `F−price≥0`), so substituting `δ→e` is valid. This matches FINITE_PRICE's local-error structure `(S_hi/16+1.10)e − (1.10−μ)min(e,D₀)` with the S-coefficient replaced per the new bound.

## 2. Application constants

All 22 count assertions in `verify_157.py`'s main loop pass on the current `verify_mean_gap.py` source (statically re-executed in order), as do all post-loop anchors (the two `slope-=` keys, the `x=0` needle, both `md(4037…)` sites, `    return src`, the `common),{…}` site — each exactly once). A full text-level simulation then applied the modified `verify_mean_gap.py` patch lists (extracted via AST) to `verify_cap4050.py` and `verify_tangent_price.py`: every `patch()` count check (including the `repeats` table) passes, and every `scale()` anchor occurs exactly once in both patched sources. Mapping of the documented constants:

| Note parameter | Code substitution (final form) | Check |
|---|---|---|
| e=.023 | `120,10000→230,10000` (δ), `12000000→23000000` (×4, integral δ) | exact |
| κ=4.061 | `4050→4061` (common, ×2 cap4050 / ×4 tangent_price), `F(405,100)→F(4061,1000)` (×2), `A=405*U//100→A=4061*U//1000` and `A=405*U/100→A=4061*U/1000`, cap4050 `re.sub(r'\b501\b','4061')` | exact |
| B=5.061=1+κ | `5050→5061` in `tangent_cut` cpp+py; `F(506,100)→F(5061,1000)` (×2 asserts) | exact |
| n=163 | `226→163` (×3: the `48*163` denominator in `d`, the `163*md(max(box_x,…))` jlo² debit, one comment), `452→326=2n` (×4: two AM-GM `{div}452` debits, `452*P` pair, `452*P` in the jlo replacement) | exact |
| WINDOW rectangle at κ | the four top asserts now at `F(4061,1000)`/`F(5061,1000)` | all pass exactly (see below) |
| shifts 11e/4=.06325, 10e/4=.0575 | `47000000→63250000` (×2, integral), `470,10000→633,10000` (scalar .0633), `425,10000→575,10000` (scalar .0575) | `11·.023/4=.06325`, `10·.023/4=.0575` exact |
| legacy linear .069 | `500,10000→690,10000` | lhs `.0662583 < .069` |
| below 20: .098 | `73,1000→98,1000`, `73000000→98000000` | lhs `.09775 ≤ .098` |
| 20–24: .0601 | `444,10000→601,10000`, `44400000→60100000` | lhs `.06003 ≤ .0601` |
| .059 at r_lo≥.0181 | `437,10000→590,10000`, `43700000→59000000`, `133,10000→181,10000`, `13300000→18100000` | lhs `.058995 < .059` (margin 5·10⁻⁶); Δ≥δ guard lhs `.0234456 > .023` |
| error totals .06284/.07137/.05759/.04884/.03979 | map literals `3284/4137/4759/4884/3979` with multiplier `Q//1000→Q//100000` (units 10⁻⁵), added to base errors `.03/.03/.01/0/0` | all five totals match exactly; base errors confirmed in both the startup `bands` table (`3*U/100, 3*U/100, U/100, 0, 0`) and `verify_projected.BANDS` eps (`3,3,1,0,0`) |
| coarse length at 54 → .066 | `42:87,48:75,54:67→42:86,48:74,54:66` plus `+'67'→+'66'` (C++ expr literal) | new relative to verify_166 (which kept 54:67) |
| moment floors 29→.234, 36→.164 | `29,235,140→29,234,140`, `29:235→29:234`, `36,165,105→36,164,104`, `36:165→36:164` | new relative to verify_166; 42/48 stay .086/.074 (inherited from ABOVE_COST via INTERIOR_TANGENT), so the note's "Relative to INTERIOR_TANGENT" framing is accurate |
| band-mass ratio (1+4.037/S_hi)/B | `r=(1+4/S)/B → r=(1+F(4037,1000)/S)/B` | the literal occurs only in `verify_band_mass.py` (grep-verified), so only the band-mass calculation changes, as documented; direction matches MOMENT_PRICE's inherited pattern (upper S, lower K in j), now with K≥A≥4.037; B there becomes 1+κ=5.061 through the same chain |
| ten TANGENT_PRICE iterations | `ix<4→ix<10`, `range(4)→range(10)` (anchors unique, asserted) | sound direction: rejection-only loop, each iterate a valid lower bound per TANGENT_PRICE |
| projected prices unchanged | `{29:71,30:84,32:87,36:91}` map in both paths | identical to verify_166's map |

Exact `Fraction` arithmetic on every affected scalar guard passes: `exp(1.63)` deg-6 Taylor sum `5.09631 > 5.061`; `B/(κ·1.63−1) = .9006 > .8`; `1/κ = .24624 > .24`; `53/(1+1/κ) = 42.53 < 43`; `2·43·κ = 349.2 < 400`; witness cap `g/(1-g)+.023 = 4.0608849 < 4.061` (margin 1.15·10⁻⁴, with `g=.801504 ≥ g0` so it implies the `g0`-based witness odds `4.0608782 < κ`); `(1+1.63)/κ = .64762 < .65`; `d = .0052846 < .023`; the `.0633` scalar check lhs `1.09424 < 1.10`; the `.0575` scalar check lhs `1.10882 < 1.11`. A stale-literal scan of both fully patched sources finds no leftover old-cap constants (the only remaining `405*U` hits are the intended search patterns inside the `A=` replace call). The `>=9000000` / `F(90,10000)` prefix hacks are necessary and correct: without them the new literals `59000000`/`590,10000` contain `9000000`/`90,10000` as substrings and the count assertions would fail (4≠2 and 2≠1); with them every count matches.

## 3. S=31/33 splits

Documented: "At S≥31 reduce the fourth to .043 and at S≥33 reduce the fifth to .02045. Both are exact mesh boundaries. Use each reduction only when the lower endpoint of its record, or the rounded-down box lower 1+p(1+k'), reaches that threshold."

- Values: `.043` = `4300·10⁻⁵` (projected map) = `43000000·10⁻⁹` (startup, `U=10⁹`); `.02045` = `2045·10⁻⁵` = `20450000·10⁻⁹`. Consistent across all three unit systems.
- Projected path (`verify_cap4050.py` → `verify_projected.py`): the map becomes `{…, 32:(4300 if L>=31*Q else 4884), 36:(2045 if L>=33*Q else 3979)}`, injected at `eps*(Q//100)` inside `check(L,rec,cap,mu0,eps)` — `L` is check's first parameter, the current record's lower endpoint (verify()'s running `L`), and `Q=10¹²` is global, so the condition is in scope and semantically correct.
- Startup path (both `startup_independent.py` and `startup_check.cpp`): `if band[1]==32 and md(p,U+k)>=30*U: chosenerr=43000000` (resp. `u.Shi==32 … error=43000000`), and the band-36 analogue at `>=32*U` / `20450000`. With `md(p,U+k)=⌊p(1+k/U)⌋` and prove()'s band bounds shifted to `(S−1)·U`, the condition is exactly "rounded-down box lower `1+p(1+k')` ≥ 31" (resp. ≥33) — matching the note and the ABOVE_COST convention ("the rounded-down p(1+k') is at least 32" for the [33,36] split). The insertions land in the `else` branch (bands with lower endpoint ≥30), which the subsequent if-chain does not overwrite for `Shi∈{32,36}` — verified against the engine sources.
- Mesh boundaries: `31·10¹²` and `33·10¹²` are both record endpoints in the raw `projected.json.gz` data and in the refined mesh produced by `refine()` (which itself asserts only the 33 site). So no record straddles either threshold and the note's "exact mesh boundaries" claim is accurate for both.
- Counts: simulating `refine()` over the raw data gives exactly **534 records and 144024 cells**, matching the note (and INTERIOR_TANGENT's identical refine mesh). "Later projected rows retain zero error" holds: the map defaults to 0 and bands beyond 36 have zero base error in both engines.

## 4. Cubic witness usage vs inherited assumptions

The final call is `witness(156, g0/(1-g0)+delta, x=F(93565,100000), profile=profile)` with `profile` imported from `verify_cubic_chord` and `delta=F(230,10000)=.023`.

- Parameters vs CUBIC_CHORD: same `x=.93565` (not verify_chord's default `.93644`) and the same cubic profile `f(t)=.5695+.1894t−.0996(t²−1/3)+.054(t³−3t/5)`; step count `m=156` (vs 163) and odds `g0/(1-g0)+.023` (vs `+.022`). The note accurately names the source ("CUBIC_CHORD with 156 steps at the lower FAMILY odds plus e").
- Inherited-assumption check: `witness()` re-validates everything for the given `m` — survival decrease `0<P[-1]<P[-2]`, chord monotonicity `right≥left≥0`, activation `d>0 and K·s>d`, and `value>1` — so using the trial profile at a new step count requires no unverified optimality assumption (CUBIC_CHORD.md's own caveat). The import is side-effect-free (verify_cubic_chord's witness call sits under an `__main__` guard; verify_chord's calls likewise).
- Applicability range: per CHORD_WITNESS, `value>1` at `m` steps implies the odds bound from `k=m+1` by diagonal benchmark decrease and the staircase construction; `m=156` therefore covers `k≥157`, exactly the note's window start, and the AM-GM count `n=163` covers the window end 163. The cap tie-out `assert g/(1-g)+delta < F(4061,1000)` passes exactly (Section 2), with `g` rounded up from `g0`, so the witness odds are below κ=4.061.
- The claimed excess `32996122` trillionths is a replay output and was not run (O4). Directionally it is plausible — the `+.001` odds increase over CUBIC_CHORD's `+.022` run can dominate the benchmark decrease from `m=163` to `m=156` — but this review did not execute the witness.

## 5. Findings and objections

### O1 (documentation, low): the split constants .043 and .02045 are stated without derivation or provenance

The new S≥31 split (band 32, `.04884→.043`) has no counterpart in any prior window, and the S≥33 value changes from INTERIOR_TANGENT's `.018` to `.02045` — a weakening that is only visible by absolute comparison, not called out as a delta (unlike the floors, which the note explicitly frames "Relative to INTERIOR_TANGENT"). The one-sided gating itself is correctly implemented in both paths and matches the ABOVE_COST convention, and stating split constants without derivation is the project's established convention (ABOVE_COST's `.01452` is likewise underived); but for the new S≥31 machinery the note gives no hint of why the error bound improves at S≥31. A one-line provenance pointer (or the derivation) would close this.

### O2 (robustness, low): several load-bearing replacements have no count assertion

Bare `str.replace` without count checks: `F(406,100)→F(4061,1000)` (5 sites: four rectangle asserts + the `F(405,100)` patch pair), `F(506,100)→F(5061,1000)` (2 sites), the `replace('A=405*U','A=406*U')` target, and inside `scale()` the floor edits `29,235,140→29,234,140`, `29:235→29:234`, `36:165→36:164`, `+'67'→+'66'` (the `36:105`, `36,165,105`, `42:87,48:75,54:67` edits and the split/witness/ratio edits are asserted). All currently hit exactly their intended sites (verified by simulation), but on source drift they can silently no-op while the verifier continues with different constants — the same class as INTERIOR_TANGENT_REVIEW's O4. The inherited `tangent_cut` `5050→5061` replaces in `verify_mean_gap.py` are likewise unasserted.

### O3 (documentation, low): the UPPER407 dependency is named but its replay command is not listed

The note says "Use UPPER407 above 54", and since κ=4.061 > 4.06 the UPPER406-era S≥54 records no longer apply — UPPER407 (cap 4.07, which covers K<4.061) must actually be run. The replay line lists only `python3 -B verify_157.py` (±`--python`); `python3 -B verify_upper407.py` is missing, unlike TANGENT_PRICE.md and WINDOW.md which list their upper-comparison commands. ACTIVE_REDUCTION.md states that dependencies "including UPPER406 and UPPER407 must be checked separately", which mitigates this; neither engine in the verify_157 chain covers S>54 (bands stop at 54), so nothing in the chain silently substitutes stale S≥54 data — the gap is purely the missing command.

### O4 (verification scope): replay claims remain unverified here

Not independently executed: the chord excess `32996122` trillionths (m=156, x=.93565, cubic profile, odds `g0/(1-g0)+.023`); the "541 boxes" for the 1.43 floor on [24,30] (verify_band_mass prints its box count; MOMENT_PRICE's inherited run used 235); the minimum margin `905159` trillionths; and the C++/`--python` replays themselves. Verified statically instead: the 534 records / 144024 cells (exact match through `refine()` semantics on the current data), the 31/33 mesh boundaries, every count assertion in the chain, and every affected scalar guard by exact arithmetic. These numbers should be read as the author's reported results.

### O5 (documentation, minor): the shift-placement sentence is compressed

"Use .0633 in the scalar check and .06325 in the integral" pins down the 11e/4 shift's two placements, but there are two scalar shift asserts — `.0633` in the log-12 check and `.0575` in the log-11 check — and the 10e/4=.0575 placement is left implicit in the preceding sentence. Not incorrect, but a reader mapping constants to code must infer it.

## Conclusion

The new joint bound `Sδ/(AK) ≤ S_hi·e/(A₀(A₀+e))` is correctly proved and conservatively implemented (denominator `A₀²→A₀(A₀+e)` in both integral paths, δ-literal set to `e`); the F-term slope argument is valid. Every documented application constant maps to a source substitution whose asserted count matches, all affected scalar guards pass exact rational arithmetic (tightest margins: `.059` guard by 5·10⁻⁶, witness cap by 1.15·10⁻⁴), the S=31/33 splits use semantically correct one-sided conditions on verified exact mesh boundaries with consistent values across all three unit systems, and the cubic witness reuses CUBIC_CHORD's x and profile with a correctly tied cap and the right k≥157 applicability range. I have no mathematical objection under the imported assumptions. The remaining objections are O1–O5 above: underived split constants, unasserted bare replacements, the missing UPPER407 replay command, explicitly unrun replay claims, and one compressed sentence.

Reviewed snapshot SHA-256:

    LOCAL_DENOMINATOR.md  25865da7e7fff601f4709c83ed3e01bf613abb4eb304be85eb516488f2818bcb
    verify_157.py         e4106f00c09e6c5dbdbeaaaf7c8d3bd070dcf830752afa3b5ad28f0fa5fb18ea
    verify_mean_gap.py    1d5eb40c5e692f3c4c6a97c36401171770248cb5b552539f72885e08c2326372
