# Independent review of FINITE_PRICE

## Verdict

**No blocking finding.** The two cost windows, chord witnesses, caps, optional errors, count-dependent tail terms, base-error formulas, and second-window prefix-weight substitution are consistent with COUPLED_PRICE and with the cited BRIDGE/SHIFT_PRICE/GEOMETRIC_WEIGHT arguments. The fixed-point directions are conservative in both the Python and C++ paths. I have two nonblocking objections below.

## Nonblocking objections

1. **The local wrapper retains assertions for the superseded linear error bound.** [verify_local_price.py:18](verify_local_price.py#L18) certifies the `.5` slope and [verify_local_price.py:32](verify_local_price.py#L32) certifies the old `.0317` constant. Neither quantity occurs in the implemented second-window error path at [verify_local_price.py:73-103](verify_local_price.py#L73), which uses the actual price and `D₀` instead. These assertions are harmless but misleading: they can make the code look as though it still implements `max(.0283,.0317−.5r)`. Remove them or label them explicitly as legacy checks. The corresponding assertions in [verify_finite_price.py:18](verify_finite_price.py#L18) and [verify_finite_price.py:32](verify_finite_price.py#L32) are live and should remain.

2. **“In these two bands” has ambiguous antecedents.** [FINITE_PRICE.md:31-35](FINITE_PRICE.md#L31) first names the two S bands below 24, but “`.0074` and `.0082` respectively” refers to the two cost windows. The code applies each window's threshold throughout `S<24`; the first window then uses its linear bound on `24≤S<30`, while the second uses the `D₀` formula there. This is sound, but the sentence can be read as assigning different r thresholds to different S bands. Say explicitly “For `S<24` in each cost window, use `.0257` and `.0283` respectively once the lower r reaches `.0074` and `.0082`.”

## Findings and supporting checks

### Windows, witnesses, caps, and global margins

- The interval assignment is contiguous and has the correct off-by-one convention: `witness(360)` with `n=400` covers `[361,400]`, and `witness(328)` with `n=360` covers `[329,360]`; COUPLED_PRICE starts at 401. The tail denominators are correspondingly `800*P=2*400*P` in [verify_finite_price.py:65](verify_finite_price.py#L65) and `720*P=2*360*P` in [verify_local_price.py:65](verify_local_price.py#L65). The scalar `d` denominators likewise use 400 and 360 at line 30 of those files.
- I executed the scalar prefixes only (stopping before every startup-length/startup-integral `exec`). All assertions passed, and the chord outputs were exactly 3555288 and 10875594 trillionths, matching [FINITE_PRICE.md:12-13](FINITE_PRICE.md#L12).
- Exact arithmetic gives `g/(1−g)+.010=4.047884894405932…<4.048` and `g/(1−g)+.011=4.048884894405933…<4.049`. Also `18*(4.048)^3=1193.971654656` and `18*(4.049)^3=1194.856733682`, both strictly below 1200. The coupled-test constants are `B=5.048` in [coupled_cut.py](coupled_cut.py) and `B=5.049` at [local_cut.py:4](local_cut.py#L4) and [local_cut.py:38](local_cut.py#L38), exactly `1+cap`.
- I independently ran [verify_cap4048.py](verify_cap4048.py) and [verify_cap4049.py](verify_cap4049.py). Both returned zero. The respective S54/PROJECTED least margins were exactly `10384675330/62953691` and `1659500904/464463332`, matching the note. Their literal replacements affect only the cap and its scaled comparisons in the current global sources, and the final full strict verification runs after root reconstruction.
- The optional-error dictionaries agree across both cap scripts and both startup wrappers. Including the original projected errors, they produce `.037,.043,.027,.017,.008` for the first window and `.040,.045,.030,.020,.011` for the second; later increments are zero.

### Error bounds and directed rounding

- The omitted-loss constants implement `11e/4` and `10e/4`: `.0275/.0250` in the first window and the rounded-up `.0303/.0275` in the second. The log and shift-coefficient assertions all passed in my scalar-prefix run. The `.043/.047`, `.0261/.0288`, `.0257/.0283`, and r-threshold constants also agree between the note and code.
- For the first window, the branch at [verify_finite_price.py:77](verify_finite_price.py#L77) is exactly `max(.0257,.0288−.5r)` on `24≤S<30`; the high-r branch is redundant there but equivalent. Subtracting `floor(.5r)` is conservative because the proved coefficient is at least `.5`.
- For the second window, BRIDGE (9) plus the retained finite tail gives `Δ≥exp(k')[r+J²/(2np)]` after dropping nonnegative factors. The code lower-bounds every ingredient: lower `exp(k')`, `r`, and positive-part `J`, upper `L` and `P`, and fixed `n=360`. Thus `gap` at [verify_local_price.py:78](verify_local_price.py#L78) is a valid lower `D₀`.
- Write `a=S_hi/16`, `c=1.10`, and `m=min(e,D₀)`. For `Δ≥δ`, the proposed error `B=(a+c)e−(c−μ)m` satisfies `B≥(a+μ)e≥(a+μ)δ` because `m≤e`. For `Δ<δ`, `B−[(a+c)δ−(c−μ)Δ]=(a+c)(e−δ)+(c−μ)(Δ−m)≥0`, because `δ≤e`, `D₀≤Δ`, and `μ≤.69<c`. This proves both cases in [FINITE_PRICE.md:44-53](FINITE_PRICE.md#L44). The implementation rounds the first product up with `mu`, the subtracted product down with `md`, and uses the actual rounded-down integral price; the C++ at [verify_local_price.py:94-102](verify_local_price.py#L94) has the same directions.

### Prefix-weight substitution

- From `b−μ≤(1+L)h` and `(1−Q)/Q≥L/p`, one gets `1−Q≥L/(p+L)`. Therefore the additional radial coefficient is at least `R*L/((p+L)(1+L))`, giving the stated `R₀`. The function `L/(p+L)` increases in `L` and decreases in `p`, so the code's lower `l`, upper `P`, and upper `1+L` at [local_cut.py:9](local_cut.py#L9) and [local_cut.py:46](local_cut.py#L46) are the correct endpoints; all operations round down.
- The radial mass expression increases in its `R` argument on the checked positive-denominator domain. Accordingly `R₀` is used in both numerator and denominator at [local_cut.py:17](local_cut.py#L17) and [local_cut.py:55](local_cut.py#L55). The `R₀≥B` rejection is valid by radial stationarity. The final tangent still uses the original `cq=R`, not `R₀`, at [local_cut.py:33](local_cut.py#L33) and [local_cut.py:71](local_cut.py#L71), as required. Python and C++ match.

### Replay scope

I did **not** duplicate any startup replay. I inspected the existing post-edit logs instead: both implementations completed all nine bands for each window with the 18 box counts printed in [FINITE_PRICE.md:81-84](FINITE_PRICE.md#L81), and corresponding Python/C++ box and cell counts agreed. These startup results are existing-run evidence, not runs I claim as my own. Only the two global cap replays, exact-arithmetic evaluations, and non-startup scalar prefixes described above were executed by this reviewer.

## Reviewed snapshots

- [FINITE_PRICE.md](FINITE_PRICE.md): `366f01809f8739ad554f3442fedb3f14451c269c7fa8532c2a1e6b22a7bf80f3`
- [verify_cap4048.py](verify_cap4048.py): `2b843c3eae859c4be449737c72bd5614ff2cb13d3f00f27d9bb9557f11f9a8ef`
- [verify_cap4049.py](verify_cap4049.py): `7f5a98bd6452bca4ca422e2f3314129cac529c5029dfb2e05daca3c1af3dadfd`
- [verify_finite_price.py](verify_finite_price.py): `f5eb31bb6b375af1d13418ae117c35b4387768543c3bee5fd28b2649b899a9a5`
- [verify_local_price.py](verify_local_price.py): `0dd8572ff142c8bc8809d26094a8a0e912fd9046ad573a74c658e6660bcd39fd`
- [local_cut.py](local_cut.py): `c5acc377eeb95ed224fce4008c6b073817490f467266387e0f821290258895bd`
- Baseline [COUPLED_PRICE.md](COUPLED_PRICE.md): `8ae6c9b2a027b1c5ad87ef421eb98c807da1f48b0707a90e49a7f6d1f5d0bb5a`
