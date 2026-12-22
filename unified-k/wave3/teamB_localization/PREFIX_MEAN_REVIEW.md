# Review of PREFIX_MEAN, verify_134, and prefix_mean

## Scope and method

Reviewed this snapshot:

- [verify_134.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_134.py), SHA-256 `9b67ef712982acfe8231b4d45635b99d70c29e13f3add62245692bc87c34c75a`.
- [PREFIX_MEAN.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/PREFIX_MEAN.md), SHA-256 `4aef605e4a7ea77d26be206b010601481fce5ec326c938fa66c24b447b6f0169`.
- [prefix_mean.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/prefix_mean.py), SHA-256 `6ad6f46ccd3d1356929588aa8d0a375e2fdeb379f0c894517e5094ff38c4bfb3`.

I traced the patch chain into `verify_cap4050.py`, `verify_tangent_price.py`, `verify_projected.py`, `startup_independent.py`, and `startup_check.cpp`; generated both startup sources in memory and stopped before their replays; statically simulated the refined mesh; and ran only the short global and band mass checkers. The generated Python parsed successfully, and the generated C++ passed `clang++ -std=c++17 -fsyntax-only`. I did not run the projected verification, chord witness, either startup integral, `verify_upper407.py`, or `replay_activation.py`. No git mutations or delegation.

## Verdict

I found no blocking implementation or derivation error in the current snapshot. The note explicitly defines T and E with the required upper-bound direction. The prefix update, mass-floor availability, n=143 substitutions, generated split boundaries, total-versus-addition accounting, and Python/C++ error scope are consistent. There is one residual supersession/documentation objection (O1), and important runtime claims that this review did not reproduce (O2).

## Findings

### 1. Prefix-mean update: implementation directions are sound

[PREFIX_MEAN.md:9-14](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/PREFIX_MEAN.md:9) states the required upper-bound direction explicitly. Writing E0 for the code's E, flow cancellation and H≥M give

    T ≤ J−H ≤ J−M ≤ J_hi−M = E0.

Thus E0 is an **upper** bound on T, which is the direction needed in

    R(1+M) ≤ κ x T/(1+x)² ≤ κ x E0/(1+x)².

[prefix_mean.py:5-20](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/prefix_mean.py:5) computes exactly `E0=mu(P,K)-l-low_mass`, rejects nonpositive E0, and uses that same upper bound in all six iterations. Keeping E0 fixed rather than subtracting a first-level W term only weakens the update; it does not invalidate it.

For a proven lower bound x0≤x, necessity gives

    x ≥ R(1+M)(1+x)²/(κE0)
      ≥ R(1+M)(1+x0)²/(κE0).

The implementation rounds R, M, and the numerator down with `md`, rounds κE0 up with `mu`, and rounds the quotient down with `dd`. Therefore every iterate remains a certified lower bound; no fixed-point or convergence assumption is needed. Rejecting x0>L also preserves the L≤1 domain of the enclosing cut.

For the new cost ceiling, the note's inactive-cost inequality rearranges to

    1−h(1+x0) ≥ (p+L−x0)y.

Using lower p,L,h and C=(S+K)y gives the displayed ceiling whenever the rounded-down denominator is positive. [prefix_mean.py:11-20](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/prefix_mean.py:11) guards `p+l>x0`, rounds `h0(1+x0)` down before subtracting it from one, and rounds the final product and quotient up with `mu` and `du`. Taking `min` with the old `c1` retains all earlier ceilings. The later tangent loop starts again at zero and has ten iterations, as [verify_134.py:190-192](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_134.py:190) requires.

Both generated variants contain one prefix block. Python's `return` and C++'s `return true` occur in their respective `prove` implementations and have the intended box-rejection semantics.

### 2. Mass floors are available before the prefix and harmonic cuts

In the generated Python startup source, the module-level band loop assigns `low_mass=1.43` for `24<=lo<30` and `1.2` otherwise before calling `prove`; the cut reads that global. In C++, `low_mass` has static storage and is assigned in the band loop before `prove`. Thus the prefix block does not depend on the later, box-refined `box_mass`, and the independent floor is available before HARMONIC in both languages.

I executed the two short scalar checks with the current κ=4.065, B=5.065, and A0=4.037 substitutions:

- Global floor: `PASS mass 177` (the H>1.2 check).
- [24,30] band floor: `PASS band mass 1213` (the M=1.43 check).

This confirms availability and the current scalar inequalities, not the longer length-floor or integral replays.

### 3. The n=143 updates reach both languages and the active runner

[verify_134.py:6](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_134.py:6) changes the three n sites from 226 to 143 and the four 2n sites from 452 to 286; [verify_134.py:26](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_134.py:26) also passes 143 to `finite_hazard.tighten` and installs `prefix_mean.improve` in both cut variants.

In the generated driver and cut sources I confirmed:

- `48*143`, `286*P`, and the `143*md(...)` chord/box term;
- harmonic tail divisors `2n=286` and `6n²=122694` in Python and C++;
- the finite j/j0 decrements with divisor 286;
- six prefix iterations followed by the separate ten-step tangent loop;
- no generated-driver `48*226`, `656*P`, `452*P`, `N=138`, or `n=138` leftovers.

`low_mass=143*U/100` is the independent mass floor M=1.43, distinct from the live-count parameter N=143. The active independent runner also maps case 134 to endpoint 143 and stem `134` in [replay_activation.py:10](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/replay_activation.py:10), then compares C++ and Python rows in [replay_activation.py:46-59](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/replay_activation.py:46).

### 4. Every generated split is on the refined mesh

Static simulation of [verify_134.py:55-99](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_134.py:55) against `projected.json.gz` produced 534 contiguous records and 144024 cells, covering 20 through 54 with positive widths. Every threshold below occurs as both a right endpoint of the preceding record and the left endpoint of the following record. This checks the boundary assertions without replaying root repair or margin verification.

All error numbers below are **totals** in units of 10⁻⁵. Each value applies from the stated threshold until the next threshold, using the record's exact left endpoint.

Band ending at 30; base total 6803 at L=29:

| Threshold L | Total from this record left endpoint |
|---|---:|
| 233/8 = 29.125 | 6704 |
| 234/8 = 29.25 | 6599 |
| 235/8 = 29.375 | 6489 |
| 236/8 = 29.5 | 6374 |
| 237/8 = 29.625 | 6254 |
| 238/8 = 29.75 | 6129 |
| 239/8 = 29.875 | 5999 |

Band ending at 32; base total 5963 at L=30:

| Threshold L | Total from this record left endpoint |
|---|---:|
| 122/4 = 30.5 | 5398 |
| 124/4 = 31 | 5290 |
| 125/4 = 31.25 | 4923 |
| 126/4 = 31.5 | 4538 |
| 127/4 = 31.75 | 4133 |

Band ending at 36; base total 5130 at L=32:

| Threshold L | Total from this record left endpoint |
|---|---:|
| 129/4 = 32.25 | 4680 |
| 130/4 = 32.5 | 4214 |
| 131/4 = 32.75 | 3731 |
| 132/4 = 33 | 3230 |
| 134/4 = 33.5 | 2174 |
| 136/4 = 34 | 1049 |

The sequences are decreasing, and the ascending generated conditionals leave the last reached threshold in force. No update is generated at 30.75, 33.25, or other unlisted quarters; the base or previous total remains in force there.

### 5. Total versus addition and Python/C++ scope are correct

For band 30, the original projected epsilon is 1000 in these units. [verify_134.py:136-142](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_134.py:136) therefore stores `total−1000` in the projection addition dictionary: base 5803 and split additions 5704, 5599, 5489, 5374, 5254, 5129, 4999. Adding the retained epsilon gives exactly the totals in the table. Bands 32 and 36 have zero original epsilon, so their dictionary entries are already totals and no subtraction is made.

The generated startup Python and C++ instead assign the absolute totals directly (`total*10000` in fixed point). Python moves the band-30 assignments outside the price-selection else-branch, so they change `err` only for the additional optional integral; the already-computed `chosen,chosenerr` primary comparison is unchanged. The 32/36 assignments remain inside that else-branch and update `chosenerr`. C++ declares a separate `optional_error`, initializes it from `u.error`, and uses it only in the optional integral. Its 32/36 `error` assignments are not overwritten because the later local-price branch executes only for `u.Slo<30`. This matches [PREFIX_MEAN.md:55-63](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/PREFIX_MEAN.md:55).

Finally, projected tests use `d*L>=b*Q`, while startup tests use `d*md(p,U+k)>=(b-d)*U`. Since S=1+p(1+k′), these are the same S threshold b/d. Rounding the startup product down can only delay a reduction, which is conservative. At a shared mesh endpoint, the record on the right uses the tighter total as documented.

## Objections and limitations

### O1 — Superseded entry points still give conflicting active-looking instructions

The intended 134–143 scope is explicit in [PREFIX_MEAN.md:50-65](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/PREFIX_MEAN.md:50), and the active replay mapping is correct. However:

- [LOCAL_DENSITY.md:20-30](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/LOCAL_DENSITY.md:20) still tells readers to run `verify_134.py` with N=138, the old two splits, and margin 1583675.
- [verify_139.py:1-7](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_139.py:1) still presents itself as the 139–143 test, with κ=4.064 and different errors, and its cut installation does not include `prefix_mean.improve`.

This does not change the generated `verify_134.py` certificate, and [PREFIX_MEAN.md:64-65](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/PREFIX_MEAN.md:64) says the separate 139 script is unnecessary. Nevertheless, direct readers or runners of the older files can select conflicting parameters. Mark those entry points superseded or add a pointer to the 134–143 note; the old N=138 instruction is particularly misleading.

### O2 — Complete runtime claims were not independently reproduced

[PREFIX_MEAN.md:46-48](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/PREFIX_MEAN.md:46) and [PREFIX_MEAN.md:67-81](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/PREFIX_MEAN.md:67) report margin 683700, chord excess 42845030, nine C++ box counts, 56910378 cells, maximum depth 53, complete startup coverage, and exclusion for 134–143. Per the no-long-replay instruction, I did not reproduce those results or the independent Python comparison.

The nine listed box counts do sum to the stated 2331067, and my static mesh counts agree with 534 records and 144024 cells. The two short mass checks and generated-source syntax checks passed as detailed above. Those checks are not a substitute for the full projected, chord, startup, `verify_upper407.py`, or `replay_activation.py 134` runs, so the complete exclusion claim remains unverified by this review.
