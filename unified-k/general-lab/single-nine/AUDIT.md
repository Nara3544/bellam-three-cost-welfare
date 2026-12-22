# Adversarial audit: one inactive positive rank at k=9

## Verdict

**Conditional pass, with one proof-scope documentation gap and two lower-severity verification/provenance caveats.** I found no incorrect `N=7` conversion, missing closed-`t` seam, reversed cap direction, tie-square coefficient error, or arithmetic error in the adapted checkers. The three unmodified directed replays pass with the recorded counts.

The exactly-one-inactive branch `l=1` is supported **conditionally** on the stated attainment, feasible-witness/strict-decrease cap, `INACTIVE_BYPASS`/`INACTIVE_STATIONARY`, `LIVE_BLOCK`, and tree-stationarity hypotheses. The weighted tie citation needs the activation-independent proof in Finding 1 below: `TERMINAL_GLOBAL`'s count-free status alone does not transfer its block argument out of its full-activation context. That direct proof covers the previously ambiguous case `Y_2<Y_1=Y_3`; I found no uncovered tie subcase or numerical counterexample.

This is not full activation. The `l=2` and `l=0` branches, the unrestricted active-to-diagonal reduction, the global diagonal minimum, and sharp `gamma_9` remain open.

## Audited versions and executed checks

Audited [README.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/single-nine/README.md), SHA-256 `391b015f6723cdb6861074450790d8690ce1f1a4653f54a231315bec894ac0ce`, and all three C++ checkers plus the three Python scripts. Adapted C++ hashes match the README:

| Source | SHA-256 |
| --- | --- |
| `verify_strict.cpp` | `299f165892f744ae5fccb563a7c8f6065e3e87330ebda759a62d491523f04465` |
| `verify_shared.cpp` | `02f0f40e135a8627dbc2ac470f3794c9cb625d1b2da331181fc258497a17c2c5` |
| `verify_weighted.cpp` | `9a12e73dc30fc1f1f2dc5f997ef94dbf5876166aa1c40188a2231bb938702ba9` |

Environment: Apple clang 21.0.0, arm64, Python 3.9.6. Flags were `-std=c++17 -O3 -ffp-contract=off -fno-fast-math`, with `-DDIRECTED_REPLAY` for directed runs.

I ran the following without writing into the project:

* `python3 -B verify_constants.py`: all source-diff, cap, finite-constant, series/tie, and coverage checks passed.
* `python3 -B verify_case_split.py`: `2059` shared, `128` strict, and `2059` bypass patterns passed.
* `python3 -B verify_penalty.py`: `PASS 16384`.
* Independent exact-rational arithmetic checks, including the cap-derived lower `c` margin that the script omits (see Finding 3).
* Fresh directed builds in temporary directories:

| Checker | Independent directed result | Recorded padded log |
| --- | ---: | ---: |
| strict | `PASS 296035` | `PASS 296035` |
| shared | `PASS 250356` | `PASS 250356` |
| weighted | `PASS 28133675` | `PASS 28133675` |

The recorded logs contain no failure or `UNRESOLVED` marker. I inspected but did not independently rerun the padded binaries. Temporary sources and binaries were removed. As the README discloses, these runs do not certify the host's FTZ/DAZ control state and are not exact-rational or Lean proofs.

An additional temporary directed variant with only the weighted `bonus` replaced by zero did **not** terminate within 300 seconds. That experiment is inconclusive and is not used as evidence either for or against the tie premise.

## Finding 1: the weighted tie citation is under-scoped, although the needed lemma is true

[README.md:247](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/single-nine/README.md:247) says that the count-free `TERMINAL_GLOBAL` block argument supplies the first-suffix-child tie premise. However, [TERMINAL_GLOBAL.md:3](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/TERMINAL_GLOBAL.md:3) explicitly assumes `n(theta_1(1))>0`; its opening defines and invokes full high activation. In the `l=1` branch the first high branch is inactive. “No finite-`N` constant” does not itself prove “valid without full activation.” The later root-mass paragraph also says “all first-level children are present,” which is not available in this branch.

This matters because the parent [WEIGHTED_REVIEW.md:264](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/WEIGHTED_REVIEW.md:264) labeled tie-premise coverage potentially blocking. The finite pattern script does not remove that objection: it applies the cutoff formula rather than deriving it from buyer optimization.

**Direct resolution.** The required cutoff identity can be proved without any activation assumption. Assume a shared maximum and let `l*` be the first later rank with

`Y_{l*}=Y_1=max_{i>1}Y_i`.

Use `Y_i=F_i(1-c_i)/q`, ordered costs `0<c_1<c_2<...`, and adverse lower-acceptance ties.

1. At reserve `R=c_1`, the rank-one/reserve bid has acceptance `F_1` and profit `(1-c_1)F_1=qY_1`. The later `l*` bid has acceptance `F_{l*}` and profit `(1-c_{l*})F_{l*}=qY_{l*}=qY_1`. The profits tie and `F_1<F_{l*}`, so adverse ties select the rank-one bid. Rank 2 is missed at `c_1`.
2. For every `R` with `c_1<R<c_2`, the rank-one bid is infeasible. The reserve bid has acceptance `F_1` and profit `(1-R)F_1<qY_1`, while the feasible later `l*` bid still earns `qY_1`. Opting out earns zero. Every feasible seller-cost bid is at least `c_2`; since `l*` maximizes later profit, every optimizer is a maximum-profit seller bid and trades rank 2. Thus no reserve in `(c_1,c_2)` misses rank 2.
3. Missed reserves form an initial interval. Steps 1 and 2 therefore give `theta_2(1)=c_1` exactly. The same comparison for the whole second record block gives cutoff `c_1` through `l*`, even when `Y_2<Y_1=Y_{l*}`.
4. Ordered costs give `E(c_1)=q c_1`: the zero-cost term is `q c_1`, the rank-one term is zero, and every later positive-part term vanishes. Hence `E(c_1)/(qY_1)=c_1/Y_1`, the normalized denominator called `R` in the checkers. The parent's strict envelope increase then supplies selection of the first suffix child at `c_1`.

No step uses `n(theta_1(1))>0` or full activation. Thus the mathematical premise is sound, but the README should contain this direct argument or cite an explicitly activation-independent lemma; its current citation alone does not close the parent objection.

## Finding 2: provenance hashes are printed, not enforced; two mathematical parent notes differ from their reviewed versions

[verify_constants.py:101](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/single-nine/verify_constants.py:101) computes and prints current parent and adapted hashes but never compares them with pinned expected values. Consequently the byte reconstruction detects an adapted-only edit relative to the **current** parent, but would not detect a coordinated parent/adapted edit or enforce the hashes named in [README.md:86](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/single-nine/README.md:86).

I manually compared the current files with the recorded reviews:

| Parent file | Current status versus recorded review |
| --- | --- |
| `verify_strict.cpp` | Match: `a5a24f2a9bab08bd9f38b89812602268441ad1d0b2f0927b7a7896ce0e1ae578` |
| `verify_shared.cpp` | Match: `ecbe656556a33d8bc7f30913c8328c3c26e0d75baa80f003efa9daf1e95781f2` |
| `verify_weighted.cpp` | Match: `005135d3c9c93d36059f58867bfbb49ae3e579a84e04bfc7e867df92982f7c50` |
| `SHARED_RECORD.md` | Match: `b69f46c6c7612c975174cc0f3e345e0e7bfb7bb0d2dd6ef9cc1ee937ec4bc902` |
| `FINITE_GAIN.md` | Match: `62191c7096cacb5e2b0c9c0ea4943888a8ce74a71c91bdfd5d03be8de7d8c78e` |
| `STRICT_RECORD.md` | **Differs:** current `58886b613d06c1293b13f37dfbf43eb7c24deed9b77a5fe31319f61d167aef5a`; reviewed `57d53d583c3b9dd5a34dad6c52cd7add00678f006c158434ff3957a9dc3dde71` |
| `WEIGHTED_PENALTY.md` | **Differs:** current `c62aca289e6f19bdf8073dc1436af96f2f3ed4de1951ca4a11947ff4a0dc8cd2`; reviewed `f0f3005d5d54769686e877239288b1932d92232a3528921cdd652d01e5339a08` |

There is no present hidden C++ change: all three current parent code hashes match. But earlier “no objection” verdicts cannot automatically be transferred to the two changed mathematical-note versions. This is an audit-trail caveat, not evidence that those edits are unsound. The tie-relevant argument is independently addressed in Finding 1; all other inherited analytic dependencies remain external as the README states.

## Finding 3: two script-coverage limitations should not be mistaken for independent proof

* [README.md:86](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/single-nine/README.md:86) says `verify_constants.py` checks the exact arithmetic below, but the script has no assertion for the displayed cap-derived identity `(9/40)^2/(2K_+)=375/66392>1/200` at [README.md:128](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/single-nine/README.md:128). I checked it independently: `375/66392=0.005648270876009158...>0.005=1/200`, and `1/256<1/200`, so the arithmetic and box containment are correct. The omission is in automated coverage, not in the mathematics.
* [verify_case_split.py:48](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/single-nine/verify_case_split.py:48) evaluates the asserted block-cutoff formula, and line 52 assigns `E_c1=q*c_1` rather than computing it from a cost vector. The exhaustive patterns are useful regressions, exactly as the README's disclaimer says, but they do not independently prove the cutoff, activation scope, or denominator identity.

## `N=7` conversions and arithmetic

At `k=9`, there are `m=k-1=8` positive ranks. Exactly one inactive prefix rank leaves `N=m-1=k-2=7` live suffix hazards. The adaptations use that count consistently.

* **Strict:** no finite-`N` substitution is required. The inherited bounds use `S<=t`, pair coefficient at most `1`, first-level pair coefficient at most `1/2`, and `L<=t`; at `N=7` the sharper values `S<=L<=t`, `alpha=5/6<=1`, and `3/7<=1/2` only make those older relaxations conservative. The cap is the sole mathematical source replacement.
* **Shared:** `S<=7(1-exp(-t/7))<=L=t-t^2/14+t^3/294`. After the positive cubic term, alternating-term ratios are at most `t/(4N)<=9/448<1`, so `L` is an upper bound. The initial deficit correction is exactly `t-L`. The code specializations are `alpha=(N-2)/(N-1)=5/6`, second gain coefficient `(N-2)/(4N)=5/28`, first-level pair term `(N-1)/(2N)=3/7`, rectangle correction `I^2/(2N)=I^2/14`, and rectangle/AM-GM count `7`.
* **Weighted finite gain:** independent recurrence evaluation gives `c_3=1/16`, `c_4=4/39`, `c_5=351/2720`, `c_6=544/3685`, and `c_7=92125/571056`, with positive recurrence denominators and `c_n<=h_n/2`. Maclaurin gives `D_7=binom(7,3)/7^3=35/343=5/49`. These are exactly the source constants in `G<=L+c_7D_7L^3/(c_7R+D_7L)`.
* **Tie square:** on the closed central interval, `exp(-t/7)>=1-t/7>=211/224>9/10`. Therefore `A=9N/(20(N-1))=21/40` and `1/(4A)=10/21=5(N-1)/(9N)`, matching the negative `bonus` coefficient. The optional lambda cap is `a/(N-1)=a/6`.
* **Cap and boxes:** exact checks confirm `K_+=448146/100000`, the quoted cap differences and transforms, `uy<=0.652500576<1`, `K_+^2/(2(9/40))=44.629963848<128`, `K_+(9/16)=2.52082125<3`, and the lower-`c` margin above. The actual witness tree and strict-decrease theorem were not rerun; the cap remains a cited upper-bound dependency, not an identification of actual nine-cost odds.

The 1500 seeded rational falsification trials are diagnostics only; the recurrence, Maclaurin, Cauchy, and alternating-series arguments above are the actual justification.

## Closed `t` seams and coordinate coverage

The implemented intervals are exactly:

* strict: `[7/32,9/16]`;
* shared: `[7/32,45/128]` and `[13/32,9/16]`;
* weighted: `[45/128,13/32]`.

Their union is the whole closed outer box, with overlap at `45/128` and `13/32`; there is no open seam gap. Overlap is sound because each checker excludes its own closed box under its own hypothesis. The inherited actual range `(9/40,14/25)` lies strictly inside `[7/32,9/16]`.

Independent exact comparisons also confirm `[1/256,1/8]` contains the reviewed `(1/200,3/25)`, `[0,17/64]` contains `[0,13/50)`, `H<44.629963848<128`, and `yy<=2.52082125<3`. These are conservative computational boxes; containment of the reviewed actual ranges remains an inherited analytic premise, not something established by a PASS alone.

## Why the case split excludes only `l=1`

Under `LIVE_BLOCK`, inactive ranks form the first raw record block. For an inactive first branch:

* `Y_1>max_{i>1}Y_i` is the strict first-record case, excluded by STRICT over the full outer `t` box.
* `Y_1=max_{i>1}Y_i` is the shared-maximum case. SHARED excludes the two outer ranges and WEIGHTED excludes the closed central range; Finding 1's direct proof supplies the weighted tie premise throughout, including `Y_2<Y_1=Y_3`.
* `Y_1<max_{i>1}Y_i` makes the first record block end at rank at least 2, so it is not exactly one inactive rank.

These relations are exhaustive. A fully active first branch (`l=0`) and a first block of length two (`l=2`) are separate branches and are not excluded by this experiment.

## Meaning of the `a_8` caveat

The open band `0.090<a_8<0.248` concerns the **eighth hazard of the fully active, ordered nine-cost diagonal family**, outside the certified local isolation neighborhood. It is not the inactive-rank index, the live suffix count `N=7`, or a missing `t` interval. It therefore does not contradict the conditional `l=1` exclusion.

It does prevent this work from identifying the global diagonal minimum or sharp unrestricted `gamma_9`. Together with the open `l=2` branch, the separate `l=0` reduction, and the cited attainment/cap/stationarity dependencies, it confirms that the README's limited scope is necessary.

## Recommended follow-up (not performed)

1. Put the direct activation-independent cutoff proof from Finding 1 into the README or cite a lemma with explicitly matching hypotheses.
2. Pin and assert the reviewed parent and adapted hashes in `verify_constants.py`; record hashes for the mathematical parent notes as well as the C++ files.
3. Add the missing exact assertion for `375/66392>1/200` and make clear that the finite case patterns are regression tests only.

No project file other than this `AUDIT.md` was written; no git command or further delegation was used.
