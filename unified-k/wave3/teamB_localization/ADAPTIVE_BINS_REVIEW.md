# Independent review of ADAPTIVE_BINS

## Verdict

No blocking mathematical or generated-code error found in the actual dual
parameter, the sharper triangle bound, the normalized debit, or the normalized
mass test. The fixed-point directions are conservative in the generated paths
checked here. Two nonblocking documentation/implementation objections remain:
the empty-first-bin statement is not implemented literally, and the generated
verifier's change from four to ten tangent iterations is not documented in
ADAPTIVE_BINS.md.

This was an analytic and static-generation review, not a replay. Cited imports
and inherited hypotheses were accepted as requested; the full dependency chain
was not re-proved. No git mutations or further delegates were used.

## Files reviewed

- [ADAPTIVE_BINS.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/ADAPTIVE_BINS.md)
- [adaptive_bins.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/adaptive_bins.py)
- [verify_150.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_150.py)

The source templates and proof notes needed to check the transformations were
read as supporting context, including DUAL_GAP, HARMONIC, OVERLAP,
COUPLED_PRICE, WINDOW, verify_mean_gap.py, tangent_cut.py, and the two startup
templates.

## Findings

### 1. Actual dual parameter and bins

[ADAPTIVE_BINS.md:14-37](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/ADAPTIVE_BINS.md:14)
and [adaptive_bins.py:2-20](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/adaptive_bins.py:2)
implement lambda=29/50, rather than merely relabelling the old lambda=.55
trial. The generated trial uses `dd(580000000,420000000)` for
lambda/(1-lambda), the bin sentinel and successful assignment use 580000000,
and the post-trial conditional selects the 1.55 factor only at that sentinel.
The emitted bins are `(lam,.20)`, then `.20-.22` through `.56-.58` in both
Python and C++.

For `t=j*/(a-j*)`, the identity

    (1+t)^2 j* - t^2 a = a j*/(a-j*)

and `1/(1+t)=1-j*/a` are exact. The helper `du(x,y)` is ceiling division on
the fixed-point grid, so `U-du(trial,budget)` is the grid floor of
`U*(1-trial/budget)`, hence a lower bound on the exact complement. The guard
`trial<budget` makes the chosen parameter nonnegative and the denominator
positive. Using this rounded-down complement in the bin test only makes the
test stricter; it does not assume that a lower bound on the true j* lower-
bounds its complement.

The bin arithmetic has the required directions: `length` is an upper `d`,
`vlow` a lower `v`, `du(length,vlow)` an upper `d/v`, the left side is rounded
down, and the right side is rounded up. Thus a failed comparison safely
retains OVERLAP. Exact rational checks of the dual identity and complement
rounding passed 10,000 deterministic-seed cases.

### 2. Triangle geometry and the 1.55 factor

For lambda=29/50, `c=(1-lambda)/lambda=21/29` and

    (1/c-1)/3 = 8/63.

With `b<=39/50` and `h<=f<=4/25`, the mean-denominator bound in
[ADAPTIVE_BINS.md:3-12](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/ADAPTIVE_BINS.md:3)
is exactly

    39/50 + (4/25)(8/63) = 2521/3150 = 0.800317460317... .

Its inverse square is `9922500/6355441 = 1.561260658387...`, which is strictly
greater than `31/20`; the cross-multiplied difference is 1,431,329. The
AM-GM/Jensen step is consistent with `E[u]=h/(3c)` and `E[T]=2h/3`: the mean
of `(b+u + (b+u-T))/2` is `b+h/(3c)-h/3`. The support condition
`lambda*z<=Z+eD` follows by summing the individual deficits, as stated.

The generated code applies the same 1.55 factor to the squared triangle
increment and to the linear deficit charge. The latter uses the same fixed
rounded-down `f` on both sides of the compensation argument, so the charge
being compensated is the same rounded quantity used in the triangle lower
bound.

### 3. Normalized debit

In the cited COUPLED_PRICE coordinates, `C=(S+K)y`, `z=Jy`, and `1-b=py`.
Therefore

    (z-C/B)/(1-b) = [J-(S+K)/B]/p.

The transformation in [adaptive_bins.py:22-37](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/adaptive_bins.py:22)
changes the generated debit to the clamped lower numerator and changes its
division to `dd(debit,P)`, where `P` is upper `p`. The lower `J`, upper `S`
and fixed upper `kappa` in `B=1+kappa` make the numerator a lower bound;
division by upper `p` keeps the debit lower and the hazard budget upper.
This is the exact cancellation claimed in
[ADAPTIVE_BINS.md:56-63](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/ADAPTIVE_BINS.md:56),
not an additional approximation using separately bounded `y` and `b`.

### 4. Normalized mass

The mass application has `1-mu=(1+p+L)y=(S-J)y`, so its atanh argument is

    z/(2(1-mu)+z) = J/(2S-J).

On a valid surviving configuration `J<S`. The generated `rawJ` is a clamped
lower `J`; `if rawJ>=S` rejects precisely when lower `J` is at least upper
`S`, which is incompatible with that necessary inequality. Otherwise
`dd(rawJ,2*S-rawJ)` uses lower `J` and upper `S` in the monotone directions
and is a lower argument. Taking the maximum with the previous lower argument
is safe. The finite AM-GM correction remains applicable: the score-budget
correction is independent of the debit rewrite, and the mass correction is
monotone after the maximum. Direct rational identity checks passed 1,000
cases.

### 5. Generated code and constants

I performed an in-memory generation pass through `adapt`, `normalize`,
`finite`, and `scale`, without executing the verification replay. The final
generated C++ translation unit passed `clang++ -std=c++17 -fsyntax-only`; the
final generated Python translation unit passed `compile()` parsing. The
emitted Python and C++ contain the same adaptive trial, normalized debit, and
normalized mass formulas.

The emitted textual constants match the parameter section: `n=156`, 149 chord
steps, `e=.024`, `kappa=4.062`, `B=5.062`, local denominator `4.037*4.061`,
shift allowances `.066` and `.060`, legacy `.072`, and the stated sub-24 and
projected-error branches. A no-op-root structural stub around `refine()`
produced 534 records and 144024 cells, with no `k` index, row-order, or mesh
boundary violations. This checks structure only, not the proof margins.

## Objections

### O1 (nonblocking): the empty first bin is not actually skipped

[ADAPTIVE_BINS.md:31-35](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/ADAPTIVE_BINS.md:31)
says that when the starting floor exceeds `.20`, the first check is redundant
and the remaining bins cover all necessary scores. However
[adaptive_bins.py:6-7](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/adaptive_bins.py:6)
always emits `(lam,200000000)`, and the generated C++ loop always executes
that first iteration. If `lam>.20`, this is a reversed/empty bin and its
arbitrary test can still set `good=False`.

This is conservative, not a soundness hole: failure retains OVERLAP, and the
later bins still cover scores above `.20` when the trial succeeds. It can,
however, unnecessarily disable the adaptive improvement and contradicts the
literal redundancy claim. Skip the first iteration when `lam>=high`, or narrow
the documentation to say that an empty-bin failure merely falls back.

### O2 (nonblocking): ten tangent iterations are undocumented here

[verify_150.py:151-153](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_150.py:151)
rewrites `ix<4` to `ix<10` and `range(4)` to `range(10)`. The parameter
discussion in [ADAPTIVE_BINS.md:39-52](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/ADAPTIVE_BINS.md:39)
does not mention this generated-code change or its justification. The next
window's LOCAL_DENOMINATOR note explicitly describes ten iterations as
independent valid lower bounds; ADAPTIVE_BINS should state the same inherited
justification or identify where it is established. This is a documentation
gap, not a demonstrated inequality error.

## Replay-dependent claims not independently confirmed

Per the no-lengthy-replay instruction, I did not run `verify_150.py` in either
mode. Consequently I do not independently confirm the chord excess `7130150`
trillionths, minimum projected margin `109647` trillionths, the nine C++ box
counts `6163 8959 1224811 695397 159417 57067 11989 14349 17015`, successful
exit statuses, or paired C++/Python agreement in
[ADAPTIVE_BINS.md:74-82](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/ADAPTIVE_BINS.md:74).
The 534-record/144024-cell counts were checked structurally as described
above; the margins and box counts were not.

## Reviewed snapshots

- ADAPTIVE_BINS.md: `68ab602d941e9f6e64054f669d833ab08553f3f3f269fa16185250cfc46b4e9c`
- adaptive_bins.py: `2fffa3101ff2bdc2bc163051c3c24aa604de28819eadab2bfb1ec36db8914eb5`
- verify_150.py: `d2d0f6cf6caf79fad7a613fa2fe4e56358d096da985abf65a9771e98ec5d4eac`
