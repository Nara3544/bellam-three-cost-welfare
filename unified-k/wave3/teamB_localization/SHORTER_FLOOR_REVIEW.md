# Independent review of SHORTER_FLOOR, narrow_bins, verify_144, DENSITY_PRICE, density_price

## Verdict

No blocking mathematical error found in the arithmetic identities checked
(the upper-numerator bound, the 1.55 inverse-square bound, the DENSITY_PRICE
gain inequality, both triangle constants, and the 3150-case count). One
blocking documentation/implementation mismatch found: the projected error
values for bands 24, 29, 30 in SHORTER_FLOOR.md (and identically in
DENSITY_PRICE.md for the 139–143 trial) exceed the values hardcoded in
verify_144.py (and verify_139.py) by exactly .03, .03, .01 respectively,
while bands 32 and 36 match exactly. This must be resolved before the
documented margins can be trusted. Four nonblocking objections remain:
the narrow_bins sentinel assumption is undocumented, the refine() loop
accepts p=0 without a root test, the two code paths use different
thresholds for the same error reduction, and the density_price Python/C++
numerators use different variables.

This was an analytic and static-generation review, not a replay. Cited
imports (verify_mean_gap.py, adaptive_bins.py, interior_tangent.py,
tangent_cut.py, verify_cubic_chord.py) were accepted as assumptions as
requested; the full dependency chain was not re-proved. No git mutations
or further delegates were used.

## Files reviewed

- [SHORTER_FLOOR.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/SHORTER_FLOOR.md)
- [narrow_bins.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/narrow_bins.py)
- [verify_144.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_144.py)
- [DENSITY_PRICE.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/DENSITY_PRICE.md)
- [density_price.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/density_price.py)

Supporting context read: ADAPTIVE_BINS.md, ADAPTIVE_BINS_REVIEW.md,
verify_139.py, verify_density_price.py.

## Findings

### 1. Arithmetic claims in SHORTER_FLOOR.md verified

The upper-numerator bound
`1+2.4+(12·2.4−20)/9+.0625 = 4.440278 < 4.481070 = 1.11·4.037` holds.
The second-harmonic bound
`.78+.08·7/27 = 0.80074074`, inverse square `1.559610 > 1.55`, holds.
The parameter replacements in
[verify_144.py:7-23](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_144.py:7)
match the MD exactly for n=149, 143 chord steps, e=.025, κ=4.063,
B=5.063, shifts .06875/.0688 and .0625, legacy .075, sub-20 .107,
sub-24 .0653, r_lo≥.0197 reduction .0642, and coarse length .133.

### 2. DENSITY_PRICE.md gain inequality verified

The RHS of the gain bound simplifies algebraically:

    −v/(1+a) + (av−v²/2)/(1+a)² = −v(1+v/2)/(1+a)² ≤ 0

for all a,v ≥ 0 (confirmed on a sample grid). Since
`log(1+v) − 2v/(2+v) ≥ 0` by the atanh series, the inequality

    log(1+v) − v/(1+a) − (av−v²/2)/(1+a)² ≥ [2v/(2+v) − 2v/(1+a)]₊

holds in both branches (when the RHS bracket is positive, the difference
reduces to LHS ≥ negative number; when nonpositive, it is the stated
nonnegativity). The fixed-point rounding directions in
[density_price.py:5-20](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/density_price.py:5)
are conservative: `dd` for the first fraction (down), `du` for the second
(up), `max(0, …)` for the positive part, `md`/`mu`/`dd` for the final
S/A-weighted division (all lower-bound directions). The clip at .85
replaces the older .69 as documented.

### 3. Triangle constants and case count verified

Both exact triangle constants in
[verify_density_price.py:16-19](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_density_price.py:16)
hold: `(0.78+0.16·8/63)²·1.55 = 0.992787 < 1` (λ=.58, f≤.16) and
`(0.78+0.08·7/27)²·1.55 = 0.993838 < 1` (λ=.64, f≤.08). The rational
case count in the test loops is exactly 3150, matching
[DENSITY_PRICE.md:40](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/DENSITY_PRICE.md:40).

### 4. Projected error values: MD vs code mismatch (blocking)

[SHORTER_FLOOR.md:20-23](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/SHORTER_FLOOR.md:20)
states total projected errors `.06719, .07643, .06281, .05423, .04554`.
[verify_144.py:10](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_144.py:10)
hardcodes `3719, 4643, 5281, 5423, 4554` (i.e. `.03719, .04643, .05281,
.05423, .04554`). The first three differ by exactly `.03, .03, .01`;
bands 32 and 36 match exactly. The reduced values `.04732` and `.02637`
match the code's `4732` and `2637`.

The identical pattern appears in the 139–143 trial:
[DENSITY_PRICE.md:55-57](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/DENSITY_PRICE.md:55)
states `.06935, .07896, .06542, .05693, .04842` while
[verify_139.py:10](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_139.py:10)
hardcodes `3935, 4896, 5542, 5693, 4842` — again off by `.03, .03, .01`
on the first three bands, exact match on the last two.

This systematic pattern across two independent configurations suggests
either (a) the MD numbers include an error component added elsewhere in
the pipeline that is not visible in the replacement tables, or (b) the
MD numbers are wrong for the first three bands. If (a), the additional
component and where it is applied must be documented. If (b), the MD
must be corrected. Until resolved, the documented minimum margin
(217164 trillionths for 144–149, 603915 for 139–143) cannot be
independently confirmed from the static code.

### 5. narrow_bins.py transformation logic

[narrow_bins.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/narrow_bins.py)
duplicates the `if lam>=…` block, producing a `narrow` variant (λ=.64,
bins extended through .64, 1−λ=.36, f-bound halved .16→.08) placed
before the `basic` variant (guarded with `lam!=640000000`). The tail
sentinel `lam==580000000` becomes `lam>=580000000`. The bin extension
`.56-.58` → `.56-.58, .58-.60, .60-.62, .62-.64` matches SHORTER_FLOOR's
"Extend the .02 bins through .64." The 1−λ change `.42` → `.36` matches
"use 1−λ=.36 in both gain and debit."

## Objections

### O1 (blocking): projected error mismatch between MD and code

See Finding 4. The .03/.03/.01 discrepancies on bands 24/29/30 in both
SHORTER_FLOOR.md vs verify_144.py and DENSITY_PRICE.md vs verify_139.py
must be explained or corrected.

### O2 (nonblocking): narrow_bins assumes λ takes only sentinel values

The transformation is correct only if λ is always exactly .58 or .64.
Under that assumption `lam>=580000000` acts as `lam==.58`, the guard
`lam!=640000000` cleanly separates the two blocks, and `lam>=580000000`
in the tail covers both sentinels. If λ could take any other value
(e.g. .60), both `narrow` (λ≥.64) and `basic` (λ≠.64 ∧ λ≥.58) would run
for λ>.64, and neither would run for λ∈(.58,.64). This assumption is
not documented in narrow_bins.py, SHORTER_FLOOR.md, or ADAPTIVE_BINS.md,
and no assert enforces it.

### O3 (nonblocking): narrow_bins fragile replacements without count asserts

Several replacements lack count assertions:
- `basic.replace('if lam>=','if lam!=640000000 and lam>=')` — replaces
  ALL occurrences; if the block contains nested `if lam>=` conditions,
  all are guarded, which may over-apply.
- `narrow.replace('(560000000,640000000)', …)` — no assert that the
  pattern was found; only the downstream `'620000000' in narrow` check
  partially covers this.
- `assert narrow.count('360000000')>=3` implicitly requires
  `dd(640000000,420000000)` to appear at least twice after the regex
  (or another unlisted source of `360000000`); this structural
  requirement is undocumented.

### O4 (nonblocking): refine() accepts p=0 without root verification

In [verify_144.py:77-88](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_144.py:77),
the `while p:` loop decrements p by 0.01% per iteration until
`env['root'](low,t,p)` succeeds. If all positive p fail, p reaches 0
and the loop exits; `[t,x,0]` is appended without ever calling
`env['root'](low,t,0)`. If p=0 is not trivially valid, this is a
soundness hole. SHORTER_FLOOR.md's caveat "These scalar results alone
do not exclude inactive sellers" suggests this may be a known limitation,
but the code does not document it at the loop site.

### O5 (nonblocking): two different thresholds for the same error reduction

The Python dict path uses `L>=31*Q` and `L>=33*Q`
([verify_144.py:126-129](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_144.py:126))
for the [31,32] and [33,36] error reductions. The C++/alternative path
uses `md(p,U+k)>=30*U` and `md(p,U+k)>=32*U`
([verify_144.py:136-137](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_144.py:136)).
These reference different numbers (31/33 vs 30/32) for what the MD
describes as the same reduction. They may be equivalent under the
relationship between p, U, k, and L, but the equivalence is not
demonstrated in either file.

### O6 (nonblocking): bonus `spare` computed before original slope reduction

In the bonus insertion at
[verify_144.py:49-63](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_144.py:49),
`spare=max(0,box_w-slope)` is computed before the original
`slope-=md(dd(min(a,box_x),P),max(0,box_w-slope))` line. The bonus then
uses this pre-reduction `spare` to compute additional savings. If the
intent was to use post-reduction spare capacity, this overestimates the
available spare and could make the bonus non-conservative. The ordering
may be intentional but is undocumented.

### O7 (nonblocking): density_price Python/C++ numerator variables differ

[density_price.py:10](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/density_price.py:10)
Python uses `md(band[0]*U,area)`; the C++ path uses `md(u.Slo*U,area)`.
These must represent the same quantity S in their respective source
contexts. In [verify_density_price.py:33](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_density_price.py:33),
the test mock sets `band=(24,29)` making `band[0]=24`, which does not
obviously correspond to S≈4.037. Either the test mock does not
faithfully represent the real `band[0]`, or the Python and C++ paths
compute different numerators. The equivalence should be documented.

### O8 (nonblocking): unasserted replacement `"+'67'"` → `"+'66'"`

[verify_144.py:110](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_144.py:110)
replaces `"+'67'"` with `"+'66'"` without a count assert. If this pattern
appears multiple times or in an unexpected context, the substitution
could be incorrect. All other replacements in the same block have
explicit count asserts; this one does not.

## Replay-dependent claims not independently confirmed

Per the no-lengthy-replay instruction, I did not run verify_144.py,
verify_139.py, or verify_density_price.py. Consequently I do not
independently confirm: the chord excess 4357780 trillionths, minimum
projected margin 217164 trillionths, the nine C++ box counts
`6463 9385 1329249 944611 266749 116705 11853 14117 16731`, the 139–143
chord excess 35068508 and margin 603915, the depth-48 rejection of the
one-trial inconclusive point, or successful exit statuses. The 534-record
/ 144024-cell structural counts are consistent with the ADAPTIVE_BINS
review's independent structural check.

## Reviewed snapshots

- SHORTER_FLOOR.md: `f5e58080d1e6095d0497d53c4c60c3aec9e71a34f465b7af9fb7d4b477c39489`
- narrow_bins.py: `bffeb94c8148a1f9e1c2d16b9d74d197621ac07e141346ed4abec61c882c624b`
- verify_144.py: `7f9e17746c07e33976a6d4f431edade750e3e96ce8f4f927e678fedeaee1183e`
- DENSITY_PRICE.md: `6f0cb09989e7e7c5419d098398e77a8ff98d855cc097a015df869fdeb912ccd3`
- density_price.py: `5114f234558b38db97651ca93363e8fe8b5b96f57864625a2fc51e27dffb0c28`
