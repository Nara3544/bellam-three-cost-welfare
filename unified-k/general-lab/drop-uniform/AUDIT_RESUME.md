# Audit: resume.py and the pieced merge of slices 7–10

Scope of this audit: `resume.py`, the 256 checkpoints it produced for slices
7–10, and the merge of the original TRANSCRIPT slices 0–6 and 11–29 with
those checkpoints. Checked: exact closed tiling, build flags, code
equivalence, checkpoint/log consistency, merge arithmetic, and an
independent temp rerun of representative pieces. No git, no delegation; this
file is the only file written.

**Result: no correctness defect found.** The tiling is exact, the patch is a
pure 3-line insertion, the flags are equivalent, all 256 checkpoints are
present and internally consistent, and 18 independent rerun executions
reproduced the recorded counts exactly. The merged record closes all 30
slices at 14,639,550 outer nodes (mixed tree convention, see §6).

**State note.** During this audit another process updated the directory:
TRANSCRIPT.md/README.md/replay.py now record a monolithic slice 8 PASS
(267115; missing slices 9, 10), and COMPLETE.md/complete.py appeared,
documenting two record assemblies (unsplit 9,473,002; resumed 14,639,550).
This audit covers the resume.py/pieced assembly. All audited inputs were
re-verified unchanged at the end: `resume.py` SHA-256
`17bb4d64092205ab58e12a2657db655570cf6089f8707f5ecab042d0a752426a`,
source `a3b3b14556ee66da3d5c3b4a656a6efd78907c9ff17adfc16aaee580dcd5e97f`,
`resume.log` `886fda2dd3f5065f64609fe3d90c984bdc80fb093a638a63e13921bb922a4d43`,
checkpoints untouched (sums below re-confirmed).

## 1. Code equivalence (patch provenance)

- Original source SHA-256 matches the pin in TRANSCRIPT.md/replay.py. The
  file is valid UTF-8 with a single non-ASCII character (U+2212 in a line-68
  comment); under the UTF-8 locale, `read_text()` → stdin transmits
  byte-identical source, so the hash resume.py keys on equals the hash of
  the raw bytes.
- The anchor ` rec(x);printf("PASS` occurs exactly once (resume.py raises
  otherwise).
- **Independent re-derivation:** applying the patch with separately written
  code (replace the final ` rec(x);printf("PASS %d %lld\n",j,n);` line in
  `main`) yields SHA-256
  `dd6ad30e2aeb8b3fff855697eadef1d12ee3be437e4f33d2ba34d89a763a852c` —
  exactly the checkpoint directory name. The checkpoints were therefore
  produced by precisely this patched source.
- Diff original → patched: **3 added lines, 0 removed**, all inside `main`:

  ```cpp
  + int part;
  + if(scanf("%d",&part)!=1 || part<0 || part>=64)return 2;
  + x[0]={.125+(64*j+part)/1024.,.125+(64*j+part+1)/1024.};
  ```

  Everything else is byte-identical: `test`, `rec`, all interval-arithmetic
  helpers, both guards, argv parsing, the `x[1..3] = {0,4},{0,1},{0,128}`
  initializer, and the `PASS %d %lld` print. The source has no
  `__LINE__`/`__FILE__`/stdin dependence outside the patch.
- Semantics: each patched process runs `rec` on one piece root box
  (piece A-interval × [0,4] × [0,1] × [0,128]) with the unchanged
  recursion/tests, so a piece PASS certifies exclusion of its closed box
  exactly as a monolithic slice PASS certifies its slice box.
- Semantic differences with no observed effect:
  - The node guard `n>150000000` is per-process, hence per-piece in the
    patched binary (per-slice monolithically). Largest observed piece count
    is 28,823 — nowhere near the guard.
  - The PASS line prints the slice id `j` with the *piece* node count;
    resume.py sums the 64 pieces per slice.

## 2. Exact closed tiling

Mirrored the exact C++ expressions under IEEE binary64 round-to-nearest
(Python floats perform the identical operations): slice `j` =
 `[.125+j/16, .125+(j+1)/16]`; piece `(j,p)` =
 `[.125+(64j+p)/1024, .125+(64j+p+1)/1024]`.

All checks pass (0 failures over the full grid):

- Every one of the 1,920 piece boundaries (30×64) and all slice boundaries
  is an **exact** double — equal to its exact rational (divisions by 16 and
  1024 are exact power-of-two scalings; the additions are exact).
- `piece_hi(j,p) == piece_lo(j,p+1)` as doubles for all p; `piece_lo(j,0)`
  equals the original slice lower endpoint; `piece_hi(j,63)` equals the
  slice upper endpoint; `slice_hi(j) == slice_lo(j+1)`.
- Widths are exactly 2⁻¹⁰ (pieces) and 2⁻⁴ (slices); the global sequence is
  contiguous from 0.125 to 2.0 with strictly increasing lower endpoints.
- In exact rationals the closed union is `[1/8, 2]` with pairwise overlaps
  only at shared endpoints — the same closed-interval convention as the
  original slices.

Consequence: 64 piece PASSes ⟺ the slice box is excluded, and the merged 30
slices exactly tile the full cover box `[1/8,2]×[0,4]×[0,1]×[0,128]`.
Resumed band: slice 7 = [9/16, 5/8], 8 = [5/8, 11/16], 9 = [11/16, 3/4],
10 = [3/4, 13/16].

## 3. Flags and build

| Aspect | resume.py | TRANSCRIPT / replay.py | Verdict |
| --- | --- | --- | --- |
| Driver | `clang++` | `g++` | same inode (hardlinks), Apple clang 21.0.0 arm64 — nominal difference |
| Codegen flags | `-std=c++17 -O3 -fno-fast-math -ffp-contract=off` | identical | equivalent |
| Input | `-x c++ -` (stdin) | file path | byte-identical source transmitted (verified) |
| Self-checks | in source, run at every startup (`is_iec559`, `FLT_EVAL_METHOD==0`, `FE_TONEAREST`, gradual underflow, bit layout); failure → exit 2 → treated as UNRESOLVED | same | equivalent |

Empirical check: built both ways in a fresh temp dir (g++ from file;
clang++ from stdin) — all rerun counts identical across the two binaries
(§5). The source contains no time/clock/random/env APIs, so node counts are
a pure function of the inputs.

**Protocol deviation (benign):** resume.py runs the four slices
concurrently (`ThreadPoolExecutor(4)`), while TRANSCRIPT.md records a
single-core protocol ("exactly one slice process at a time"). This affects
wall time only — there is no time-dependent logic in the source, and
TRANSCRIPT.md itself notes node counts are deterministic under contention.
The concurrency of the pieced run is not documented in the run records
(recommendation 2, §7).

## 4. Checkpoints and log consistency

- Exactly 256 files, names exactly `{7,8,9,10}-{0..63}.txt`; none missing,
  none unexpected, no `.tmp` leftovers.
- Every file matches `PASS <j> <count>\n` with slice id equal to `j` and
  count > 0 (a piece root always visits ≥ 1 node, so positive is the right
  invariant).
- Per-slice sums from the files: **7: 1,511,760 · 8: 1,756,754 · 9: 1,820,210
  · 10: 1,190,210** (band total 6,278,934). Per-piece counts range 9,773
  (10-63) to 28,823 (9-48).
- `resume.log`: 260 lines = 256 `piece` + 4 `PASS slice` lines, nothing
  else. Every `(j,p)` appears exactly once; every cumulative total equals
  the running sum of the checkpoint counts; the four `PASS slice` totals
  equal the file sums. Log and files are mutually consistent.
- resume.py read-back validation is format-only (label, slice id, positive
  count) — by design; count correctness is established by the independent
  rerun (§5), not by the read-back.
- Robustness notes: the checkpoint directory is keyed by the patched-source
  SHA-256 (any source change → fresh directory, no stale reuse); writes go
  through a `.tmp` file + atomic rename; any nonzero exit (guard trip
  `exit(1)`, self-check/argv/scanf `return 2`, or `abort()`) is treated as
  UNRESOLVED and aborts the run; no subprocess timeout, by design
  ("without a time limit"). resume.py does not pin the original source hash
  before patching — safe in practice because of the hash-keyed directory,
  and the current source matches the pin (recommendation 5, §7).

## 5. Independent rerun in temp

Method: fresh temp directory; my own patch application (hash-checked against
`dd6ad30e…`); two binaries built with the transcript flags — (A) `g++` from
file, (B) `clang++` from stdin (resume.py's exact build path). Selection: per
slice the first/middle/last pieces {0, 32, 63} plus the per-slice min- and
max-count pieces (adding 8-38 and 9-48) — 14 distinct pieces, 18 executions
(14 on A, 4 on B), 4 workers, 202.6 s wall. Every execution returned rc=0
with a well-formed `PASS j count` line.

| Piece | Bin | Rerun | Checkpoint | Match |
| --- | --- | --- | --- | --- |
| 7-0 | A | 21257 | 21257 | OK |
| 7-0 | B | 21257 | 21257 | OK |
| 7-32 | A | 23057 | 23057 | OK |
| 7-63 | A | 26747 | 26747 | OK |
| 8-0 | A | 26073 | 26073 | OK |
| 8-32 | A | 27843 | 27843 | OK |
| 8-38 | A | 28489 | 28489 | OK |
| 8-38 | B | 28489 | 28489 | OK |
| 8-63 | A | 28133 | 28133 | OK |
| 9-0 | A | 28171 | 28171 | OK |
| 9-32 | A | 28753 | 28753 | OK |
| 9-48 | A | 28823 | 28823 | OK |
| 9-48 | B | 28823 | 28823 | OK |
| 9-63 | A | 26995 | 26995 | OK |
| 10-0 | A | 26801 | 26801 | OK |
| 10-32 | A | 18699 | 18699 | OK |
| 10-63 | A | 9773 | 9773 | OK |
| 10-63 | B | 9773 | 9773 | OK |

All 18 match (plus 2 earlier calibration executions of piece 10-63 on both
binaries, also matching). Boundary pieces 0 and 63 of every slice were
rerun, so the shared slice/piece endpoints were exercised from both sides.

Cross-check context (outside this audit's inputs): an independent monolithic
reproduction on another machine (`../original-split/reproductions/results.log`)
records dropuni 7 = 170335, 8 = 267115, 9 = 400573, 10 = 274363; slices 7
and 8 agree with the local monolithic transcript values. The pieced sums
exceed the monolithic counts for all four slices (8.9×, 6.6×, 4.5×, 4.3×) —
the expected direction, since each piece root carries the full r/u/H ranges
and repeats refinement that a monolithic tree shares across the slice's
A-width. Counts from different root partitions are not comparable; both
certify the same closed boxes.

## 6. Merge arithmetic

- Original TRANSCRIPT (at brief time: 27 slices including monolithic slice 7
  = 170335): slices 0–6 + 11–29 = 26 slices summing to **8,360,616**
  (consistent with the README's earlier 26-slice total; 8,360,616 + 170,335
  = 8,530,951, the 27-slice transcript total).
- Pieced slices 7–10 from the 256 checkpoints: **6,278,934**.
- **Merged record: 30/30 slices PASS, total 14,639,550 outer nodes.**
- Slice 7 changes convention: monolithic 170,335 → pieced sum 1,511,760.
  Both certify the same closed box; the merge uniformly uses pieced records
  for the whole resumed band 7–10.
- The merged total mixes two subdivision-tree conventions (monolithic roots
  for 0–6, 11–29; 64 piece roots each for 7–10). It is a work record, not a
  certificate, and must not be compared against monolithic totals (e.g. the
  witness-cap cover's 10,169,124 or the unsplit assembly's 9,473,002).
- Cover semantics: all 30 closed slices PASS, so the directed cover excludes
  the full box — subject to the README's scope conditions (odds-cap chain for
  k ≥ 9, chamber constants, inherited theorems). No guard trip or timeout
  occurred in any of the 256 pieces; a guard trip would not have been a
  certificate and resume.py would have aborted.
- `complete.py` (added concurrently) independently verifies this same
  assembly and prints `PASS records: unsplit 9473002 resumed 14639550` —
  matching this audit's arithmetic exactly.

## 7. Findings and recommendations

1. **No correctness defect found** in resume.py, the checkpoints, or the
   merge. Tiling exact (§2), code equivalence byte-level (§1), flags
   equivalent (§3), checkpoints complete and log-consistent (§4),
   representative pieces reproduce exactly on two independent build paths
   (§5).
2. The pieced run's 4-way concurrency deviates from the single-core protocol
   stated in TRANSCRIPT.md. Benign for determinism (no time-dependent logic;
   counts reproduced exactly under contention in §5), but the run record
   should state it.
3. The merged total mixes monolithic and piece-sum count conventions;
   records presenting it (COMPLETE.md does) should keep flagging that
   piece-sums are not comparable to monolithic counts.
4. State evolved during the audit: TRANSCRIPT.md now also carries a
   monolithic slice 8 (267115) and replay.py expects missing slices [9, 10].
   If the pieced merge is adopted as the record for 7–10, TRANSCRIPT.md,
   README.md and replay.py (EXPECTED_COUNTS, MISSING_SLICES, totals) must be
   updated consistently. Not done here — this audit wrote only this file.
5. Defense in depth: resume.py could pin the original source SHA-256 before
   patching (complete.py now pins both the source and resume.py hashes;
   both match the current files).
