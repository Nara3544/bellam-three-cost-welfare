# Audit: original ORDER_SPLIT cover vs the drop-uniform variant

**Question (delegated).** `wave3/teamB_localization/ACTIVE_REDUCTION.md` step 3
cites the original `verify_order_split.cpp` run: all 30 slices PASS, cap
91/20, **without** `inv7`, 12,523,262 outer nodes (run record in
`ORDER_SPLIT.md`). `general-lab/drop-uniform` reports that its exp-only
variant (same box, same 30-slice geometry, `inv7` removed) **times out on
slices 7–10** (A in [0.5625, 0.8125]) at budgets up to 840 s and concludes
the count-free cover does not close there. Audit the original source, the
analytic ORDER_ROWS/ORDER_SPLIT basis, and the replay evidence; identify the
differences; resolve the apparent contradiction.

**Answer in one paragraph.** There is no contradiction once the two programs
are distinguished and the runs are given adequate CPU budgets. The two covers
are **different programs**: the Dec-20 teamB original (cap `I(91)/20` as an
interval, exp-only `1/q` floors, margin-based `lo/hi`, bare-double `logR`
with a 1e-10 slack, no runtime self-checks) and the Dec-21 hardened lineage
(milestone → witness-cap → drop-uniform: 1-ulp bit-directed `lo/hi`,
certified interval `logR`, runtime IEEE self-checks, point caps, and — added
at the milestone step — the count-dependent `inv7` water-level bound). On
this machine (Apple M5, Mac17,3, Apple clang 21.0.0, arm64, single core) the
archived teamB original **reproduces its documented node counts exactly** on
every slice run, including the whole contested middle band (slices 7–10:
227829, 406123, 761797, 814355 — all exact matches to `ORDER_SPLIT.md`), and
the archived drop-uniform binary **completes all four of its "missing"
slices**: `PASS 7 170335`, `PASS 8 267115`, `PASS 9 400573`,
`PASS 10 274363` (~220, ~1090, ~1680, ~855 CPU-s). The drop-uniform "missing
slices" record reflects wall-clock budgets (120–300 s, one 840 s attempt) far
smaller than the CPU time the hardened exp-only binary needs — hardened
arithmetic costs ~5x more per outer node than the original's margin
arithmetic, exp-only floors need ~1.8–3x more nodes than `inv7` floors in
this band, and this machine showed real CPU starvation under load (wall =
1.3–1.6x CPU time on the slice 8–10 runs). A wall-clock timeout is not a
property of the computation: node counts are IEEE-deterministic given source
and flags, and the archived binary deterministically prints these PASS lines.
The count-free first-drop exclusion is therefore **not** blocked by the
middle band; the teamB original cover — already count-free (exp-only) at cap
91/20, an upper bound on every true odds κ_k for k ≥ 8 — reproduces exactly,
subject to the outstanding audit of its loose arithmetic (OBJECTIONS.md O3).

## 1. Lineage and exact source differences

Normalized (comment/whitespace-stripped) diffs, produced by
[reproductions/lineage_diff.sh](reproductions/lineage_diff.sh):

| Source | Date | Cap initializer | `1/q` floors | `lo/hi` | `logR` | Self-checks |
| --- | --- | --- | --- | --- | --- | --- |
| `wave3/teamB_localization/verify_order_split.cpp` (SHA `5daec4c2…`) | Dec 20 07:50 | `I k=I(91)/20` (interval ≈4.55) | exp-only (`exp1`) | margin `x∓(|x|·2^-51+2^-1000)` | bare-double atanh series, bare `log2` literal, ±1e-10 slack, no guards | none (`atoi` arg parse) |
| `eight-lab/order-split-milestone/…_directed_bits.cpp` | Dec 21 | `(I(204903)/45097).h` (K₀≈4.5436060, **below** κ₈) | `max(exp, inv7)` | 1-ulp bit-directed, abort on non-finite | certified interval atanh, interval `log2`, tail `2^-42`, input guards | full IEEE/mode/bit-layout checks |
| `eight-lab/order-split-witness-cap/…` (SHA `fd0c8fd9…`) | Dec 21 17:28 | `(I(454362)/100000).h` (K₊=4.54362) | `max(exp, inv7)` | hardened | certified | full |
| `general-lab/drop-uniform/…` (SHA `a3b3b145…`) | Dec 21 17:54 | `(I(448146)/100000).h` (4.48146) | exp-only (`inv7`/`powp` deleted) | hardened | certified | full |

The test bodies (every rejection inequality, the cover protocol, chamber
constants `.03/.17/.15`, slice geometry `A∈[1/8+j/16, 1/8+(j+1)/16]`,
`r∈[0,4]`, `u∈[0,1]`, `H∈[0,128]`, guards `1.5e8` nodes / `1e-6` weighted
width) are **line-for-line identical** across all four programs. The
complete list of differences between the teamB original and drop-uniform:

1. cap: interval `I(91)/20` (≈4.55) vs point `(I(448146)/100000).h`
   (4.48146) — the original's cap is **looser**;
2. `lo/hi`: fixed relative margin 2^-51 (+2^-1000 absolute, about 2-4 ulps,
   sound with ~4x cover of the 0.5-ulp rounding error) vs exact 1-ulp
   `nextafter` — the original's intervals are **wider**;
3. `logR`: bare-double series + bare `log2` literal + ±1e-10 absolute slack
   vs certified interval series with enclosed `log2` and 2^-42 tail — the
   original's log intervals are **wider** (soundness of the slack is an
   analytic argument, not machine-checked; OBJECTIONS.md O3);
4. `inv` floor: original `exp1(pos(A-u-b).l)/((1-u)*(1-b))` (uses the
   interval `u`, exponent argument ≈ `A.l-u.h-b.h`) vs variant
   `exp1(pos(A-u.l-b).l)/((1-I(u.l))*(1-b))` (≈ `A.l-u.l-b.h`, **larger**,
   stronger); same pattern in `invB` (original also keeps `invB` as a full
   interval where the variant takes `.l`);
5. `gap` initializer: interval `I(3)/20` vs point `(I(3)/20).h` (≈1 ulp
   difference);
6. `t` floor: **identical** exp-only formula in both;
7. argument parsing / runtime self-checks: none vs full (no effect on the
   search).

Every difference makes the original's tests **weaker or equal** (wider
intervals, looser cap, smaller lower-bound arguments), never stronger.
`inv7` exists only in the milestone/witness-cap lineage; it was **introduced
by the hardening step**, not present in the Dec-20 original. The milestone
cap K₀ = 204903/45097 ≈ 4.5436060 lies **below** the actual κ₈ ≈ 4.5436146
(per `general-lab/drop/README.md` §2), which is why the witness-cap variant
later widened the initializer to K₊ = 454362/100000 > κ₈.

## 2. Reproduction record (this machine, single core)

Machine: Apple M5 (Mac17,3), macOS arm64, Apple clang 21.0.0 (`clang++` =
`g++`), IEEE binary64 round-to-nearest. One slice process at a time.
Build flags as documented per source (see
[reproductions/build_and_run.sh](reproductions/build_and_run.sh)).
Full log: [reproductions/results.log](reproductions/results.log).

| Binary | Floors / cap | Slice | This run | Documented | Match |
| --- | --- | --- | --- | --- | --- |
| teamb | exp-only, 91/20 | 29 | PASS 91 (0.7 s) | 91 | exact |
| teamb | exp-only, 91/20 | 12 | PASS 8353 (0.3 s) | 8353 | exact |
| teamb | exp-only, 91/20 | 7 | PASS 227829 (57 s) | 227829 | exact |
| teamb | exp-only, 91/20 | 8 | PASS 406123 (214 s) | 406123 | exact |
| teamb | exp-only, 91/20 | 9 | PASS 761797 (635 s) | 761797 | exact |
| teamb | exp-only, 91/20 | 10 | PASS 814355 (704 s) | 814355 | exact |
| dropuni | exp-only, 4.48146 | 29 | PASS 91 (0.3 s) | 91 | exact |
| dropuni | exp-only, 4.48146 | 12 | PASS 6497 (0.9 s) | 6497 | exact |
| dropuni | exp-only, 4.48146 | 7 | **PASS 170335 (221 s)** | "TIMEOUT, missing" | **refuted** |
| dropuni | exp-only, 4.48146 | 8 | **PASS 267115 (1086 CPU-s)** | "missing" | **refuted** |
| dropuni | exp-only, 4.48146 | 9 | **PASS 400573 (1679 CPU-s)** | "missing" | **refuted** |
| dropuni | exp-only, 4.48146 | 10 | **PASS 274363 (855 CPU-s)** | "missing" | **refuted** |
| witcap | inv7+exp, 4.54362 | 29 | PASS 39 | 39 | exact |
| witcap | inv7+exp, 4.54362 | 7 | PASS 94175 (117 CPU-s) | 94175 | exact |
| v1 | exp-only, 4.54362 | 7 | **PASS 212997 (322 CPU-s)** | diag: "TIMEOUT 120 s" | **refuted** |
| v4 | exp-only, (91/20).h | 7 | **PASS 217711 (314 CPU-s)** | — (new variant) | closes band slice with hardened arithmetic |
| dropuni | exp-only, 4.48146 | 7 rerun | **PASS 170335 (222 CPU-s)** | — | identical to first run: determinism confirmed |

Determinism and load notes:
- Node counts are IEEE-deterministic given source + flags (no fast-math, no
  FMA contraction). Rebuilding drop-uniform **without** `-ffp-contract=off`
  (clang default) gave identical counts on slices 12 and 29 (6497, 91), so
  contraction does not alter these trajectories on this compiler.
- The drop-uniform `replay.py` contains **no timeout mechanism**; the
  "budgets" in its TRANSCRIPT.md were external wall-clock kills.
- During the dropuni 8/9/10 runs, wall time exceeded CPU time by 1.3–1.6x
  (e.g. slice 9: 2153 s wall vs 1679 s CPU) — direct evidence of CPU
  starvation from unrelated load on this machine (load average 2.4–7.5
  during the audit). The drop-uniform middle band costs ~64 CPU-minutes in
  total (slices 7–10), versus its recorded 120–300 s per-slice wall budgets.

## 3. Resolution of the apparent contradiction

1. **The two covers are different programs** (§1). "Exp-only" is not a
   transferable property: the hardened lineage *added* `inv7` at the
   milestone step, so "witness-cap minus inv7" is not the teamB original —
   it differs in cap, rounding, log certification, and floor arguments.
2. **Both PASS claims reproduce; the timeout claim does not.** The teamB
   original matches its documented counts exactly on all six slices run,
   including the entire contested band 7–10. The drop-uniform binary
   completes all four "missing" slices with PASS lines on the same machine
   model its README cites. Its recorded budgets (120/300 s; 840 s once) are
   smaller than the required CPU times (~220–1680 CPU-s per slice), and its
   `replay.py` has no timeout mechanism — the kills were external
   wall-clock decisions, on a machine that measurably starves processes
   under load.
3. **The wall-time gap is fully explained by per-node cost × node count.**
   Hardened arithmetic (bit-level `lo/hi` with abort checks, certified
   interval `logR` with guards) costs ~5x more per outer node than the
   original's margin arithmetic (measured: teamb slice 7 ≈ 4000 nodes/s vs
   dropuni slice 7 ≈ 770 nodes/s; dropuni slices 8–10 ≈ 240–320 nodes/s as
   inner subdivisions deepen). Exp-only floors need ~1.8–3x the nodes of
   `inv7` floors in this band (dropuni 170335/267115/400573/274363 vs
   witcap-documented 94175/87363/42921/12289 on slices 7–10). Product:
   roughly one to two orders of magnitude more wall time for the hardened
   exp-only variant in the middle band — enough to exceed budgets calibrated
   on `inv7`/`inv8` diagnostics (which pass slice 7 in 73–89 s).
4. **Monotone strength ordering is respected** by every reproduced count.
   Slice 7 nodes (all reproduced here except where noted): witcap (inv7,
   hardened, 4.54362) 94175 < dropuni (exp-only, hardened, 4.48146) 170335
   < v1 (exp-only, hardened, 4.54362) 212997 < v4 (exp-only, hardened,
   (91/20).h) 217711 < teamb (exp-only, loose margin arithmetic, 91/20
   interval) 227829. Tighter cap means fewer nodes (170335 < 212997 <
   217711 at 4.48146 < 4.54362 < 4.55); hardened arithmetic is slightly
   stronger than loose margin arithmetic at the same cap (217711 < 227829);
   inv7 is strongest (94175). Slice 0 (documented): dropuni 6704043 <
   witcap 7835841 < teamb 7907509. No anomaly remains. The dropuni slice-7
   count reproduced identically on a second run (170335 both times),
   confirming determinism.
5. **Consequence for the count-free question.** The teamB original cover is
   already count-free (exp-only floors are sound at any hazard count; all
   cap uses are upper-bound uses per the drop-uniform §2 audit, spot-checked
   here) at cap 91/20 ≥ κ_k for every k ≥ 8 (κ₈≈4.5436 < 4.55; κ_k < 4.48146
   for k ≥ 9 per the pinned witnesses). Its 30-slice PASS record reproduces
   exactly on the contested band. The drop-uniform note's premise — that a
   count-free cover must be obtained by stripping `inv7` from the hardened
   lineage and that this fails on slices 7–10 — is doubly misplaced: the
   original never had `inv7`, and the stripped variant does not fail (all
   four slices verified above). Note the irony: the count-dependence was
   *introduced* by the hardening step (milestone added `inv7`), not inherited
   from the original.

## 4. Analytic basis (ORDER_ROWS / ORDER_SPLIT) — audit notes

- `ORDER_ROWS.md` derives the adjoint row identity (1), the subtraction
  giving `J_j`, the suffix flow `e=t−UW`, and the lower bound (2); it states
  explicitly: **"Uniform positivity is open"** — the analytic note does not
  close the exclusion; closure is delegated entirely to the interval cover.
- `ORDER_SPLIT.md` turns these into the scalar inequalities implemented
  (line-for-line identical across all four programs, §1) and records the
  run: per-slice counts summing to 12,523,262, with the caveat that "the
  original parallel shell driver did not propagate every process exit
  status" and that logs were checked manually for unique PASS lines.
- Replay evidence for the analytic part is **finite regression only**:
  `verify_order_rows.py` (1792 rank identities over one rational family,
  2–8 positive ranks, no stationarity assumed) and `verify_order_margin.py`
  (seeded active examples). These check arithmetic identities on samples;
  they are not proofs of the derived inequalities, and `ACTIVE_REDUCTION.md`
  itself marks step 3's "analytic and implementation review" as outstanding.
- The cap-direction audit in `general-lab/drop-uniform/README.md` §2 (all 24
  syntactic uses of the cap variable are upper-bound uses, so any
  initializer k ≥ true odds is sound and tightening only strengthens) was
  spot-checked line by line against the shared test body and holds; this is
  what makes the teamB original's looser cap 91/20 sound for every k ≥ 8
  and what makes node counts monotone in cap tightness (§3.4).
- Chamber constants (`.03(1+r)<P<.17(1+r)`, `h≤3/20`) and box containment
  (`A>1/8`, `A<ln(1+K)<2`, `H≤2K/A<128`, `r<4`) follow from cap 91/20 alone
  plus the SPLIT_JOINT regimes; per `general-lab/drop/README.md` §3 these
  are count-free given the cap, with SPLIT_JOINT's (4.55, m=8) regime
  covering k=8,9 and lower-odds regimes covering k≥10.

## 5. What would settle the remaining open points

1. Batch-2 runs **done** (see §2): witcap slice 7 reproduces its
   documented 94175 exactly; v1 (their "cap reverted" diagnostic) passes
   slice 7 with 212997 nodes in 322 CPU-s, refuting the recorded 120 s
   "TIMEOUT"; v4 (hardened exp-only at cap (91/20).h) passes slice 7 with
   217711 nodes; the dropuni slice-7 rerun reproduced 170335 identically.
2. Audit or machine-check the teamB original's loose arithmetic (margin
   `lo/hi`, 1e-10 `logR` slack, absent runtime IEEE checks) —
   OBJECTIONS.md O3. Partial mitigation already in hand: **v4** (hardened
   exp-only arithmetic at cap (91/20).h) closes slice 7 with 217711 nodes;
   extending v4 over the remaining band slices 8–10 and ideally all 30
   slices would give a certified-arithmetic count-free cover at the
   original cap. (Full 30-slice v4 is expensive: slice 0 alone is ~6.7M
   nodes at hardened per-node cost, ~2+ CPU-hours.)
3. Complete a full 30-slice sequential rerun of the teamB original and
   archive the log (O4); 6 of 30 slices verified exact so far, including
   the entire contested band 7–10.
4. Independently re-derive the ORDER_ROWS/ORDER_SPLIT scalar inequalities
   (currently supported only by finite regressions) — OBJECTIONS.md O5.

## 6. Concurrent updates to the drop-uniform note (observed during this audit)

The claims audited above are those of the drop-uniform `TRANSCRIPT.md`
(18:11) and `README.md` (18:15) versions present when this audit began
(~18:30). While the slice runs were executing, other workers revised those
documents in the shared tree: `README.md` (mtime 20:53), `TRANSCRIPT.md`
(20:58), and a new `COMPLETE.md` (20:58). The revisions converge with this
audit's findings and provide independent confirmation:

- Their updated transcript records unsplit runs `PASS 7 170335` (213.3 s)
  and `PASS 8 267115` (667.4 s) — **node counts identical to this audit's**
  (170335, 267115), confirming determinism across independent runners — and
  now states explicitly that the earlier slice-7 failures were "sensitive to
  CPU contention while node counts are deterministic" and that the 120 s
  exp-only timeouts "reflect budget size, not impossibility".
- Their `COMPLETE.md` closes all 30 slices via a split-piece resumption
  (64 pieces per slice; 14,639,550 visits on the resulting different
  subdivision tree) and notes that the transcript plus this audit's four
  dropuni rows give 9,473,002 visits (8,360,616 + 170335 + 267115 + 400573
  + 274363). This audit did not verify their split-piece checkpoints; its
  own evidence is the unsplit deterministic runs in §2, which additionally
  closed slices 9 and 10 (400573 in ~1679 CPU-s; 274363 in ~855 CPU-s)
  beyond the wall budgets (900 s / ~1427 s, contended) their unsplit
  attempts had reached at update time.
- Objections O1–O2 target the superseded timeout diagnosis as recorded in
  the 18:11/18:15 versions; the revised documents already withdraw part of
  it. The remaining discrepancy at update time (their slices 9–10 still
  "missing" at contended wall budgets vs this audit's completed unsplit
  runs) is exactly the budget-vs-CPU-time effect documented in §2–§3.

## 7. Scope

This note audits sources, run records, and reproduces slice computations.
It does not re-prove inherited theorems (attainment, strict decrease of
γ_k, FIRST_GLOBAL/TOP_FLOOR/SPLIT_JOINT/FULL_ORDER chambers, witness data),
and it does not assert any value of γ_k. A guard trip or timeout is not a
certificate in either direction; only completed PASS lines with reproduced
node counts are treated as evidence here.
