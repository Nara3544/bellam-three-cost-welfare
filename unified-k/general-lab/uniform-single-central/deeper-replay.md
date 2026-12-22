# Deeper central directed replay: incomplete runtime result

## Result

**INCOMPLETE. No full-central coverage result is claimed.** The optimized directed checker with width guard `1e-10` did not print `PASS` or a new `UNRESOLVED` stop before the long-running attempts were externally stopped for runtime. The monolithic full-domain attempt ran for approximately 42 minutes without terminal checker output.

The largest completed directed-checker cover is the following closed prefix of the original central `t` interval:

```text
t  = [45/128,381/1024]
   = [0.3515625,0.3720703125]
   = [0x1.6800000000000p-2,0x1.7d00000000000p-2]
c  = [0.00390625,0.125]
u  = [0,0.265625]
H  = [1,128]
yy = [0,3]
```

This cover consists of 96 exact closed dyadic pieces, indices 0 through 95, with 136,025,816 total piece-root visits. Adjacent pieces share endpoints, so their union has no gaps. The remaining `t` interval `(381/1024,13/32]` = `(0.3720703125,0.40625]` has no PASS cover in this replay. Piece counts are work records and are not comparable to a monolithic node count.

**No new stop box was observed.** Consequently, there is no new exact stop box or new midpoint diagnostic to report. No actual feasible point is identified or claimed.

## Attempt status

External stops below are runtime decisions, not checker `UNRESOLVED` exits. In the saved status files, `ended_utc` is `null` and `stop_recorded_utc` records the final metadata snapshot; neither is represented as a checker termination line.

| Attempt | Completed evidence | State at external stop |
|---|---|---|
| 16 closed pieces, sequential | Pieces 0-4 PASS | Piece 5 active; [status](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/uniform-single-central/logs/deeper-replay-16/status.json) |
| 64 closed pieces, sequential | Pieces 0-22 PASS | Piece 23 active; [status](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/uniform-single-central/logs/deeper-replay-64/status.json) |
| 256 closed pieces, 8 local workers, initial run and checkpoint resume | Pieces 0-95 PASS; 136,025,816 visits | Pieces 96-103 active on the final attempt; 160 pieces lack PASS checkpoints; [status](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/uniform-single-central/logs/deeper-replay-256/status.json) |
| Monolithic original central box | No completed root result | Full root active for approximately 42 minutes; [status](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/uniform-single-central/logs/deeper-replay-full/status.json) |

The 16- and 64-piece PASS regions are subsets of the 96-piece prefix above; their counts must not be added to it. Two temporary 1024-piece probes near the archived stop also failed to terminate within approximately seven minutes and are not used as coverage evidence.

One initial driver launch failed before compilation because a parent-source path label was outside the central directory. That path-reporting bug was fixed, and the driver then passed an actual two-worker `main()` smoke test. The failed launch ran no checker and has no coverage effect; its [status](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/uniform-single-central/logs/deeper-replay/status.json) is retained separately.

## Exact source changes and build

The coverage source was generated in memory from [verify_weighted.cpp](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/uniform-single-replay/verify_weighted.cpp) with exactly these two predicate/search replacements:

```text
I(a.l)/(N-1)  ->  9*I(a.l)/(10*(N-1))
if(w<1e-6){    ->  if(w<1e-10){
```

For partitioned runs only, the root anchor `{.3515625,.40625}` was additionally replaced by the exact binary64 hexadecimal endpoints of the assigned closed `t` piece. The other four root bounds were unchanged. The monolithic run had no root replacement.

Every coverage binary used:

```text
clang++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math -DDIRECTED_REPLAY -x c++ - -o <temporary-binary>
```

Midpoint instrumentation was compiled only into a separate diagnostic `main`; it was not part of any coverage source.

| Role | SHA-256 |
|---|---|
| Parent C++ source | `ff301b0704e8c3697e0f5b3c8a548ebd5a4bc29853edfad176ddd5df5f9b36bc` |
| Optimized in-memory source, lambda replacement only | `d0268b2c72ced52904ee6a2db6ab2f7701a6b8bd4ef8a3ebb2e1a884321e4043` |
| Full monolithic coverage source, lambda plus `1e-10` guard | `925c52e145d85ddcdebf513f0dd7c5b2a8e590f755b25603541c41f5e1655a44` |
| [deeper_replay.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/uniform-single-central/deeper_replay.py) | `c6f006959c4131d42ba2d471b39a9e950f0eefdcde7a7e5e2e5db1f3a8ca7c28` |

Per-piece source hashes, raw-output hashes, compile-log hashes, and diagnostic hashes are in each run's `hashes.json`. The principal manifests are [256-piece hashes](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/uniform-single-central/logs/deeper-replay-256/hashes.json), [monolithic hashes](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/uniform-single-central/logs/deeper-replay-full/hashes.json), and the [finalization record](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/uniform-single-central/logs/deeper-replay-finalization.json).

The 16- and 64-piece runs used a superseded schema-1 driver whose exact run-time file hash was not recorded; their manifests mark `run_driver_sha256` as `null` and label the finalization-time hash separately. Their C++ source-stream and raw-log hashes are intact.

A consolidated [SHA-256 summary](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/uniform-single-central/logs/deeper-replay-sha256.txt) covers the driver, this report, archived inputs, status files, manifests, and logs.

## Archived-box preflight, not full coverage

The exact NEW stop box already recorded in [full-replay.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/uniform-single-central/full-replay.md) was rerun with the `1e-10` guard. It reproduced:

```text
PASS 3
```

The separate directed midpoint diagnostic printed:

```text
MIDPOINT_ROOT_REJECTED=1
```

See the [preflight status](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/uniform-single-central/logs/deeper-replay-preflight/status.json), [PASS log](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/uniform-single-central/logs/deeper-replay-preflight/archived-box.log), [midpoint log](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/uniform-single-central/logs/deeper-replay-preflight/archived-box-midpoint.log), and [hashes](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/uniform-single-central/logs/deeper-replay-preflight/hashes.json).

This establishes only what was already scoped in the archived follow-up: that exact old box is excludable in three recursive visits. It does not cover the central domain. `MIDPOINT_ROOT_REJECTED=1` means the directed necessary-predicate `test` rejected the midpoint enclosure. It is not an actual feasible-point witness. A zero result would only mean that this test did not reject that enclosure; it would not prove feasibility either.

## Archive preservation

The following before/after values were checked and are identical:

| Archived file | SHA-256 |
|---|---|
| [replay_optimized.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/uniform-single-central/replay_optimized.py) | `b11efab1791b46d55cdf98c93fede50d0b9420677ce726629032e710e0afcabb` |
| [full-replay.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/uniform-single-central/full-replay.md) | `6b81091eba512bc4fee642552044fcc5ac89d7542dba76e373e503da8af8a228` |

No git command or delegated agent was used. The `--jobs 8` run used only local subprocess concurrency.

## Reproduction and resume

The driver supports exact closed dyadic partitioning, per-piece checkpoints, local concurrency, raw logs, status, and hash manifests:

```sh
python3 -B -u deeper_replay.py --full --label deeper-replay-full
python3 -B -u deeper_replay.py --pieces 256 --jobs 8 --stop-on-unresolved --label deeper-replay-256
python3 -B -u deeper_replay.py --pieces 256 --jobs 8 --stop-on-unresolved --label deeper-replay-256 --resume
```

The resume command reuses the 96 valid PASS checkpoints after verifying piece data and source hashes. Pieces 96-103 were active when stopped and have no completed checkpoints, so they must restart from their piece roots; the driver does not claim mid-recursion resume. The monolithic run likewise has no mid-recursion checkpoint. A future run must obtain PASS for every closed piece, or report any actual `UNRESOLVED` output with its exact box and separate midpoint test, before changing this incomplete verdict.
