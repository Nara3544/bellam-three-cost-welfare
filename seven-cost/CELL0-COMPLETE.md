# Seven-cost exterior cell 0: complete selected producer cover

All one upper region and eight lower octants are covered: 349,397,461 calls at maximum depth 40, excluding four prerequisite 6D searches and duplicate/failed runs. Every credited search has an exact terminal PASS with zero deferrals and process exit 0. See [proof](SHARP.md) and [independent source and geometry audit](CELL0-COVERAGE-AUDIT.md). This is the physical gate (X), not a uniform forced sign on removed true-violation wedges.

## Complete selector inventory

| Region | Replay route | Calls | Depth | Evidence |
|---|---|---:|---:|---|
| Upper [1/32,10/256] | first_hazard_slices 0 1 | 37,106,559 | 35 | Original producer terminal directly observed, raw PTY not retained |
| 0, lower octant 0 | capped switch slices 0 0 0 b, all six | 69,962,426 | 40 | Bundled terminal log, exact selector and exit 0 |
| 0, lower octant 1 | capped switch slices 0 0 1 b, all six | 53,873,216 | 35 | Bundled terminal log, exact selector and exit 0 |
| 0, lower octant 2 | capped switch slices 0 0 2 b, all six | 42,114,676 | 35 | Bundled terminal log, exact selector and exit 0 |
| 0, lower octant 3 | capped switch slices 0 0 3 b, all six | 34,730,520 | 35 | Bundled terminal log, exact selector and exit 0 |
| 0, lower octant 4 | capped switch slices 0 0 4 b, all six | 28,953,634 | 32 | Bundled terminal log, exact selector and exit 0 |
| 0, lower octant 5 | capped switch slices 0 0 5 b, all six | 24,488,472 | 32 | Bundled terminal log, exact selector and exit 0 |
| 0, lower octant 6 | first_hazard_octants 0 0 6 | 31,228,913 | 35 | Bundled terminal log, exact selector and exit 0 |
| 0, lower octant 7 | first_hazard_octants 0 0 7 | 26,939,045 | 35 | Original producer terminal directly observed, raw PTY not retained |

## Raw capped switch-slice inventory

All 36 roots use the GCC 14.2.0 C++20 -O3 switch-sliced checker, assertions on. Its one-LF source SHA-256 is efa7a65ff83fccea5c620d2bc87537961ca7c5fdbd0f57be843e79f7d7754aff; producing binary SHA-256 is 72249a0182ab0a199d625e3ce455147c7b10e01b4cd1ec77048e61d23a78e1e9. Exact selector form: verify_first_hazard_capped_switch_slices.cpp with 0 0 OCTANT SLAB, as in SHARP.

| Octant | Slab | Calls | Depth | Process exit UTC |
|---:|---:|---:|---:|---|
| 0 | 0 | 33,649,727 | 40 | 2026-12-16T19:08:19Z |
| 0 | 1 | 20,182,377 | 35 | 2026-12-16T18:49:11Z |
| 0 | 2 | 9,875,479 | 30 | 2026-12-16T18:38:12Z |
| 0 | 3 | 3,612,509 | 28 | 2026-12-16T18:31:08Z |
| 0 | 4 | 2,137,851 | 28 | 2026-12-16T18:29:16Z |
| 0 | 5 | 504,483 | 25 | 2026-12-16T18:26:32Z |
| 1 | 0 | 23,228,773 | 35 | 2026-12-16T19:55:13Z |
| 1 | 1 | 16,737,939 | 35 | 2026-12-16T19:46:07Z |
| 1 | 2 | 8,297,253 | 30 | 2026-12-16T19:39:17Z |
| 1 | 3 | 3,174,905 | 28 | 2026-12-16T19:39:50Z |
| 1 | 4 | 1,974,263 | 28 | 2026-12-16T19:29:49Z |
| 1 | 5 | 460,083 | 24 | 2026-12-16T19:27:11Z |
| 2 | 0 | 15,929,935 | 35 | 2026-12-16T18:44:58Z |
| 2 | 1 | 13,928,025 | 32 | 2026-12-16T18:41:41Z |
| 2 | 2 | 7,059,955 | 30 | 2026-12-16T18:37:33Z |
| 2 | 3 | 2,919,103 | 28 | 2026-12-16T18:33:19Z |
| 2 | 4 | 1,852,067 | 28 | 2026-12-16T18:29:16Z |
| 2 | 5 | 425,591 | 24 | 2026-12-16T18:26:25Z |
| 3 | 0 | 12,332,871 | 35 | 2026-12-16T18:46:10Z |
| 3 | 1 | 11,534,437 | 32 | 2026-12-16T18:48:18Z |
| 3 | 2 | 6,001,123 | 28 | 2026-12-16T18:44:20Z |
| 3 | 3 | 2,730,665 | 28 | 2026-12-16T18:41:49Z |
| 3 | 4 | 1,735,875 | 28 | 2026-12-16T18:35:58Z |
| 3 | 5 | 395,549 | 24 | 2026-12-16T18:31:42Z |
| 4 | 0 | 9,701,473 | 32 | 2026-12-16T18:53:02Z |
| 4 | 1 | 9,516,767 | 32 | 2026-12-16T18:54:23Z |
| 4 | 2 | 5,171,683 | 30 | 2026-12-16T18:50:27Z |
| 4 | 3 | 2,571,483 | 28 | 2026-12-16T18:48:22Z |
| 4 | 4 | 1,622,153 | 28 | 2026-12-16T18:44:35Z |
| 4 | 5 | 370,075 | 24 | 2026-12-16T18:42:12Z |
| 5 | 0 | 7,707,603 | 32 | 2026-12-16T19:35:49Z |
| 5 | 1 | 7,961,997 | 30 | 2026-12-16T19:36:00Z |
| 5 | 2 | 4,547,173 | 30 | 2026-12-16T19:35:07Z |
| 5 | 3 | 2,413,569 | 28 | 2026-12-16T19:39:02Z |
| 5 | 4 | 1,509,241 | 28 | 2026-12-16T19:28:49Z |
| 5 | 5 | 348,889 | 24 | 2026-12-16T19:27:00Z |

## Evidence distinctions

The original two informal counts for O1/O5 are withdrawn for proof. Both regions use new exact raw producing segments (each round has command, full PASS and exit 0), independently matched to their source and explicit root. O6 retains the original full raw log. In contrast, upper and O7 were directly observed to finish with PASSES and process exit 0; original PTY stdout was not retained. We transcribe their recorded numerical fields here, not claiming an independent re-execution or a restored raw log:

~~~text
OUTER PASS cell=0 part=1 calls=37106559 depth=35 mu=1279653 act=1378422 LP=71948 sq=1431950 shift=14360356 inner=0 mass=30951
OUTER PASS cell=0 part=0 calls=26939045 depth=35 mu=655416 act=1256519 LP=45473 sq=784771 shift=10704884 inner=0 mass=22460
~~~
