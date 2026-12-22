# Run record: count-free drop cover at exact cap 4071/1000 (scope k >= 110)

Source: `verify_order_split_drop_110.cpp`, SHA-256
`c50862312c8a77d5bb141b3dc1083e92481b4d061b0817a523231a72b3df3bb2`.
Byte-identical to `../drop-uniform/verify_order_split_drop_uniform.cpp`
(SHA-256 `a3b3b14556ee66da3d5c3b4a656a6efd78907c9ff17adfc16aaee580dcd5e97f`)
except two edits (verified by `diff`, replay Part 1): the header comment and
the cap initializer `I(448146)/100000` -> `I(4071)/1000`.

Built with `g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off`
(Apple clang 21.0.0, arm64, Apple M5, IEEE binary64 round-to-nearest, gradual
underflow; the binary self-checks `FLT_EVAL_METHOD==0`, `fegetround()==FE_TONEAREST`
and the bit layout at startup). Run single-core via `run_cover.sh`: exactly one
slice process at a time, sequential loop over slices 0..29, each with the
single slice number as its only argument. Raw per-slice logs (stdout, stderr,
`/usr/bin/time -l`, rc, UTC start/end): `logs/slice-XX.log`; machine summary:
`logs/cover-summary.txt`.

## Full cover, 2026-12-21T09:32:10Z .. 09:33:14Z (64 s wall, 103.9 s summed real)

All 30 slices PASS; no width/node guard trip ("stop" line) in any log; every
process exit code 0.

## PASS lines (raw, machine-parsed by replay.py Part 6)

PASS 0 5141423
PASS 1 805779
PASS 2 293543
PASS 3 132225
PASS 4 37053
PASS 5 43081
PASS 6 43797
PASS 7 33169
PASS 8 30053
PASS 9 18605
PASS 10 8359
PASS 11 4709
PASS 12 2897
PASS 13 1321
PASS 14 1121
PASS 15 1021
PASS 16 955
PASS 17 459
PASS 18 427
PASS 19 311
PASS 20 277
PASS 21 249
PASS 22 249
PASS 23 121
PASS 24 103
PASS 25 103
PASS 26 95
PASS 27 91
PASS 28 91
PASS 29 91

Total outer nodes over all 30 slices: 6601778 (internal outer nodes only;
inner P/h/B subdivisions not counted, same convention as the drop-uniform and
witness-cap transcripts).

## Per-slice detail

| slice | A-range | outer nodes | real seconds |
|---|---|---:|---:|
| 0 | [0.1250, 0.1875] | 5141423 | 1.02 |
| 1 | [0.1875, 0.2500] | 805779 | 0.13 |
| 2 | [0.2500, 0.3125] | 293543 | 0.05 |
| 3 | [0.3125, 0.3750] | 132225 | 0.28 |
| 4 | [0.3750, 0.4375] | 37053 | 2.02 |
| 5 | [0.4375, 0.5000] | 43081 | 5.58 |
| 6 | [0.5000, 0.5625] | 43797 | 11.10 |
| 7 | [0.5625, 0.6250] | 33169 | 16.11 |
| 8 | [0.6250, 0.6875] | 30053 | 16.79 |
| 9 | [0.6875, 0.7500] | 18605 | 7.63 |
| 10 | [0.7500, 0.8125] | 8359 | 1.91 |
| 11 | [0.8125, 0.8750] | 4709 | 0.33 |
| 12 | [0.8750, 0.9375] | 2897 | 0.07 |
| 13 | [0.9375, 1.0000] | 1321 | 0.02 |
| 14 | [1.0000, 1.0625] | 1121 | 0.00 |
| 15 | [1.0625, 1.1250] | 1021 | 0.00 |
| 16 | [1.1250, 1.1875] | 955 | 0.00 |
| 17 | [1.1875, 1.2500] | 459 | 0.00 |
| 18 | [1.2500, 1.3125] | 427 | 0.00 |
| 19 | [1.3125, 1.3750] | 311 | 0.00 |
| 20 | [1.3750, 1.4375] | 277 | 0.00 |
| 21 | [1.4375, 1.5000] | 249 | 0.00 |
| 22 | [1.5000, 1.5625] | 249 | 0.00 |
| 23 | [1.5625, 1.6250] | 121 | 0.00 |
| 24 | [1.6250, 1.6875] | 103 | 0.00 |
| 25 | [1.6875, 1.7500] | 103 | 0.00 |
| 26 | [1.7500, 1.8125] | 95 | 0.00 |
| 27 | [1.8125, 1.8750] | 91 | 0.00 |
| 28 | [1.8750, 1.9375] | 91 | 0.00 |
| 29 | [1.9375, 2.0000] | 91 | 0.00 |

A-ranges are [1/8 + j/16, 1/8 + (j+1)/16].

## Previously missing slices 7-10 (targeted first)

At cap 448146/100000 (`../drop-uniform`) slices 7-10 (A in [0.5625, 0.8125])
were explicit missing slices: no completion within budgets up to 840 s.
At cap 4071/1000 all four close quickly. Preliminary probes (same binary,
300 s budget each, one at a time; logs `logs/slice-0X-probe-300s.log`):

| slice | probe result | full-cover result |
|---|---|---|
| 7 | PASS 33169 (15.72 s) | PASS 33169 (16.11 s) |
| 8 | PASS 30053 (16.00 s) | PASS 30053 (16.79 s) |
| 9 | PASS 18605 (7.26 s) | PASS 18605 (7.63 s) |
| 10 | PASS 8359 (1.88 s) | PASS 8359 (1.91 s) |

Probe and full-cover node counts agree exactly (deterministic binary); the
small time differences are machine noise. No subdivision or diagnosis was
needed: no slice was slow at the new cap (slowest 16.8 s).

## Comparison with cap 448146/100000 (drop-uniform transcript)

| slice | nodes @ 448146/100000 | nodes @ 4071/1000 |
|---|---:|---:|
| 0 | 6704043 | 5141423 |
| 1 | 820911 | 805779 |
| 2 | 309179 | 293543 |
| 3 | 159817 | 132225 |
| 4 | 79783 | 37053 |
| 5 | 104983 | 43081 |
| 6 | 127897 | 43797 |
| 7 | missing (>840 s) | 33169 |
| 8 | missing (>300 s) | 30053 |
| 9 | missing (>300 s) | 18605 |
| 10 | missing (>300 s) | 8359 |
| 11 | 37825 | 4709 |
| 12 | 6497 | 2897 |
| 13-29 | 2825..91 | 1321..91 (all <= old) |

Every present slice needs fewer or equal outer nodes at the tighter cap, and
the four previously missing slices close. Empirical node counts are not a
soundness argument; the soundness argument is the cap-direction audit
(README section 3).

## Verification pass

`python3 -B replay.py --run`, 2026-12-21 (full output: `logs/replay-run.log`):
rebuilt the binary from source with the pinned flags, compiled the cap-value
probe from the source's own helper lines (reproduced cap bits
`0x401048b439581064`, matching the Python binary64 mirror exactly), replayed
all 30 activation-window chord witnesses, and reran every slice one process at
a time. **All 30 slice counts reproduced exactly** (PASS lines identical to
the table above); all replay parts 1-6 passed. Single core throughout.
