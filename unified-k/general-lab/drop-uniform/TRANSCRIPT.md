# Run record: count-free drop cover at cap 448146/100000

Source: `verify_order_split_drop_uniform.cpp`, SHA-256
`a3b3b14556ee66da3d5c3b4a656a6efd78907c9ff17adfc16aaee580dcd5e97f`.
Built with `g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off`
(Apple clang 21.0.0, arm64, IEEE binary64 round-to-nearest, gradual
underflow; the binary self-checks `FLT_EVAL_METHOD==0`, `fegetround()==FE_TONEAREST`
and the bit layout at startup). Run single-core: exactly one slice process at
a time, each with the single slice number as its only argument.

## PASS lines (all 30 slices — closed cover)

PASS 0 6704043
PASS 1 820911
PASS 2 309179
PASS 3 159817
PASS 4 79783
PASS 5 104983
PASS 6 127897
PASS 7 170335
PASS 8 267115
PASS 9 400573
PASS 10 274363
PASS 11 37825
PASS 12 6497
PASS 13 2825
PASS 14 1369
PASS 15 1123
PASS 16 1013
PASS 17 769
PASS 18 459
PASS 19 431
PASS 20 305
PASS 21 285
PASS 22 249
PASS 23 249
PASS 24 121
PASS 25 103
PASS 26 103
PASS 27 95
PASS 28 91
PASS 29 91

Total outer nodes: 9473002 (internal outer nodes only; inner P/h/B
subdivisions not counted, same convention as the witness-cap transcript).

## Provenance and wall-time caveat

All 30 counts were produced in this session with the final binary above,
one process at a time. Slices 0–8 and 11–29 come from the recorded batch
runs plus a full verification pass that reproduced every count exactly;
slices 9 and 10 were re-run first-hand after earlier budget-limited
attempts, giving PASS 9 400573 (848.5 s wall) and PASS 10 274363 (568.7 s
wall). A concurrent independent reproduction
(`../original-split/reproductions/results.log`, same source SHA-256, same
machine class and flags, single core) reproduced every overlapping count
exactly — slices 7, 8, 12, 29 among them — and independently obtained the
same 400573 / 274363 for slices 9 / 10 (2153 s / 1091 s wall under
contention). A separate concurrent piece-split run (`resume.py`,
`resume.log`, `checkpoints/`: 64 exact dyadic A-pieces per slice, unchanged
recursion) also closed slices 7–10 with different, larger counts
(1511760 / 1756754 / 1820210 / 1190210) because splitting before recursion
changes the subdivision tree.

Wall time in the hard band (slices 7–10) is highly sensitive to CPU
contention and throttling while node counts are deterministic: observed
wall times for identical counts ranged over 213–221 s (slice 7),
667–1712 s (slice 8), 849–2153 s (slice 9), 569–1427+ s (slice 10).
Earlier short-budget attempts (120 s, 290 s, 300 s, 840 s, 900 s) timed out
on slices 7–10; those timeouts were budget limits, not guard trips — no
width/node guard "stop" message was ever observed, and every slice
eventually returned PASS with the counts above. A timeout is not a
certificate of anything in either direction.
