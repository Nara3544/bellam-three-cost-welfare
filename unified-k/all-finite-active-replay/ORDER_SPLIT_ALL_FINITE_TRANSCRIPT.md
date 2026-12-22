# All-finite active first-drop: exact native transcript

**Computational replay complete**, 30 unique closed slices and 12,413,588 visited outer nodes. Status is specific to the associated sign-cover input bounds. No new independent downstream theorem is asserted here, and the older inherited dependencies have not all been rerun.

Source `verify_order_split_all_finite.cpp`, SHA-256 `af40197b21f0b9e57b303e05a3c31396c92992eb36455b73102415ce4e211ed5`. Target \(K\le91/20\). GCC 14.2.0 x86_64, IEEE binary64 nearest, gradual underflow, FLT_EVAL_METHOD=0, no contraction/no fast math; guarded bit-neighbor implementation. Old groups 0–4 and 11–29 each exited zero; 5–7 were emitted by their own successful processes before the interrupted original 5–8 group lost its not-yet-emitted selector 8. No result from an incomplete selector was counted. The earlier partial archive preserved exact observed receipt lines and the restrictive source SHA. After session loss, only 8, 9 and 10 were relaunched under that same SHA. Each of those emitted a unique PASS with its actual process exit 0, and the batch returned 0. The completed raw recovery transcript is below.

~~~text
PASS 0 7907509
PASS 1 1251009
PASS 2 430149
PASS 3 167183
PASS 4 139823
PASS 5 122443
PASS 6 154187
PASS 7 217711
PASS 8 386425
PASS 9 730633
PASS 10 790309
PASS 11 97849
PASS 12 8245
PASS 13 3055
PASS 14 1455
PASS 15 1179
PASS 16 1031
PASS 17 769
PASS 18 471
PASS 19 437
PASS 20 315
PASS 21 289
PASS 22 251
PASS 23 249
PASS 24 121
PASS 25 107
PASS 26 103
PASS 27 99
PASS 28 91
PASS 29 91
~~~

### Recovery batch (raw output)

~~~text
input sha256 af40197b21f0b9e57b303e05a3c31396c92992eb36455b73102415ce4e211ed5
build 14.2.0 x86_64 g++ -x c++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math -fno-pie -S -o - -
START selector 8
START selector 9
START selector 10
RUNNING 180.1 s selectors 8,9,10
RUNNING 360.2 s selectors 8,9,10
RUNNING 540.4 s selectors 8,9,10
RUNNING 720.6 s selectors 8,9,10
RUNNING 900.7 s selectors 8,9,10
RUNNING 1080.9 s selectors 8,9,10
RUNNING 1261.0 s selectors 8,9,10
RUNNING 1441.1 s selectors 8,9,10
RUNNING 1621.3 s selectors 8,9,10
RUNNING 1801.4 s selectors 8,9,10
receipt selector 8 exit 0
PASS 8 386425
RUNNING 1981.6 s selectors 9,10
RUNNING 2161.7 s selectors 9,10
RUNNING 2341.9 s selectors 9,10
RUNNING 2522.0 s selectors 9,10
RUNNING 2702.1 s selectors 9,10
RUNNING 2882.3 s selectors 9,10
RUNNING 3062.4 s selectors 9,10
RUNNING 3242.5 s selectors 9,10
RUNNING 3422.7 s selectors 9,10
RUNNING 3602.8 s selectors 9,10
RUNNING 3782.9 s selectors 9,10
RUNNING 3963.1 s selectors 9,10
RUNNING 4143.2 s selectors 9,10
RUNNING 4323.4 s selectors 9,10
RUNNING 4503.5 s selectors 9,10
RUNNING 4683.6 s selectors 9,10
RUNNING 4863.8 s selectors 9,10
receipt selector 9 exit 0
PASS 9 730633
RUNNING 5043.9 s selectors 10
RUNNING 5224.1 s selectors 10
RUNNING 5404.2 s selectors 10
receipt selector 10 exit 0
PASS 10 790309
PASS ALL 3 MISSING 1907367
~~~

### Conventional reproduction

Compile the exact source with GCC C++17 `-O3 -ffp-contract=off -fno-fast-math`, on IEEE binary64 x86_64 nearest with gradual subnormals. Run with each single argument 0 through 29 independently; failing status, failed mode/bit/log checks, width or count guard, missing/duplicate PASS, or incorrect index cannot certify any part. A phased or parallel replay may be used to avoid rerunning completed slices, if a single source SHA and corresponding process receipts are archived.

For the analytic inputs, see same package `ORDER_SPLIT_ALL_FINITE.md`. In particular all costs \(k\ge8\) means a hypothesis of canonical full activation at the actual attained odds, not unconditional diagonal equality of all unrestricted finite distributions; earlier canonical attainment, ordered cutoff geometry, and SPLIT_JOINT regimes must be integrated separately. Ordinary binary64 directed operations do not assert a formal verification of the entire proof. Relative to the known exact unrestricted eight-cost result, this verifies precisely the previously tagged unfinished 30-slice arithmetic extension. The previously interrupted terminal inactivity run is not included in the results.

## Second replay

All 30 slices of the same source (SHA-256 above) were rebuilt with Apple clang
on arm64 (`-std=c++17 -O3 -ffp-contract=off -fno-fast-math`) on 2026-12-22. Each
exited 0 with the node count listed above, 12,413,588 in total. The eleven
slices of `../nine-lab/one-inactive` also matched. This checks the arithmetic
only; the inherited analytic inputs were not re-derived. The source agrees with
`../general-lab/drop-uniform/verify_order_split_drop_uniform.cpp` except for the
header comment and the larger cap 91/20.
