# Exact stdout rollup from two uniform bit-directed sequential batches

Source SHA-256 8d9d3e4bfe5357bc96a3e94720e61d26fc20300579f2bea15d9a35db720873bd. Built and run in Vetted read-only cloud with g++ (Debian 14.2.0-19) 14.2.0, x86_64 Linux, SSE2, FLT_EVAL_METHOD=0, IEEE binary64 nearest gradual underflow; C++17 -O3 -ffp-contract=off, default -fno-fast-math, -fno-pie for isolated assembler/link path. Each batch's invoking Python used subprocess.run(check=True) per independently executed slice and exited 0. The lines below are concatenated from the two tool streams in slice order, not a claim of having run the disk-writing driver in this environment.

## Batch 0 through 8, exit 0

```
PASS 0 7835841
PASS 1 1214603
PASS 2 420369
PASS 3 154563
PASS 4 110849
PASS 5 87955
PASS 6 95603
PASS 7 94161
PASS 8 87353
```

## Batch 9 through 29, exit 0

```
PASS 9 42917
PASS 10 12289
PASS 11 4777
PASS 12 1979
PASS 13 1259
PASS 14 1057
PASS 15 967
PASS 16 467
PASS 17 435
PASS 18 409
PASS 19 295
PASS 20 269
PASS 21 121
PASS 22 103
PASS 23 103
PASS 24 95
PASS 25 91
PASS 26 43
PASS 27 39
PASS 28 39
PASS 29 39
```

Total across the two batches: 30 distinct slices, 10,169,090 outer nodes. No nested cover comparisons or interval arithmetic guards were counted separately.
