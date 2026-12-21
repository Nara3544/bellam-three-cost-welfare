# Exact labeled central replay

The same C++ source hash is recorded in SHARP_CENTRAL.md. All four individual commands returned exit status 0; the chronological stdout lines were:

```text
PASS branch 0 0,0,0,5991,9573,3466,19029,21
PASS branch 2 0,0,0,9255,12917,3844,26015,22
PASS branch 3 0,0,0,11312,14336,3524,29171,22
PASS branch 1 0,0,0,7495,11523,3981,22998,22
BRANCH_EXIT 0 0 0 0
```

The omitted progress text contained no proof decisions. The independent exact Fraction identity replay also returned exit status 0: 200 one-higher equations and divided differences, 160 two-higher equations, and 300 nonroot-weight enclosure checks.
