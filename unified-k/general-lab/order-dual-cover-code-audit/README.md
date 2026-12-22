# Code audit: order-dual-cover

Independent adversarial audit of `cover.cpp` (directed cover of the order dual, k=9, j=2).

## Verdict per item (PART A)

| # | Item | Verdict | Notes |
|---|------|---------|-------|
| 1 | Interval arithmetic (pad, sq, inv, iexp) | OK | EPS=4.5e-16 > u=2^-53; TINY=1e-290 covers subnormals; iexp remainder bound conservative |
| 2 | Jet formulas (product, square, reciprocal, exp) | OK | All second-derivative formulas verified by independent derivation |
| 3 | Gfun against README section 1 | OK | Matches check.py original formula; m, S, num all correct |
| 4 | remainder() closed formulas | OK | Second derivatives of a*G in π, π', λ verified; a<0 handled via K2; float tables rounded up |
| 5 | nodes() adjacency coverage | OK | All 8 corners per cell; diagonal cells covered; last row correct |
| 6 | dp() transitions, a<0, monotone max, PADV, nu*R | OK | v>=u-1 correct; PADV=1e-11 sufficient; -(nu*R).l correct |
| 7 | inadmissible() and shave() rigor | OK | All 5 tests are rigorous interval comparisons; shave conservative on Bad |
| 8 | main() slabs, bisection, threads, NaN | OK | Accounting check prevents lost boxes; NaN caught by magnitude checks |

## PART B: Independent reimplementation

Built with `clang++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math -pthread`.
Independent Python implementation (native float64) of the plain DP reproduced
the C++ program's plain values **exactly** (to 6 decimal places) on 6 boxes x 2 grids
= 12 comparisons, all matching. This validates the Gfun formula, DP transitions,
grid construction, and R function.

## PART C: Fault injection

Three faults injected into private copies:

| Fault | Description | check.py | unit.py | Bound diff |
|-------|-------------|----------|---------|------------|
| 1 | Sign flip in product rule 2nd deriv | NOT detected | DETECTED | -0.0006 to -0.003 |
| 2 | Drop θ remainder from outer loop | NOT detected | not tested | -0.00004 to -0.0006 |
| 3 | Shrink adjacency (u:c+1 → u:c) | NOT detected | not tested | -0.0001 to -0.0004 |

All three faults produce **lower** bounds (dangerous direction). check.py detects
none of them because its random admissible paths (max F ≈ 0.93) do not approach
the certified bounds (≈ 0.99) closely enough.

## Most serious problem

**check.py is insufficient as a regression test.** It passes on all three faulty
binaries. The faults cause underestimation of the bound by up to 0.003, which
could lead to false acceptance of boxes whose true bound exceeds 1. Only unit.py
catches fault 1 (jet derivative error); faults 2 and 3 (remainder computation
errors) are invisible to both check.py and unit.py.

## Commands and exit codes

```
# Build
clang++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math -pthread cover.cpp -o cover
# exit 0

# Run on critical box
./cover --box 0.054 0.062 0.0 0.02 0.5 0.55 0.0 0.03 0.9 1.0 --threads 2
# exit 0, bound 0.992129 at 72x44 (matches README)

# check.py on correct binary
python3 check.py ./cover 1 8
# exit 0, PASS

# check.py on fault1 (sign flip)
python3 check.py ./fault1 1 8
# exit 0, PASS (FAULT NOT DETECTED)

# unit.py on fault1
python3 unit.py ./unit_fault1 200
# exit 1, AssertionError (fault detected)
```

## Files

- `independent_f64.py` — independent float64 DP implementation
- `independent.py` — mpmath-based version with AD derivatives (slow)
- `fault1_sign.cpp`, `fault2_drop.cpp`, `fault3_adj.cpp` — faulty copies
- `cover_fixed_nu.cpp` — private copy with --nu flag for controlled comparison
- `build/` — compiled binaries (not part of the audit record)

## Coordinator follow-up, 2026-12-22

The finding about check.py is correct. `../order-dual-cover/rem.py` now compares
the node remainders with sampled second derivatives of the stage reward. With
seed 1 and 480 cells the real program has 0 violations, and faults 1, 2 and 3
have 133, 39 and 286. In the real program the largest ratio of needed to given
remainder is 0.996, so the test has little slack. The faulty copies were rebuilt
from the three source files above. `independent_f64.py` was read, not rerun.
