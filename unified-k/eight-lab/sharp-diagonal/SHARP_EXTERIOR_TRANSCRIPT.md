# Exact native guard replay for the full sharp exterior

Source published as part of d6a0b202867dfce4df65f2a767d1b69958ab4562. Canonical SHA-256 c2e42f643072c06ad074dc02ce238d8711359636c3fe1e1bcae334176c7395f3.
Compiled exactly using `g++ -std=c++17 -O3`; executed all seven branches with exact deterministic guard and closed domain accounting. Batch order 6,0,1,2,3,4,5 exited 0. Separate batch 1,2,3,4,5 also exited 0 and returned identical counts. This is the guard-complete exterior replay, not the separate four central selectors or the off-diagonal arithmetic proof.

```
PASS branch 6 ; geometric/activation 7, scalar 0, first-order 0, Taylor 1944, captured 1476, splits 3426, depth 19
PASS branch 0 ; geometric/activation 99, scalar 0, first-order 1, Taylor 21440, captured 0, splits 21539, depth 37
PASS branch 1 ; geometric/activation 109, scalar 0, first-order 1, Taylor 27580, captured 0, splits 27689, depth 29
PASS branch 2 ; geometric/activation 712, scalar 165, first-order 6, Taylor 25450, captured 0, splits 26332, depth 31
PASS branch 3 ; geometric/activation 5, scalar 0, first-order 0, Taylor 11181, captured 0, splits 11185, depth 26
PASS branch 4 ; geometric/activation 3, scalar 0, first-order 0, Taylor 7686, captured 3174, splits 10862, depth 23
PASS branch 5 ; geometric/activation 6, scalar 0, first-order 0, Taylor 8576, captured 6899, splits 15480, depth 23
```
