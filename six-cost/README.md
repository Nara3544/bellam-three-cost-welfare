# Six costs: exact reduction of the unrestricted guarantee
In the adverse-tie true-welfare model, the unrestricted six-cost guarantee equals the infimum of the explicit six-parameter rational objective `B/(B+L)` of [the equal-profit seller and buyer tree](SHARP.md). The unrestricted value is now enclosed between `0.82575523973809726388086715745001257022322175013792` and `0.82575523973809726388086715745001257022322175013793`. The rational objective has a unique global minimizer within the explicit family. Uniqueness of the unrestricted adverse pair uses the separate equality theorem linked below.

- [Assembly and telescoping proof](SHARP.md)
- [Inactive prefixes](INACTIVE.md), [bypasses](BYPASS.md), [ordered localization](ORDERED.md), [local ascent to the diagonal](LOCAL.md), and [diagonal lower bound](DIAGONAL-LOWER.md)
- [Independent mathematical audit and replays](AUDIT.md)

Run the Python checkers with NumPy, and compile the C++20 checkers with assertions enabled. From this directory:

```sh
python3 -B verify_upper.py
python3 -B verify_diagonal_lower.py
python3 -B verify_inactive.py
python3 -B verify_bypass.py
g++ -std=c++20 -O3 -march=native -fopenmp verify_ordered.cpp -o verify_ordered
set -o pipefail
OPENBLAS_NUM_THREADS=1 python3 -B verify_ordered.py | OMP_NUM_THREADS=4 ./verify_ordered
g++ -std=c++20 -O3 -fsanitize=undefined -fno-sanitize-recover=all verify_local.cpp -o verify_local
./verify_local
```

The widened local checker was independently replayed under UBSan: 4,014,073 calls, maximum depth 35; 61,511 inactive, 275,862 strict-score, and 1,669,664 derivative leaves. External peer review is not claimed.

## Final 50-decimal evaluation

See [coarse localization](DIAGONAL-LOCALIZATION.md), [fine localization](DIAGONAL-FINE.md), [Hessian certificate](DIAGONAL-HESSIAN.md), [integrated independent audit](DIAGONAL-AUDIT.md), and [independent physical-price and Hessian cross-check](DIAGONAL-CROSS-AUDIT.md).

```sh
set -o pipefail
python3 -B verify_diagonal_localization.py
g++ -std=c++20 -O3 -fsanitize=undefined -fno-sanitize-recover=all verify_mvt.cpp -o verify_mvt
OPENBLAS_NUM_THREADS=1 python3 -B verify_mvt.py | ./verify_mvt
python3 -B verify_diagonal_hessian.py
```

## Sharp buyer support

[Sharp buyer-support theorem](../continuous/rate/SHARP-BUYER-SUPPORT.md) with [independent audit](../continuous/rate/BUYER-AUDIT.md): the joint worst-case infimum requires at least `1 + 2^(k-2)` buyer values for `k = 2, 3, 4, 5, 6` and for all sufficiently large `k`. This is not a uniform bound for each fixed non-extremal seller, and is not proved for all remaining intermediate integers. In the adverse convention the full extremizing pair at five and at six costs is unique up to common positive scale, by the equality classification and the respective audited family minimizers.
