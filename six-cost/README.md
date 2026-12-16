# Six costs: exact reduction of the unrestricted guarantee
In the adverse-tie true-welfare model, the unrestricted six-cost guarantee equals the infimum of the explicit six-parameter rational objective `B/(B+L)` of [the equal-profit seller and buyer tree](SHARP.md). This is an exact reduction, not a completed evaluation or uniqueness theorem for that infimum. Verified bounds are `2367/2867 ≤ γ₆ < 0.825755239738097308047643`.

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
