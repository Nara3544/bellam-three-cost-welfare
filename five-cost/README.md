# Exact sharp guarantee with five seller costs

In the independent nonnegative, finite-mean, true-welfare model, with instance-dependent deterministic buyer-offering reserves and adverse buyer ties, the unrestricted five-cost sharp guarantee is the minimum of the five-parameter equal-revenue witness objective. Its value is approximately **83.0652346367797485951117411741309%**. The sharp ratio is rigorously between these two decimals:
```
0.83065234636779748595111741174130903241835294641819
0.83065234636779748595111741174130903241835294641820
```
The [algebraic characterization](DIAGONAL-UNIQUE.md) specifies the value exactly by a unique stationary root inside a rational box. Uniqueness here is **within the witness family**, not a classification of all unrestricted attaining instances. The exact guarantees for six or more seller costs are not evaluated here.

## Proof and replays

[Independent audit of unrestricted sharpness](GLOBAL-AUDIT.md).

1. [Preliminary guarantee](LOWER.md) and [its independent audit](LOWER-AUDIT.md).
2. [Outer localization](LOCALIZATION.md) eliminates inactive, bypassed, and off-box configurations.
3. [Local derivative certificate](LOCAL.md) forces any remaining strict violation to the diagonal.
4. [Gluing proof](SHARP.md) telescopes the witness tree and rules out the diagonal violation.
5. [Family proof](DIAGONAL.md), [independent audit](DIAGONAL-AUDIT.md), [algebraic isolation](DIAGONAL-UNIQUE.md) and [its independent audit](DIAGONAL-UNIQUE-AUDIT.md).
6. [The original rational upper witness](WITNESS.md) and [audit](AUDIT.md) are retained. The rational witness is not the exact algebraic minimizer.

Read the proofs before replaying. Python 3.10+ with NumPy, and a C++20 compiler with signed 128-bit integer support, suffice. From this directory:
```sh
python3 -B verify_24_29.py
python3 -B verify_localization.py
g++ -std=c++20 -O3 -fsanitize=undefined -fno-sanitize-recover=all verify_local.cpp -o verify_local
./verify_local
python3 -B verify_diagonal.py
python3 -B verify_diagonal_unique.py
python3 -B verify.py
python3 -B verify_independent.py
```
Do not disable assertions. These are exact interval or rational certificates and independent research audits; external peer review is not claimed.

## Sharp buyer support

[Sharp buyer-support theorem](../continuous/rate/SHARP-BUYER-SUPPORT.md) with [independent audit](../continuous/rate/BUYER-AUDIT.md): the joint worst-case infimum requires at least `1 + 2^(k-2)` buyer values for `k = 2, 3, 4, 5, 6` and for all sufficiently large `k`. This is not a uniform bound for each fixed non-extremal seller, and is not proved for all remaining intermediate integers. In the adverse convention the full extremizing pair at five and at six costs is unique up to common positive scale, by the equality classification and the respective audited family minimizers.
