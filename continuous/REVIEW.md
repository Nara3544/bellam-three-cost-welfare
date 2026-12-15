# Frozen 0.787 welfare lower-bound certificate

This is a companion to the computer-assisted mathematical proof in the 0.787 adaptive joint-coordinate note. The package contains every rational certificate leaf, not only the reserve mixture weights. The check is independent of the numerical solver used to discover supporting sites. It proves a lower bound, not the value of the sharp guarantee.

## Reproduce

Place the archive and the verifier in the same directory, then run:

    python3 bellam_adaptive_787_verify_frozen.py bellam_adaptive_787_frozen.json.gz

No external Python packages or installation are required. Do not pass `-O`. Tested with Python 3.12.16 on Linux. The verifier uses directed decimal basic arithmetic and properly enclosed correctly-rounded `Decimal.ln` and `Decimal.exp` calls at precision 42. It checks exact rational interval adjacency, all 74 class data, every outward inequality in all 4,230 buyer cells, and the final lower target 787/1000. The least certified lower enclosure is 0.787000334786467422549050575191175435621673.

## Integrity

- `bellam_adaptive_787_frozen.json.gz`: 5,727,664 bytes; SHA-256 `75b9f4acff6c03d25de2fd4dcfce629c7898249128d597b36276acefeda84c23`
- `bellam_adaptive_787_verify_frozen.py`: SHA-256 `1dee006f9f87e199f05ce291c5a6d888ab8ce70e52df33911b4c08ea77f9155b`

The frozen JSON is a single dictionary with exact mixture weights and rational cell proof records. The last entry of each nontrivial proof records exact rational lower profit floors, so nothing needs to be inferred from floating point. Gzip is for storage size only. Mathematical row validity and the coverage of the economics model are justified in the accompanying proof and audit.

The original mpmath outward-arithmetic reconstruction also separately produced `FULL PROOF VERIFIED 787/1000`. It used NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0 for the original search/replay; these are not dependencies of this frozen checker.

## Scope and review checklist

- [Mathematical proof and coverage](PROOF.md): nonnegative independent buyer values and seller costs of finite mean, including general distributions. The result holds for actual welfare and the paper's lesser relaxed welfare. This establishes a lower bound, not the exact optimum.
- Check normalization by mean seller cost; class partition and limiting cases; logarithmic supported inequalities and each rounding direction; and transfer from a pointwise mixture over reserves to at least one deterministic reserve.
- [Separate relaxed-welfare witness](RELAXED.md) and its `bellam_relaxed_counterexample*.py` checkers: refutes the relaxed equality asked in §7, not the actual sharp guarantee. On the same witness actual welfare is larger.
- [Quantitative finite approximation](FINITE-APPROXIMATION.md): relates the infimum over general sellers to the limit over finite supports with a uniform error bound. No sharp limit value is claimed.

The exact certificate and checker suffice for replay. The optional original reconstruction uses NumPy/SciPy/mpmath. The frozen verifier needs only the Python standard library.
