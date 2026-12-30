# Uniqueness of worst-case distributions in bilateral trade

This research snapshot presents two computer-assisted proof candidates. For every finite integer k ≥ 2, with at most k seller costs, the proposed worst-case pair is unique up to common positive scaling. The seller uses exactly k costs including zero. The buyer has no support restriction in the optimization.

Costs and values are independent, nonnegative, and have finite means with positive expected first-best welfare. The seller accepts equality. Among profit-maximizing offers the buyer chooses the smallest acceptance probability and declines trade at zero maximum profit. The reserve is optimized for each distribution pair.

## Reading guide

- [Main argument](astra29-bellam/README.md) covers k ≥ 2. See the [proof map](astra29-bellam/GUIDE.md) and [uniform argument for k ≥ 8](astra29-bellam/single/PROOF.md).
- [Second argument](astra29-free/README.md) covers k ≥ 8, splitting at k = 200 and 201.
- [Economic reduction](audit-independent-economics/REPORT.md), [uniform and small cases](audit-independent-single/REPORT.md), and [second argument](audit-independent-free/REPORT.md) document three AI audits. Read the caveats on normalization, endpoint conventions, pivot thresholds and the monotonicity check for the step bound.

The reports support the claims within their stated scope. Some checks reuse the original evaluators. External peer review and formal verification remain open. The two noon25 documents are historical references. Detailed notes are in Japanese.

## Reproduction

Run from this directory in a disposable checkout because scripts replace logs. Use Python 3 and a C++20 compiler. See [main verification guide](astra29-bellam/REVIEW.md) and [second verification guide](astra29-free/VERIFICATION.md) for assumptions and additional checks.

```sh
(cd astra29-bellam && ./together.sh)
(cd astra29-free && python3 -B replay.py --jobs 3)
(cd astra29-free && sh general/replay.sh --jobs 3)
bash audit-independent-economics/replay.sh
```

The first command covers k ≥ 8. The economic audit includes small-case checks. Audit copies preserve the sources used for review. Temporary builds, scratch experiments and third-party paper copies are omitted.
