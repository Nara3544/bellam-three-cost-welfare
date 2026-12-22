# Reproductions for the original-split audit

- [build_and_run.sh](build_and_run.sh) — builds the five audit binaries
  (teamb original, dropuni, witcap, v1 cap-reverted, v4 hardened-at-91/20)
  from the archived read-only sources into a work directory and runs
  requested slices single-core with timings. Usage:
  `bash build_and_run.sh <workdir> <slice> [slice ...]`.
- [lineage_diff.sh](lineage_diff.sh) — normalized pairwise diffs of the four
  order-split cover sources (teamB original, milestone, witness-cap,
  drop-uniform), showing the exact lineage differences.
- [results.log](results.log) — the recorded run log for this audit
  (2026-12-21, Apple M5 / Mac17,3, Apple clang 21.0.0, arm64, single core),
  including source SHA-256s, build flags, per-slice PASS lines with
  real/user times, documented-vs-reproduced comparisons, and the slice-7
  strength-ordering table.

See [../REPORT.md](../REPORT.md) for findings and [../OBJECTIONS.md](../OBJECTIONS.md)
for the formal objections.
