# Eight-cost lower bound experiment

Target: prove a universal lower bound for independent buyers and at most
eight seller costs, with explicit treatment of adverse ties. A sufficient
milestone is 819612/1000000. The strict upper bound
819612280863820576/10^18 is for a single witness. The milestone would
leave a gap below 0.000028087 percentage points and would not imply H4.

## Baseline

Run from seven-cost using Python 3.12, assertions enabled:

    python3 -B verify_sources.py
    python3 -B upper.py
    python3 -B audit_upper.py

Replayed 55 hashes, 33 values, 35 cuts and 70 probes. The audit prints
0.822245276868055691... for the witness. The seven-cost theorem encloses
the optimum near 0.822245276868055537... . This is a smoke test only.

## Debate and acceptance

A1 global diagonal and A2 local curvature must specify the common domain.
B2 challenges their thresholds and C3's treatment of ties. B1 challenges
C1 (two inactive) and C2 (one inactive). Give objections by file and
equation and answer with a proof, a reproducible test or an explicit gap.
Record whether each exclusion requires attainment or stationarity.
Counterexamples to projection are not counterexamples to H4. No numerical
minimum can serve as a rigorous lower endpoint.

Budget in agent-hours: 20 for reproduction and transfer maps, 60 for
three research groups and 20 reserved for independent review. Initial
seven assignments request at most two hours each, not a usage report.
Independent review follows the actual proofs, checking denominators,
outward rounding, seams, missing boxes and the adverse tie convention.

The additional seven-cost global family test
`uv run --offline --with numpy --python 3.12 python -B verify_diagonal_lower.py`
in seven-cost passed with 64633 polynomial terms, tensor dimensions
(9,8,7,6,5,4,8), 1036 leaves and depth 47 for odds 4.620.

Run `python3 -B a2_hessian.py` here for the eight-cost local test.
The displayed endpoints differ by 3/2^18 per coordinate. The center
gradient and Hessian checks constrain only this box. No conclusion
about sellers outside the box follows from strong convexity there.
