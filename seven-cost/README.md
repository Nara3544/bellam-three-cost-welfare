# Seven seller costs

The sharp worst-case welfare guarantee, over seller distributions with at most seven costs and unrestricted independent buyer values, is **about 82.22452768680555%**. The exact value is the minimum of the explicit equal-profit family in [the proof](SHARP.md). The verified enclosure for the ratio is

```text
0.82224527686805553773532258562829601032781477292846
0.82224527686805553773532258562829601032781477292847
```

Under adverse buyer tie-breaking, the worst pair is unique up to a common rescaling of all costs and buyer values. The buyer distribution has 33 distinct values. No smaller buyer support cap preserves the worst-case infimum. See [the statement and equality analysis](SHARP.md#1-problem-and-conclusions) for tie conventions and scope.

## How to review it

1. [Main proof and replay commands](SHARP.md): economic reduction, exact lower bound, and equality analysis.
2. [Family minimization](DIAGONAL.md) and [independent audit](DIAGONAL-AUDIT.md): exact enclosure and family uniqueness.
3. [Final coverage](CELL0-COMPLETE.md) and [independent coverage audit](CELL0-COVERAGE-AUDIT.md): source hashes, provenance, and completed exact runs.

This is a computer-assisted proof with independent component replays and source, coverage, and log audits. It has not undergone external peer review or full formal verification. It does not establish the sharp values at eight or more costs.

[Back to all results](../README.md)
