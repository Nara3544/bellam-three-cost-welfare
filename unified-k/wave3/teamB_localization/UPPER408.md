# Splitting the upper comparison mesh

Use UPPER407 with odds cap 4.08. The same tail proof applies
because 2·2.7²·4.08³<1200 and the degree-five Taylor sum for
exp(1.7) exceeds 5.08. Both checks run in verify_upper408.py
or its generated S54 checker.

Before rescaling each old cell, insert its integer midpoint,
repeat the reference height and assign zero weight to the first
half. The second half carries the original weight subject to
UPPER407's clipping. Recompute both root floors. This is only
a proposal of trial records. The original S54 tests at the
raised cap certify all final intervals from scratch.

Run python3 -B verify_upper408.py. The replay gives 35 intervals,
21040 cells and minimum scaled margin 1213331870 trillionths.
This covers only S≥54. Applying the same construction at 4.10
hit the subdivision limit, so no such extension is claimed.
