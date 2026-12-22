# Nine seller costs: the diagonal exterior is closed

**Scope.** The true equal-profit threshold-tree ("diagonal") family with nine
seller costs, in the adverse-tie model.  Nothing here concerns unrestricted
sellers: `γ_9 = τ_D^(9)` is **not** proved.  This is a computer-assisted proof
relative to the inherited statements listed below.  It has had an AI
replay and review (last section), not a human or formal audit.

Notation: `z = (a_1,...,a_8, r)`, `A = Σ a_i`, `κ(z)` the own odds,
`D_K = C + dH − K G = G (κ − K)` with `G > 0`,
`K_w = 44814591370690667/10^16`, and `z9` the stationary root isolated in
[local-sharp](../local-sharp/NINE_LOCAL.md).

## Theorem

Every global minimizing nine-cost diagonal equals `z9`.  Hence
`τ_D^(9) = F(z9)`, with

    0.8175668239069014854613409629559547932914478684938624341724290736013254
      <= τ_D^(9) <=
    0.8175668239069014854613409629559547932914478684938624341724290736013255

(the enclosure of `F(z9)` proved in local-sharp).  In particular no minimizer
has `0.090 < a_8 < 0.248`, the range previously open.

## Inherited statements

| # | Statement | Source |
| --- | --- | --- |
| I1 | A minimizing diagonal exists, is interior (so stationary) and has `κ < K_w`. | exact witness + FAMILY-INTERIOR, as used in [ordered-candidate](../ordered-candidate/README.md) |
| I2 | At every minimizer `0 < a_1 < ... < a_8 < 3/10`, `9/25 <= A <= 79/100`, `1/50 <= r <= 113/500`. | [candidate domain](../ordered-candidate/NINE_CANDIDATE_DOMAIN.md), [order](../ordered-candidate/NINE_ORDER.md) |
| I3 | A stationary `z` with ordered hazards, `A` in that range, `κ <= K_w` and `‖z − c‖_∞ <= 1/32` lies in the local isolation box. | [local-capture-wide](../local-capture-wide/NINE_CAPTURE.md) |
| I4 | That box holds exactly one stationary point, `z9`, with the enclosure above. | [local-sharp](../local-sharp/NINE_LOCAL.md) |
| I5 | The signed-residual formula for `D_K` and the degree-two Taylor-model algebra with its positivity test. | [STABLE_RADIAL_PAIR](../k9-exterior/STABLE_RADIAL_PAIR.md), eight-cost engine as copied in `k9-exterior` |

**Not used:** the first stationary moment, the top-gap separations, the first
rank floor `a_1 > A/50`, the variance bounds, and both earlier exterior covers.

`c` in I3 is the same list of 18-digit references, rounded outward on the grid
`2^-42` and replaced by the dyadic midpoint, as in the capture checker.

## Argument

**Reduction.**  Let `z*` be a minimizer.  By I1, `D_Kw(z*) = G (κ − K_w) < 0`.
By I2, `a_8 >= A/8 >= 9/200 = 0.045` and `a_8 < 0.300`.  So it suffices to
cover the slabs `a_8 ∈ [0.045, 0.300]` of the box
`0 <= a_i`, `r ∈ [1/50, 113/500]`, cut by the order and sum conditions of I2,
and to show that each leaf either has `D_Kw > 0` everywhere (no minimizer) or
lies in the cube of I3 (any minimizer in it is `z9`, by I3 and I4).  Since a
minimizer exists, it is `z9`.

**Lemma 1 (why nine variables).**  Write a box as `z = m + ρ ∘ x`,
`x ∈ [-1,1]^9`, with `r` as the ninth Taylor variable.  I5 gives intervals for
`v, d_i, h_ij` and a number `g >= 0` with

    D_Kw(m + ρx) = v + Σ d_i x_i + Σ_{i<=j} h_ij x_i x_j + e(x),  |e| <= g.

The earlier exterior covers eliminated `r` through a worst-case pole bound
before modelling the hazards.  Keeping `r` as a variable is far sharper: on a
box of width `0.02` near the valley the model range is `[-0.005, 0.185]`
against a sampled true range `[0.076, 0.147]` and an interval-arithmetic range
`[-0.8, 1.3]` (floating diagnostics, not part of the proof).

**Lemma 2 (ellipsoid contraction).**  Choose the midpoint `H_0` of the Hessian
enclosure `H_ii ∋ 2 h_ii`, `H_ij ∋ h_ij`, and the midpoint `b` of the linear
coefficients.  Put `Δ_i = Σ_j radius(H_ij)`, `H = H_0 − diag(Δ)` and
`v_- = lo(v) − g − Σ radius(d_i)`.  On the cube,
`D_Kw >= q(x) = v_- + b·x + x^T H x / 2`, because
`x^T E x >= −Σ_i Δ_i x_i^2` for a symmetric `E` with `|E_ij| <= radius(H_ij)`.
Suppose interval elimination proves every pivot of `H` positive.  With
`x* = −H^{-1} b` and `q* = q(x*)`,

    q(x) = q* + (x − x*)^T H (x − x*) / 2.

If `q* > 0` then `D_Kw > 0` on the box.  Otherwise, by Cauchy–Schwarz,
`(x_i − x*_i)^2 <= (H^{-1})_ii (x − x*)^T H (x − x*)`, so every point with
`D_Kw <= 0` satisfies

    |x_i − x*_i| <= sqrt( −2 q* (H^{-1})_ii ).

The checker encloses `x*`, `q*` and `diag(H^{-1}) = Σ_k (L^{-1})_ki^2 / D_k`
from the `LDL^T` factors, takes an integer upward square root, and intersects
the box with the image.  Only points with `D_Kw > 0` are removed.  A pivot not
certified above the internal floor gives no deduction.  ∎

**Capture leaf.**  A box whose nine sides lie within exactly `1/32` of `c`
needs no derivative test: a minimizer in it is stationary (I1), ordered with
admissible `A` (I2) and has `κ < K_w`, so I3 applies.

**Arithmetic.**  All accept/reject decisions use signed integers on the grid
`2^-42`, outward rounding, `__int128` products and checked narrowing.  An
overflow or a refused reciprocal remainder yields no deduction and the box is
split.  Both closed children are visited.  The program exits nonzero on an
unsplittable box, a split limit, a depth limit or a leaf-count mismatch.
Floating point only chooses the bisection coordinate and whether to re-test a
contracted box before splitting.

## Cover

Twelve closed slabs tiling `a_8 ∈ [0.045, 0.300]` with shared endpoints
(rounded outward).  Order, sum and `r` ranges are those of I2.

| `a_8` slab | geometry | value | capture | contractions | splits | depth |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| .045–.070 | 0 | 1427 | 144 | 22 | 1570 | 17 |
| .070–.080 | 0 | 5614 | 703 | 0 | 6316 | 22 |
| .080–.085 | 0 | 7334 | 914 | 0 | 8247 | 24 |
| .085–.090 | 0 | 10807 | 1512 | 0 | 12318 | 25 |
| .090–.095 | 0 | 13570 | 1478 | 0 | 15047 | 25 |
| .095–.100 | 0 | 17090 | 2056 | 0 | 19145 | 26 |
| .100–.110 | 0 | 35720 | 4455 | 0 | 40174 | 28 |
| .110–.125 | 0 | 85286 | 0 | 122 | 85285 | 33 |
| .125–.150 | 48 | 50921 | 0 | 7253 | 50968 | 31 |
| .150–.200 | 227 | 54510 | 0 | 12032 | 54736 | 37 |
| .200–.248 | 367 | 31627 | 0 | 7496 | 31993 | 42 |
| .248–.300 | 524 | 21658 | 0 | 4572 | 22181 | 43 |

In every row `geometry + value + capture = splits + 1`.

## Replay

```sh
python3 -B run.py --inherited        # Python 3.10+, clang++ or g++ with __int128
```

`run.py` builds in a temporary directory, runs the slabs on three cores
(`--jobs`), checks the counts above, runs `test_exact.py`, runs two controls
that must fail, optionally replays the nine-lab dependency checkers, and writes
`results.json`.  The recorded run (Apple clang, arm64, three jobs) exited 0
with 347,980 splits; the slabs took about 16 core-minutes and the slowest
dependency replay (capture) about 3 minutes.  `--state DIR` keeps finished slabs for a restart.  One slab
alone:

```sh
clang++ -std=c++17 -O3 verify_nine_diagonal_value.cpp -o /tmp/cover
/tmp/cover 900 950        # units of 1/10000
```

**Tests** (regressions of the implementation, not part of the coverage):
`test_exact.py` compares the C++ Taylor enclosures and excluded leaves with an
independent `Fraction` evaluation of the literal threshold tree, and checks
Lemma 2 on random quadratic models with exact dyadic sample points.

**Controls.**  With comparison odds `4.6`, or without I3 on the slab containing
`z9`, the program ends `UNRESOLVED`, exit 1.  The second stops at a split
limit; it illustrates that the value test cannot replace capture at the root,
where `K_w − κ(z9)` is tiny.

## What remains for nine costs

The unrestricted reduction: the case of exactly two inactive positive ranks,
and the active-to-diagonal step at a cap at least `κ(z9)`. Exactly one inactive
rank is excluded in [single-all](../../general-lab/single-all/README.md),
conditional on its own inputs.

## Coordinator check

A second AI pass read this source, Lemma 2 and the statements of I2-I4, and
found no gap. It replayed the full cover, tests and controls (same counts), the
eight nine-lab dependency programs, and thirteen pair-order programs in
`eight-lab` (`first_pair_flow`, `first_pair_gain`, `second-pair/*`,
`third-pair/*`, `tail-pairs/*`; some need sympy). All exited 0. A separate
floating minimization of the threshold tree from about 2,100 random starts
reached only `z9`. This is not a human or formal audit, and the analytic proofs
behind I1 and I2 were read for their hypotheses only, not re-derived.
