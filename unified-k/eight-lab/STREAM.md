# STREAM — low-memory exact C1 `r=5` full-ratio slices

## Status and scope

This note accompanies `stream_certificate.py`, a single-core, exact-integer
streaming certificate for the C1 eight-cost INACTIVE-MULTIPLE polynomial with
`k=454362`, `t=100000`, `total_positive=7`, and `r=5` (`j=2`).  It keeps the
four independent profit-ratio axes free.  It does not allocate the full
11-axis Bernstein tensor.

**Full-run status: UNDECIDED; no full C1 PASS is claimed.**  The authoritative
checkpoint is `stream_full_r5.json`: 600 controls were attempted, 599 passed,
and control `(4,5,4,3)` stopped at the depth-80 guard.  The remaining 240
controls were not attempted in that run.  The separately completed last-control
run is only a `PASS_SLICE`, not a full-cube proof.  An exact witness below
shows that the hard root slice is genuinely negative at a rational base point,
so increasing the seven-axis depth cannot prove that slice.

Only this `STREAM.md` and files whose names begin with `stream_` were added for
this work.  No git operation or delegation was used.

## 1. Exact slice construction

For general `r`, the C1 builder has variables

```
(a_1,...,a_r, s, x_1,...,x_(r-1), h),
```

where `x_i` are the independent successive profit ratios.  At `r=5` there are
11 variables: five hazard axes, `s`, four ratio axes, and `h`.  After extracting
one ratio Bernstein control, the remaining seven axes are
`(a_1,...,a_5,s,h)`.

The replayed full sparse polynomial has:

| Quantity | Measured value |
| :--- | ---: |
| Monomials | 3,914,258 |
| Degrees in all 11 axes | `(9,8,7,6,5,7,6,5,4,3,6)` |
| Ratio-control shape | `(7,6,5,4)` |
| Ratio controls | **840** |
| Occupied ratio-power tuples | 165 |
| Distinct seven-axis monomials | 209,280 |
| Seven-axis Bernstein shape | `(10,9,8,7,6,8,7)` |
| Seven-axis `int64` array | 13,547,520 bytes (12.92 MiB) |
| Hypothetical full `int64` tensor | 11,379,916,800 bytes (10.60 GiB) |

The 840 count follows directly from the measured degrees, `7*6*5*4`; it
corrects the 360-block estimate in the older C1 note for this builder.  The
full-tensor figure is only the raw `int64` storage, before object-array and
temporary allocations.

For a ratio power tuple `q` and control tuple `k`, define

```
A_i(k_i,q_i) = binom(n_i-q_i, k_i-q_i)   if q_i <= k_i,
               0                         otherwise,
d_k = product_i binom(n_i,k_i).
```

If `c_(m,q)` is an integer coefficient of the full polynomial, with `m` the
seven remaining exponents, the exact rational slice is

```
B_k(m variables) = N_k(m variables) / d_k,
N_k = sum_(m,q) c_(m,q) * product_i A_i(k_i,q_i) * monomial_m.
```

`make_slice` computes one such `N_k` at a time using unbounded Python integers.
The denominator is positive and is cleared for the sign proof.  The full
polynomial is the sum of `B_k` times the corresponding nonnegative ratio
Bernstein basis polynomials.  Consequently, nonnegativity of every `B_k` on
the closed seven-axis cube proves nonnegativity on the full closed 11-axis
cube.  This is a sufficient certificate, not a numerical minimization.

At the last control `k_i=n_i`, every `A_i(n_i,q_i)=1` and `d_k=1`; thus the
last slice sums all ratio powers and is exactly the flat (`x_i=1`) polynomial.
This provides an independent comparison against `c1_verify_flat.py`.

## 2. Outward rounding and recursive proof

For a nonzero integer slice, let `C_k` be the sum of the absolute values of its
aggregated monomial coefficients.  The converter forms the exact power-to-
Bernstein numerator with Python integers and then writes

```
L_k[index] = floor(X_k[index] * (2^62-1) /
                   (C_k * product_i binom(n_i,index_i))).
```

Every normalized basis-conversion entry is in `[0,1]`, so the absolute value
of the exact normalized coefficient is at most `C_k`; the explicit `[-Q,Q]`
check, with `Q=2^62-1`, guards that invariant.  Floor division is outward for negative as
well as positive values.  Each slice uses its own positive scale because no
rounded values are combined across slices; this is valid independently of the
older checker’s common-scale implementation.

The prover applies de Casteljau bisection to the seven remaining axes.  Both
children are required.  Pair averages are rounded down, preserving lower
bounds under convex combinations.  An explicit depth-first stack releases each
parent before descending and retains only pending siblings, avoiding the
large parent-frame retention of naive recursion.

An exact zero slice or a slice with only nonnegative power coefficients is an
immediate proof.  Otherwise, a negative control at the depth limit raises
`UNDECIDED`; it is never treated as a PASS.  A negative Bernstein control is
not by itself a counterexample to the polynomial.

## 3. Arithmetic, memory, and outcome guards

* The default RSS limit is 2800 MiB, below 3 GiB.  `resource.ru_maxrss` is
  checked before and after the build, during long slice generation, at every
  conversion axis, and at split/proof nodes.  Exceeding it produces `ERROR`.
* The default deadline is 10,800 seconds (three hours).  Expiration produces
  `UNDECIDED`, not PASS.  The separate stress run used a 900-second deadline.
* BLAS/OpenMP/MKL/vecLib thread environment variables are set to one before
  NumPy is imported.
* Before every `int64` de Casteljau addition, the minimum and maximum are
  checked.  With `Q=2^62-1`, two same-sign endpoints sum to at most
  `2^63-2` in magnitude, so the signed 64-bit addition is representable.
  Larger values raise `GuardError`; the self-test includes an overflow case.
* Denominators and divisor products are checked for positivity and `int64`
  representability.  Normalized coefficients outside `[-Q,Q]` raise an error.
* The output file is initialized to `RUNNING` before the build, replacing any
  stale result.  Arithmetic, memory, and unexpected failures produce `ERROR`;
  an interrupted run cannot leave a newly written PASS behind.
* `PASS` is reserved for an unrestricted run in which every ratio control and
  every recursive leaf passes.  `PASS_SLICE`, `PARTIAL`, `UNDECIDED`, and
  `ERROR` all have `full_cube_pass=false`.

The self-test uses exact `Fraction` partition-of-unity reconstruction at
`r=1,2`, a deliberate negative polynomial, an `int64` overflow attempt, and an
outward-rounding example.  It prints PASS only for those software tests, not
for the C1 theorem.

## 4. Measured benchmarks

All rows below use the final `2^62-1` quantum and the streaming prover.  Times
include the sparse build; the last-control row also reports the slice time
separately.

| Case | Controls passed | Leaves | Max depth | Elapsed | Peak RSS | Outcome |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| `r=1` | 1/1 | 8 | 5 | 0.003 s | 24.5 MiB | full PASS |
| `r=2` | 4/4 | 34 | 7 | 0.020 s | 25.5 MiB | full PASS |
| `r=3` | 20/20 | 138 | 11 | 0.472 s | 32.0 MiB | full PASS |
| `r=4` | 120/120 | 662 | 16 | 30.828 s | 154.7 MiB | full PASS |
| `r=5`, requested last control `(6,5,4,3)` | 1/840 | 118 | 25 | 113.442 s total; 15.004 s slice | 1825.6 MiB | **PASS_SLICE only** |
| `r=5`, root stream stopped at `(4,5,4,3)` | 599/840 passed; 600 attempted | 1803 certified | 17 passed; 80 at stop | 3010.127 s | 2001.8 MiB | **UNDECIDED** |

The `r=1,2` leaf counts reproduce the older no-pre-split full-cube counts
exactly.  For `r>=3`, the older C1 driver additionally pre-splits ratio axes,
so its leaf totals are not directly comparable.

As a targeted check, the independent flat `r=5` builder has the same 204,027
slice monomials and scale `641967658253934671232` as the streamed last slice.
The streaming conversion/proof reproduced minimum control `-61602439`, 118
leaves, and depth 25.  That direct flat test peaked at 529 MB; the older flat
checker replay peaked at about 4.9 GB.  The full streamed last-control run
released the source sparse polynomial after extraction and stayed below the
2800 MiB guard.

### Exact negative-slice witness

The hard root control `(4,5,4,3)` is not merely a deep rounding case; it also
shows that the requested last tuple was not the hardest root control.
`stream_witness.py` independently aggregated its 177,098 integer coefficients,
obtained exactly the same dictionary as `make_slice`, and evaluated the
rational slice at the following point in `(a_1,...,a_5,s,h)` order:

```
(1/524288, 29/256, 61/512, 65/512, 35/256, 3/2048, 1/8).
```

The exact value is negative (approximately `-80.860825636725977`); the full
numerator and denominator are recorded in `stream_witness.json`.  The witness
run used 115.091 seconds and 1825.8 MiB peak RSS.  Therefore this particular
root ratio-Bernstein coefficient polynomial is negative inside the closed
seven-axis cube, and no amount of seven-axis bisection can certify it as
nonnegative.

This is **not** a counterexample to the full 11-variable polynomial: the full
polynomial also contains the other ratio Bernstein coefficients, weighted by
nonnegative basis functions.  It does prove that the root-level independent-
slice sufficient strategy cannot complete C1.  A full proof needs ratio-axis
subdivision with fresh local rational slices, a joint ratio/base certificate,
or a different bound.  Merely increasing the base depth or the fixed-point
quantum cannot repair a genuinely negative slice.

### Estimates, not bounds

The last-slice JSON records a naive extrapolation of approximately 12,702
seconds (3.53 hours) for all 840 controls, using 15.004 seconds per control.
The stopped full checkpoint records a mechanical mean-based estimate of
4,167.976 seconds (69.47 minutes), with 240 controls remaining.  These are
estimates, not upper bounds: control difficulty varies, the last slice is a
stress case rather than a proven maximum-cost oracle, and the full-run
estimate cannot overcome the exactly negative hard slice.  No estimate is used
as evidence of nonnegativity or as a claim that the root strategy can finish.

## 5. Reproduction

From this directory, with Python 3.9+ and NumPy:

```sh
python3 -B stream_certificate.py --self-test
python3 -B stream_certificate.py --r 1 --output stream_tiny_r1.json
python3 -B stream_certificate.py --r 2 --output stream_tiny_r2.json
python3 -B stream_certificate.py --r 3 --output stream_tiny_r3.json
python3 -B stream_certificate.py --r 4 --output stream_tiny_r4.json
python3 -B stream_certificate.py --r 5 --last-only --max-seconds 900 \
  --output stream_last_r5.json
python3 -B stream_witness.py --max-seconds 300 --output stream_witness.json
python3 -B stream_certificate.py --r 5 --max-seconds 10800 \
  --max-rss-mb 2800 --output stream_full_r5.json
```

Useful limited diagnostics are `--max-slices N`, `--ratio-control k1 ...`,
`--convert-only`, `--max-depth N`, and `--scale-bits N` (20 through 62).
`--convert-only` is a benchmark and can never produce a full PASS.

## 6. C1, PAIR_TRANSFER, and dependency boundaries

The present root stream does **not** close the computational coordinate-cube
gap in C1 §3.3.  A completed full stream with a valid ratio-subdivided or
joint certificate would close that gap: all independent ratio regions, rather
than only the fixed-ratio grid, would have exact nonnegativity certificates.
It would then address the specific full-cube objection in C1 §7.3 and remove
the fixed-grid limitation for the polynomial coordinates.  The exact negative
root slice reported above is an obstruction to the simpler independent-slice
route, not a counterexample to the full polynomial.

It would **not** by itself prove the physical coordinate map requested in C1
§7.4, the canonical finite-test reduction, adverse-tie handling, K-monotonicity,
the conditioning step through the seven-cost guarantee, or global H4.  The
certificate is non-strict: it excludes strict polynomial violations but does
not classify equality cases.

PAIR_TRANSFER is a different attaining-seller argument.  Its chain includes
the inactive attaining reduction, `l=2` and five live positions, the prefix
score ceiling, high equality `J=1`, the relevant `Q` bound, and the seven-cost
INACTIVE-ONE cone inequality; see `PAIR_TRANSFER.md` and
`AUDIT_PAIR_CHAIN.md`.  A C1 polynomial PASS proves none of those premises and
therefore does **not** bypass or repair PAIR_TRANSFER’s upstream dependencies.
The audit’s “no circularity” conclusion is conditional on that cited graph, not
an unconditional global proof.

The stream may be independent of PAIR_TRANSFER’s particular wave3/cone route
as an alternative C1 strict-high-test certificate, but only after C1’s own
physical reduction and coordinate map are independently established.  In the
current state, no such bypass is claimed.  In particular, a full C1 PASS would
not make the attaining-seller PAIR_TRANSFER argument unnecessary for its own
branch, and would not turn either result into an unconditional eight-cost
welfare theorem.

## 7. File manifest

* `STREAM.md` — this note.
* `stream_certificate.py` — exact slice generator, checked converter, prover,
  self-tests, guards, and checkpoint writer.
* `stream_tiny_r1.json`, `stream_tiny_r2.json`, `stream_tiny_r3.json`,
  `stream_tiny_r4.json` — final small-case replays.
* `stream_last_r5.json` — completed requested last-control stress result.
* `stream_full_r5.json` — authoritative stopped full-run checkpoint.
* `stream_witness.py`, `stream_witness.json` — independent exact negative-slice
  witness and its reproduction script; not a full-polynomial counterexample.

## Exact resolution at the witness base

Run `python3 -B ratio_fiber.py`. Substitute the seven rational coordinates
of stream_witness.py before expanding the four remaining variables.
For a power j the degree-n Bernstein coefficient at index i is
binom(i,j)/binom(n,j). The unique negative control matches the stored
rational witness exactly. Split the first ratio at one half using
exact de Casteljau averages. All 840 controls on each half exceed
4739235 on the left and 5324 on the right, in the original cleared
polynomial units. Nonnegative Bernstein weights sum to one, so the
polynomial exceeds 5324 for every ratio tuple at this fixed base.
Splitting just one of the other three axes preserves the negative
control at its right endpoint. The seven base coordinates remain
fixed throughout this test. It does not certify other bases.
