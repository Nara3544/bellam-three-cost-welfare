# HALVES - exact first-ratio half split for the STREAM suffix

## Status and authoritative result

The authoritative result is [halves_results.json](halves_results.json).

**PASS_SUFFIX.** All 14 requested local ratio-Bernstein coefficient
polynomials are certified nonnegative on the closed seven-variable base cube
`[0,1]^7`, with variables in `(a_1,a_2,a_3,a_4,a_5,s,h)` order. Eight new
local controls were proved directly by exact Bernstein recursion. Six others
were proved by exact de Casteljau convexity from root controls proved in the
same run.

This is deliberately **not** a full-cube result:

- `requested_suffix_pass=true`;
- `full_cube_pass=false`;
- `full_polynomial_counterexample=false`.

The unsplit root control `(4,5,4,3)` remains exactly negative at the STREAM
witness point. The half-split result does not contradict or erase that
obstruction.

Only this note and the `halves_*` files listed below were added for this work.
No git operation or delegation was used.

## 1. Exact construction

At `r=5`, the builder has 3,914,258 sparse monomials and degrees

```
(9,8,7,6,5,7,6,5,4,3,6).
```

The four ratio axes have degrees `(6,5,4,3)`, hence ratio-control shape
`(7,6,5,4)`. The seven base axes have degrees `(9,8,7,6,5,7,6)` and
Bernstein shape `(10,9,8,7,6,8,7)`.

For a root ratio control `k`, write its exact coefficient polynomial as

```
B_k(z) = N_k(z) / d_k,
```

where `z` contains the seven free base variables and `d_k` is the positive
product of the ratio binomial denominators. The requested suffix is
`k_2=5, k_3=4, k_4=3`; the first root index `j=k_1` ranges from 0 through 6.

The first ratio axis is split at `x_1=1/2`. On the left half put
`x_1=u/2`; on the right half put `x_1=(1+u)/2`, with `u` in `[0,1]`.
For either side `s` and local first index `l`, exact de Casteljau subdivision
gives

```
B_{s,l}(z) = sum_j w_{s,l,j} B_{(j,5,4,3)}(z).
```

Every `w_{s,l,j}` is nonnegative and every weight vector sums exactly to one.
The implementation generates these vectors with the same recurrence as
`ratio_fiber.py`, but retains their exact rational values rather than rounded
integer lower controls.

`halves_certificate.py` clears all denominators and streams one local slice at
a time. It returns a positive integer `D` and an integer sparse polynomial `N`
such that the local coefficient polynomial is `N/D`. Only the seven-base-
variable accumulator and one converted base Bernstein array are retained; the
full 11-axis tensor is never allocated. Since `D>0`, proving `N>=0` proves the
local coefficient polynomial nonnegative.

The base conversion uses exact integer power-to-Bernstein conversion followed
by outward floor normalization with quantum `2^62-1`. Recursive de Casteljau
splits also round pair averages down. Thus a recursive PASS is a sound
nonnegativity certificate on the closed base cube, not a numerical minimum.

## 2. Root controls and conditional convexity reuse

The root order was `(4,5,6,3,2,1,0)` in the first index: the known negative
witness was checked first, followed by the previously unattempted index 5 and
the hard flat endpoint index 6. The table is sorted by first index for
readability. "Min control" is the minimum normalized root Bernstein control
before recursive subdivision; a negative entry there is not itself a
counterexample when the recursive proof subsequently passes.

| First root index | Status | Leaves | Max depth | Min control |
|---:|:---|---:|---:|---:|
| 0 | PASS | 2 | 1 | -6281079047 |
| 1 | PASS | 3 | 2 | -974182697 |
| 2 | PASS | 6 | 5 | -175789320 |
| 3 | PASS | 19 | 15 | -118352039 |
| 4 | NEGATIVE_AT_POINT | - | - | - |
| 5 | PASS | 39 | 20 | -38130970 |
| 6 | PASS | 118 | 25 | -61602439 |

The exact base point used for witness checks and ranking is

```
(1/524288, 29/256, 61/512, 65/512, 35/256, 3/2048, 1/8).
```

At this point the root `(4,5,4,3)` value is exactly

```
-42167401189918913000043713532562371347849825160083377586242174400999068644919169051765564131755
/
521481209941628438084722096232800809229175908778479680162851955034721612739414196782949728256,
```

which is negative and matches `stream_witness.json` exactly. It is therefore
excluded from every convexity reuse support. The other six root slices have
actual base-cube PASS records, not merely positive values at this point.

A local control is marked `PASS_BY_CONVEXITY` only when every root index in
its exact de Casteljau support has a PASS record. The local/root identity was
also checked exactly at the witness point for all 14 local slices. The small
case self-test additionally reconstructs the original polynomial by partition
of unity on both halves for `r=2,3`.

## 3. Hardest-new-control-first results

New controls were ordered by increasing exact rational value at the STREAM
base point, after removing controls reusable by proved convexity. This is a
deterministic testing heuristic, not a proof of global computational
hardness. The first new control was right-half `(4,5,4,3)`, with exact value

```
24666161933295548061519462708727418770966142784619743380052021419915752282193765032071888132861675
/
4171849679533027504677776769862406473833407270227837441302815640277772901915313574263597826048
```

(approximately `5912.5241387068709`). Its local support and weights are
exactly

```
root 4: 1/4, root 5: 1/2, root 6: 1/4.
```

Its cleared local denominator is `60`, it has `208748` sparse base monomials,
and its integer slice scale is `17394130441309663015488`. It passed directly
with 34 leaves, 67 nodes, and maximum depth 18.

The complete direct-proof order and results are below. Every tuple has suffix
`(5,4,3)`; only the first entry and half side vary.

| Order | Half | Local control | Leaves | Max depth | Nodes | Min normalized control |
|---:|:---|:---|---:|---:|---:|---:|
| 1 | R | `(4,5,4,3)` | 34 | 18 | 67 | -22891154 |
| 2 | R | `(3,5,4,3)` | 23 | 16 | 45 | -27364552 |
| 3 | R | `(2,5,4,3)` | 8 | 7 | 15 | -19215217 |
| 4 | R | `(1,5,4,3)` | 3 | 2 | 5 | -10282215 |
| 5 | R | `(0,5,4,3)` | 2 | 1 | 3 | -17998296 |
| 6 | L | `(6,5,4,3)` | 2 | 1 | 3 | -17998296 |
| 7 | L | `(5,5,4,3)` | 2 | 1 | 3 | -55097582 |
| 8 | L | `(4,5,4,3)` | 2 | 1 | 3 | -156498578 |

The six remaining controls passed by convexity:

| Half | Local control | Exact root support |
|:---|:---|:---|
| R | `(6,5,4,3)` | `[6]` |
| R | `(5,5,4,3)` | `[5,6]` |
| L | `(3,5,4,3)` | `[0,1,2,3]` |
| L | `(2,5,4,3)` | `[0,1,2]` |
| L | `(1,5,4,3)` | `[0,1]` |
| L | `(0,5,4,3)` | `[0]` |

The shared midpoint controls `R(0,5,4,3)` and `L(6,5,4,3)` were both proved
directly; no additional equality-reuse assumption was needed.

All complete exact numerators, denominators, local clearing denominators,
weight vectors, supports, conversion bounds, and proof statistics are stored
in `halves_results.json`.

## 4. Replay, independent checks, and resources

The final run used one core (all BLAS/OpenMP/MKL/vecLib thread environment
variables set to `1`), a depth guard of 80, scale bits 62, a 7200-second
deadline, and an RSS guard of 2800 MiB (`2936012800` bytes, or `2.734375`
GiB).

| Quantity | Final run | Clean replay |
|:---|---:|---:|
| Status | PASS_SUFFIX | PASS_SUFFIX |
| New direct controls | 8 | 8 |
| Convexity reuses | 6 | 6 |
| Elapsed seconds | 210.878900833 | 211.849167667 |
| Peak RSS bytes | 2256470016 | 2256322560 |
| Peak RSS GiB | 2.101501465 | 2.101364136 |

The final peak is below 2.8 GiB. The sparse build took `106.893479208`
seconds in the final run. There were 5951 resource-guard checks.

[halves_verify.py](halves_verify.py)
independently rebuilt the fixed-base `ratio_fiber.py` fiber and matched all
21 exact values (7 root plus 14 local). It also compared the final and replay
JSON records canonically, ignoring only timing and RSS fields; exact values,
proof statistics, supports, and status records matched. Its result is
[halves_verification.json](halves_verification.json).
The verifier does not claim to be an independent replay of the recursive
base-cube proof; that proof is generated and checked by the main certificate
and its self-tests.

The self-test passed exact de Casteljau weight checks, fast-versus-Fraction
evaluator agreement, both-half partition reconstruction for `r=2,3`, negative
root reuse blocking, and the existing `stream_certificate.py` software tests.

## 5. Objections and limits

1. **Suffix-only coverage.** One first-axis split has `2*840=1680` local ratio
   controls. This run certifies only the 14 with suffix `(5,4,3)`. It does not
   certify the other ratio controls, the full 11-variable cube, C1, H4, or a
   welfare bound.
2. **The root obstruction remains.** The exact negative root `(4,5,4,3)`
   slice still defeats the unsplit independent-slice nonnegativity strategy.
   A nonnegative convex combination on a half does not make that root slice
   nonnegative.
3. **Convexity is conditional.** Reuse requires a base-cube PASS for every
   root in the support. Fixed-point positivity, a negative root Bernstein
   control alone, or an unverified checkpoint status is not sufficient. The
   reported run reproved all six reusable roots itself.
4. **Ranking is not a proof.** Exact values at one rational base point choose
   the test order and detect witnesses. They do not prove positivity on the
   seven-dimensional cube; the separate recursive certificates do that.
5. **Non-strict scope.** Outward-rounded Bernstein certificates exclude
   negative values on their covered boxes but do not classify equality cases.
6. **No physical-coordinate or dependency bypass.** The polynomial coordinate
   map, adverse-tie reductions, conditioning steps, PAIR_TRANSFER premises,
   and other C1 dependencies are unchanged.
7. **Verification boundary.** The independent verifier checks exact fixed-
   base values and canonical replay records, not a second implementation of
   every recursive proof. No stronger independent-review claim is made.

## 6. Reproduction

Use Python 3.9+ with NumPy and assertions enabled. From any directory:

```sh
LAB=unified-k/eight-lab
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1

python3 -B "$LAB/halves_certificate.py" --self-test \
  --max-seconds 300 --max-rss-mb 2800

python3 -B "$LAB/halves_certificate.py" \
  --output "$LAB/halves_results.json" \
  --max-seconds 7200 --max-rss-mb 2800 --max-depth 80 --scale-bits 62

python3 -B "$LAB/halves_certificate.py" \
  --output "$LAB/halves_replay.json" \
  --max-seconds 7200 --max-rss-mb 2800 --max-depth 80 --scale-bits 62

python3 -B "$LAB/halves_verify.py" \
  --result "$LAB/halves_results.json" \
  --replay "$LAB/halves_replay.json" \
  --output "$LAB/halves_verification.json" \
  --max-seconds 300 --max-rss-mb 2800
```

Expected final statuses are `PASS` for the self-test, `PASS_SUFFIX` for both
full runs, and `PASS` for the verifier. A limited or interrupted run is not a
PASS; output files are initialized to `RUNNING` before work begins.

## 7. File manifest

- [HALVES.md](HALVES.md) - this note.
- [halves_certificate.py](halves_certificate.py) - streaming exact construction, root proofs, convexity reuse, hardest-first ordering, guards, and self-tests.
- [halves_results.json](halves_results.json) - authoritative final exact records.
- [halves_replay.json](halves_replay.json) - clean full replay.
- [halves_verify.py](halves_verify.py) - independent exact-value and canonical-replay verifier.
- [halves_verification.json](halves_verification.json) - verifier result.

## Combination with STREAM

Group by the last three ratio indices. For (5,4,3) both halves
are covered for all first-axis indices. Their Bernstein sums are
nonnegative for every first ratio, so this entire suffix contributes
nonnegatively after multiplying by the remaining three basis factors.
For other suffixes the original root controls suffice if certified.
599 prior passes include four superseded controls, leaving 595 of
833 required root controls. Run
`python3 -B stream_certificate.py --remaining-r5 --output stream_remaining.json`
for the other 238. Run `python3 -B coverage_r5.py` to count missing
indices (exit 1 if incomplete). This last command only checks logs.

## Subset completion and replay

The initial remaining-r5 process started before the reporting fix.
It can label 238 successes PARTIAL and report 602 further controls.
Keep its original output unchanged. For a completed log use
`python3 -B -c 'import json,stream_certificate as s; print(s.subset_status(json.load(open("stream_remaining.json"))["slice_results"]))'`.
The updated runner reports PASS_SUBSET for exactly those 238 successes,
keeping full_cube_pass false. The original 840 is the root tensor size.
Run `python3 -B test_remaining.py` to check subset accounting.
Neither this check nor coverage_r5.py verifies the recursive arithmetic.
Reproduce it using the STREAM root command, the HALVES direct runs
and the remaining-r5 command above.

## Completed combination

The initial remaining-r5 run finished all 238 controls successfully
(1732 leaves, maximum depth 18). The subset check above returns
PASS_SUBSET despite the historical PARTIAL label. The union check
reports 595 + 238 = 833 distinct required root passes, missing 0.
Together with both halves for the exceptional suffix this establishes
nonnegativity of the C1 polynomial on the entire 11-dimensional cube
at 454362/100000 by the Bernstein argument above. This is a combination
of the recorded computations. The index check does not recompute them.
The physical reduction is a separate obligation.
