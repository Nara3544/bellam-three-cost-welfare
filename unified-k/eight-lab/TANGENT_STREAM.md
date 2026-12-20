# TANGENT_STREAM — capped DAG/Bernstein streaming pilot

**Status: PASS_PILOT and PASS_VERIFICATION for the explicitly limited scopes below. No whole-cube, exterior, global diagonal-welfare, off-diagonal, or unrestricted-`gamma_8` claim is made.**  
**Scope:** `unified-k/eight-lab`, the eight-cost equal-profit diagonal tangent-cut2 polynomial `N` at `K*=204903/45097`, with variables `(a_1,...,a_7,s)`. All verdict arithmetic is exact `Fraction`/integer arithmetic. No git actions or delegation were used.

## 1. Question and relationship to the existing work

[DIAG_TANGENT_CUT2.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/DIAG_TANGENT_CUT2.md) gives a 1,376-node division-free `Poly` DAG with exact degrees

```
(14,14,13,11,9,7,3,15)
Bernstein shape = (15,15,14,12,10,8,4,16)
entries = 193,536,000.
```

The old dense route needs a power-coefficient array and forms the global binomial guard `794,991,001,396,181,990,400`, which is `344.772388328...` times `2^61`. [diag_tangent_cut2.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/diag_tangent_cut2.py) supplies the DAG, rational tangent replay, and exact interval semantics. [stream_certificate.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/stream_certificate.py) demonstrates ratio-slice streaming, but still converts each slice through a dense object array and a divisor tensor. [OUTER.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/OUTER.md) records the related lesson that subdivision time, rather than RSS alone, can be the limiting factor.

This pilot is independent of the parent's scaled dense power-tensor/per-axis outward conversion. It asks whether specializing the DAG first and evaluating its operations directly in the Bernstein basis can produce useful slices without either dense structure. It also tests exact interval sign rules where tangent factors can be negative.

## 2. Exact sparse Bernstein producer

The implementation is [tangent_stream.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/tangent_stream.py). A `BPoly` stores a structural degree tuple `n_i` and a sparse map from multi-indices `k` to exact normalized coefficients `c_k`:

```
p(x) = sum_k c_k prod_i B_{k_i,n_i}(x_i),
B_{k,n}(x) = binom(n,k) x^k (1-x)^(n-k).
```

Zero coefficients are implicit. The producer never constructs a dense power-coefficient array.

### 2.1 DAG operations

* A constant or fixed variable is a degree-zero sparse constant.
* A free variable on an affine physical interval `x=lo+(hi-lo)t`, with local `t in [0,1]`, has degree-one Bernstein controls `lo,hi`. Thus unit slices and affine subbox slices use the same code.
* Addition first elevates both operands to the componentwise maximum degree and then adds their sparse maps.
* Multiplication adds degrees componentwise and uses the direct product identity, independently on every axis:

```
B_{i,m}(x) B_{j,n}(x)
  = [binom(m,i) binom(n,j) / binom(m+n,i+j)] B_{i+j,m+n}(x).
```

For a multivariate pair of coefficients, the weight is the product of these **local per-axis ratios**. No global binomial product or dense divisor tensor is formed by the multiplication routine. The legacy global guard is computed only as a diagnostic in the result JSON and is not used by the producer.

Degree elevation uses the exact identity

```
B_{i,n} = (n+1-i)/(n+1) B_{i,n+1}
          + (i+1)/(n+1) B_{i+1,n+1},
```

applied one axis and one degree at a time. This avoids converting through power coefficients even for addition.

### 2.2 Scope caps and streaming

Before compilation, `specialized_degree` computes a structural root-degree upper bound. If its tensor shape exceeds `--max-root-entries`, production stops before allocating coefficient maps. Additional caps cover per-node shape, attempted pair products, operations, time, cache coefficients, and RSS. The cache is an LRU measured in retained coefficients; eviction is safe because `BPoly` values are immutable, although eviction can increase recomputation time.

`coefficient_stream` yields every root coefficient in lexicographic order, including implicit zeros, and `stream_summary` hashes the exact stream while counting negative controls. This is **output-side streaming**, not a claim of constant-memory full-tensor compilation: the root sparse map and cached intermediate maps still exist during production. That distinction is essential when interpreting the full-domain cost below.

A nonnegative control vector proves nonnegativity on the local box. A negative control is labeled `UNDECIDED_NEGATIVE_CONTROLS`; it is not treated as a counterexample or as a pass.

## 3. Exact interval and negative-factor rules

The same file contains an independent exact `Interval` implementation. Multiplication takes the minimum and maximum of all four endpoint products, including when either factor straddles zero. For an interior box, if exact DAG evaluation gives `N_lo>0` and `Q_lo>0`, then

```
residual = N/Q >= N_lo/Q_hi > 0.
```

On the full closed cube, `Q` can vanish (in particular on `s=0`), so a polynomial sign for `N` alone is not a rational-residual certificate there.

### 3.1 Guarded tangent terms

The pilot rebuilds `N` as `H_K G + sum_r R_r`, retaining each tangent factor `T_r` separately. On the open diagonal, the corresponding actual cut2 contribution `A_r^*` is nonnegative and the tangent contribution `A_r T_r` is a lower bound. Define the guarded contribution by

```
g_r = 0          if T_r <= 0 on the box,
g_r = A_r T_r    otherwise.
```

In both cases `g_r <= A_r^*`: in the first case zero is below the actual nonnegative contribution; in the second the tangent inequality applies. Therefore the guarded sum is a valid lower bound on the actual cut2 residual. If an interval has `T_r.hi<=0`, the term is dropped; otherwise the original tangent term is retained, including when its interval straddles zero. The construction is used only on boxes asserted to be strictly interior, where the open-cube factor signs and `Q>0` argument apply. It is not extended to degenerate faces.

## 4. Verification performed

### 4.1 Tiny exact tests

`python3 -B tangent_stream.py self-test` passed tests for:

1. exact degree elevation;
2. direct multiplication with a sign-indefinite factor;
3. multivariate elevation/product evaluation;
4. four-endpoint interval multiplication with two negative/sign-indefinite factors;
5. affine-variable Bernstein controls; and
6. exact shared-DAG replay under a tiny LRU cache that forces evictions.

### 4.2 Pointwise and tensor-grid basis checks

Every completed real-DAG production case replayed eight exact rational local points, including endpoints, interior points, and deterministic pseudo-random points. For each point, the original `Poly.eval` value and the normalized Bernstein-basis value were asserted exactly equal.

For the 1D, 2D, and affine 2D cases, the pilot additionally checked every point of a tensor grid with `n_i+1` distinct abscissae in axis `i` (15, 225, and 225 points respectively). A polynomial with per-axis degree at most `n_i` that agrees on such a grid is identical by induction on the axes; these are identity checks, not sampling evidence. The 3D grid was deliberately skipped by the 225-entry routine cap.

### 4.3 Independent coefficient-wise verifier

[tangent_stream_verify.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/tangent_stream_verify.py) is a separate capped reference implementation. It compiles the same specialized DAG with independent sparse **power** arithmetic, then expands each Bernstein basis polynomial using

```
B_{k,n}(x) = binom(n,k) sum_{j=0}^{n-k} (-1)^j binom(n-k,j) x^(k+j)
```

and compares the complete sparse power dictionaries. This reference is only a small-slice verifier; it is not the producer and is not a full-domain power-tensor route. It also independently replays eight pointwise power/Bernstein/source evaluations per case.

All four cases returned `PASS_IDENTITY` with exact dictionary equality:

| case | power nonzeros | Bernstein nonzeros | basis-expansion contributions | point checks | seconds |
|---|---:|---:|---:|---:|---:|
| 1D center slice | 15 | 15 | 120 | 8 | 0.099 |
| 2D center slice | 176 | 225 | 14,400 | 8 | 1.497 |
| 3D center slice | 1,798 | 3,150 | 1,512,000 | 8 | 46.877 |
| affine 2D subbox slice | 180 | 225 | 14,400 | 8 | 2.360 |

The different power and Bernstein nonzero counts are expected basis-dependent cancellations; the complete coefficient dictionaries matched exactly. Exact stream/value SHA-256 digests and all exact endpoints are saved in [tangent_stream_verification.json](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/tangent_stream_verification.json) and [tangent_stream_results.json](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/tangent_stream_results.json).

## 5. Pilot results

### 5.1 Bernstein production

The following are center slices unless labeled otherwise. “Pairs” is the direct-product pair count for completed runs and a partial attempted count for the capped 4D run. Times include the stated checks; RSS is a process high-water mark, not an incremental allocation measurement.

| free axes / case | root entries | status | seconds | pairs | negative controls |
|---|---:|---|---:|---:|---:|
| `(a1)` | 15 | PASS_SLICE | 0.092 | 4,606 | 3 |
| `(a1,a2)` | 225 | PASS_SLICE | 1.878 | 73,554 | 16 |
| `(a1,a2,a3)` | 3,150 | PASS_SLICE | 27.342 | 1,987,838 | 90 |
| `(a1,a2,a3,a4)` cap probe | 37,800 | SCOPE_LIMIT at 10 s | 10.034 | 1,959,388 partial | not produced |
| affine `(a1,a2)`, radius `1/1000`, other axes fixed at center | 225 | PASS_SLICE | 2.852 | 109,377 | 6 |
| full 8D unit cube | 193,536,000 | SCOPE_LIMIT before compilation | 0.001 | 0 | not produced |
| full 8D radius-`10^-8` box | 193,536,000 | SCOPE_LIMIT before compilation | 0.001 | 0 | not produced |

The completed producer run took **42.418 s** and peaked at **80,347,136 bytes (76.625 MiB RSS)**. The independent verifier took **50.869 s** and peaked at **106,627,072 bytes (101.6875 MiB RSS)**. Both are far below the 2 GiB limit; thread environment variables are set to one in both scripts.

All completed Bernstein slices had negative controls. Consequently these runs prove exact basis production/identity only; they do **not** prove nonnegativity on those slices. The affine radius does not reduce the structural degree: a full 8D tiny box still has 193,536,000 potential controls and was refused by the root cap.

### 5.2 Independent local interval checks

The producer recomputed the four exact tiles of radius `1/100000000` around rounded `CENTER`, split in `a1` and `a2`. All four had `N_lo>0`, `Q_lo>0`, exact midpoint rational identity checks, and exact agreement between the rebuilt term DAG and the reference DAG at those midpoints. The weakest exact residual lower bound is stored as a fraction in the result JSON; its display value is

```
min_leaves N_lo/Q_hi = +8.192102840731328e-8.
```

This independently replays the small local certificate in `DIAG_TANGENT_CUT2`; it is not a new global result.

At the adversarial interior profile `a_i=x=999/1000`, the rational replay found 10 negative pair factors. The term-wise guard dropped 30 of 35 cleared terms at the profile and retained 5. On the interior radius-`1/10000` box, it dropped 30, retained 5, and had no straddling retained factor; the constructed guarded interval and `Q` interval were strictly positive. Exact pointwise inequalities against tangent, cut2, and true residuals passed. This is a local guarded-sign pilot, not exterior coverage or a proof that negative factors are harmless everywhere.

The full-cube interval evaluation was inconclusive (`N_lo<0`, `Q_lo=0`) in approximately 0.006 s. No adaptive full-domain tiling run was attempted.

## 6. Cost estimate and full-domain bottleneck

For a direct DAG compilation, the dominant work is approximately

```
sum_{multiplication nodes} nnz(left) * nnz(right) * nvars
```

plus degree-elevation, exact `Fraction` normalization, cache recomputation, and root streaming. Memory is approximately the retained sparse maps (root plus cache), not merely the output stream buffer.

The completed 3D slice processed 3,150 root entries and 1,987,838 direct-product pairs in 27.342 s (about 72,702 pairs/s including other compiler work). The full root has exactly `193,536,000/3,150 = 61,440` times as many entries. A deliberately naïve linear-in-root-entry extrapolation gives

```
pairs   ≈ 1,987,838 * 61,440 = 122,132,766,720
 time   ≈ 27.342413834 * 61,440
        = 1,679,918 s ≈ 466.6 hours.
```

This is **not a bound or a reliable full-run prediction**: intermediate nonzero counts, fraction bit lengths, cache behavior, and the remaining five axes can increase the cost, while fixed overheads make any simple scaling imperfect. It is reported only to show why no brute-force full run was started. The 4D probe independently hit its 10 s multiplication guard after 962,560 recorded operations and 279 compiled nodes, with partial pair count 1,959,388; RSS was still only about 76.6 MiB. The immediate prototype bottleneck is exact direct-product work and intermediate map growth, not the RSS guard.

Memory also does not scale to the full root under this representation. The root alone would be 1.441955566 GiB as int64 or 0.720977783 GiB as int32, before Python `Fraction`, tuple/dict, cache, and intermediate storage. A measured 2D root payload was about 361 bytes per nonzero coefficient including Python objects; applying that payload uniformly to the full root would be roughly 65 GiB, but that is only an illustrative extrapolation, not a measured full allocation or a density assumption proved here. Output streaming alone therefore does not solve full-domain memory.

The interval route has the opposite profile: O(DAG nodes) evaluation storage and very small measured RSS, but the full-cube enclosure is inconclusive and adaptive tiling can grow exponentially while dependency width/cancellation decreases only with subdivision. No credible full-domain tile-count or time bound was obtained. A full solution needs either coefficient-at-a-time recomputation with a compiled/strictly bounded consumer, stronger factorization and sign pruning, or a separately certified exterior/local decomposition. This pilot does not supply that missing proof.

## 7. Reproduction

From any working directory, with assertions enabled:

```sh
LAB=/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab

python3 -B "$LAB/tangent_stream.py" self-test

python3 -B "$LAB/tangent_stream.py" pilot \
  --max-seconds 60 --max-pair-products 5000000 \
  --max-operations 50000000 --max-cache-coefficients 300000 \
  --max-basis-grid-entries 225 --probe-4d-seconds 10

python3 -B "$LAB/tangent_stream_verify.py" \
  --max-seconds 90 --max-rss-mb 1800 --max-root-entries 3500 \
  --max-pair-products 20000000 --max-cache-coefficients 500000 \
  --max-conversion-contributions 3000000
```

The commands write only `tangent_stream_results.json` and `tangent_stream_verification.json` in the lab, in addition to the two source files and this note. `SCOPE_LIMIT` is an explicit incomplete result, never a pass. Exact fractions in the JSON are authoritative; decimal values in this note are displays only.

## 8. Files and integration boundary

* [tangent_stream.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/tangent_stream.py): sparse direct-Bernstein DAG compiler, affine specialization, streaming summaries, exact interval/guard pilot, and resource caps.
* [tangent_stream_verify.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/tangent_stream_verify.py): independent capped sparse-power/coefficient-wise verifier.
* [tangent_stream_results.json](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/tangent_stream_results.json): final producer metrics, exact point/grid checks, stream digests, local tiles, and guard results.
* [tangent_stream_verification.json](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/tangent_stream_verification.json): final independent coefficient-identity metrics and digests.

The producer can supply exact rational Bernstein slices for small free-axis sets to the parent’s conversion work, using the saved stream digests and pointwise replays as integration checks. It does not modify the parent’s dense tensor code and does not certify the full domain. Welfare remains in trade; no cryptanalysis or global welfare conclusion is included.

## 9. Direct extraction of corner-adjacent controls

The independent verifier was replayed and reproduced the exact
power and Bernstein stream hashes in all four cases.

The [corner extractor](tangent_corner_controls.py) computes a
small subset of the full eight-variable coefficient tensor.
After restriction to a box, a Bernstein control of multi-index
k depends only on power coefficients with each index at most
the corresponding k_i. For the corner-adjacent set k_i∈{0,1},
it therefore suffices to multiply the local power polynomials
while dropping every product containing t_i². Products with a
discarded exponent can never contribute to this set in a later
addition or multiplication. The weights are 1/d_i for a linear
power t_i with k_i=1 and zero for k_i=0. Subset sums of the
weighted power coefficients give the controls. Reflecting every
axis yields the analogous set next to the upper corner.

Replay `python3 -B tangent_corner_controls.py`. The exact
extraction matches the direct Bernstein products on a two-axis
restriction at both corners. On the eight-axis rectangle
[0,3/10]^7 × [19/1019,15/79] it computes 256 controls at each
corner, all positive. It does not produce or certify the
intermediate controls.
