# Independent audit of HALVES and STREAM

## Verdict and audit snapshot

**Objection sustained: the artifacts reviewed do not yet establish a terminal, combined r=5 full-cube PASS.** HALVES reports only `PASS_SUFFIX` for 14 local slices. The main STREAM log is `UNDECIDED`, and the remaining-r5 log was still being appended during this audit.

The remaining log changed between reads. The snapshot used for the counts below had SHA-256

```
2df8faa23351bd5b17020a809513079ce708d7016f8822ac1b2c1bb8705f4c1b
```

for [stream_remaining.json](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/stream_remaining.json). At that read it was `RUNNING`, with 76 records out of the 238 controls required from that subset; all 76 were `PASS`. An earlier read had zero records. These are therefore snapshot counts, not a final result.

No git operation or delegation was used. I made no source or log edits and did not run the expensive r=5 recursive replays. The checks below are short exact-arithmetic, fixed-base, and static record checks.

## Objections

### O1 — Blocking: combined suffix coverage is incomplete at the snapshot

The ratio-control shape is `(7,6,5,4)`, hence 840 root controls. The target suffix `(5,4,3)` has seven controls, one for each first index; the other suffixes require 833 root controls for the proposed grouped composition.

* [stream_full_r5.json](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/stream_full_r5.json) contains the first 600 lexicographic controls, with no duplicates: 599 `PASS` and one `UNDECIDED` at `(4,5,4,3)`. Only **595** of those passes are in the required non-target set; the other four are target-suffix roots and do not reduce the 833-control requirement.
* The `--remaining-r5` filter itself selects the correct current remainder: first indices 5 and 6, excluding suffix `(5,4,3)`, which is **238** controls ([stream_certificate.py:385-386](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/stream_certificate.py:385-386)). The 76 records in the snapshot follow that filtered prefix exactly, with no duplicates or out-of-subset controls.
* Consequently, 595 + 76 = 671 of the 833 required non-target roots are recorded as passed, leaving **162 missing**. The 14 target-suffix local records in [halves_results.json](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/halves_results.json) do not fill those non-target root positions.

Running [coverage_r5.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/coverage_r5.py) at that snapshot produced:

```text
stream_full_r5.json 595 new controls
stream_remaining.json 76 new controls
missing 162
```

and exited 1. Its set calculation is at lines 16–24. Until a terminal remaining log supplies every missing record, no combined full 11-variable nonnegativity claim, C1 closure, H4 claim, or welfare bound follows.

### O2 — Implementation: remaining-r5 bookkeeping still uses 840 instead of 238

The subset selection is right for the present logs, but its driver bookkeeping is not subset-aware:

* `total_controls` remains 840. Completion is tested with `attempted == total_controls`, and `limited` does not include `remaining_r5` ([stream_certificate.py:488-509](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/stream_certificate.py:488-509)). Thus, if all 238 selected slices pass, the run falls through to `PARTIAL`, with `full_cube_pass=false`, and returns exit status 2 at line 543 rather than reporting a successful subset run.
* The final runtime estimate also uses `840 - attempted` ([stream_certificate.py:519-533](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/stream_certificate.py:519-533)). After a complete 238-slice subset it would report **602 remaining controls**, although the selected subset has none. During the run it likewise counts controls belonging to the other log and the excluded suffix.
* `no_more_slices` uses the same 840 total ([stream_certificate.py:426-435](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/stream_certificate.py:426-435)), so the source polynomial is not released at the actual end of this subset. That is a resource-management defect, not evidence about polynomial sign.

[coverage_r5.py:17-24](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/coverage_r5.py:17-24) bypasses these top-level status problems by counting per-record `PASS` flags, even while the file is `RUNNING`. That is useful for checkpoint inspection, but it is not a terminal subset validation or an integrated full-cube status. A final coverage check should verify the exact expected 238-control set, non-duplication, terminal run state, and every required record rather than relying only on the top-level label or a changing prefix.

### O3 — Verification boundary: the JSON passes are not self-certifying recursive proofs

The JSON files store exact witness values, denominators, scales, conversion minima/maxima, supports, and proof statistics. They do **not** store the sparse slice dictionaries, converted Bernstein arrays, recursive leaf controls, or leaf boxes. Those summaries cannot be independently recomputed into the claimed r=5 recursive proofs from JSON alone.

[halves_verify.py:65-108](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/halves_verify.py:65-108) checks 21 fixed-base exact values and canonical final/replay equality, and explicitly says that it does not replace the recursive base-cube proofs. My static checks found the recorded supports, weights, shapes, and binary node counts consistent, but I did not independently replay every r=5 tree. Accordingly, this audit finds no arithmetic objection to the examined HALVES construction; it does not independently reprove its `PASS_SUFFIX` or any STREAM recursive `PASS`.

### O4 — Lower-severity reproducibility and wording objections

* The reproduction list in [STREAM.md:206-220](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/STREAM.md:206-220) omits both `--remaining-r5` and `coverage_r5.py`, although they are necessary to evaluate the proposed combined coverage.
* The current [HALVES.md:235-238](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/HALVES.md:235-238) says “From any directory” but sets `LAB=unified-k/eight-lab`; that relative path does not work from an arbitrary directory.
* [STREAM.md:271-279](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/STREAM.md:271-279) calls the fixed-base thresholds “original cleared polynomial units.” [ratio_fiber.py:18-25](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/ratio_fiber.py:18-25) actually stores exact `Fraction` slice values after rational base substitution, and line 46 prints their integer floors. The inequalities pass, but 4739235 and 5324 should be described as display floors in those evaluated rational units, not as a separate integer-cleared certificate.

## Mathematical and implementation checks with no objection found

### 1. Ratio coefficient weights and denominators

For degree `n`, power `q`, and control `k`, the implemented weight is

```text
binom(n-q,k-q) / binom(n,k) = binom(k,q) / binom(n,q)   (q <= k),
```

and zero when `q > k`. `make_slice` uses the left form and `ratio_fiber.py` uses the right form; the identity is correct. The denominator `prod_i binom(n_i,k_i)` is positive, so clearing it preserves sign. The half-slice clearing multiplier in [halves_certificate.py:98-121](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/halves_certificate.py:98-121) also has the correct `D/(d_j*den(w_j))` factor.

The short `stream_certificate.py` and `halves_certificate.py` self-tests both returned `PASS`. An independent fixed-base run of `ratio_fiber.py` returned `PASS`, matched the stored negative witness exactly, found exactly one negative root control at that base, and confirmed the left/right floors 4739235 and 5324. This witness defeats the unsplit independent-slice strategy; it is **not** a counterexample to the full 11-variable polynomial.

### 2. Outward rounding and int64 arithmetic

The base conversion in [stream_certificate.py:188-246](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/stream_certificate.py:188-246) uses exact Python integer tensor contraction followed by floor division. Python `//` rounds negative values downward as required. The scale bound is valid because each normalized power-to-Bernstein weight is at most one in absolute value.

The de Casteljau recurrence at [stream_certificate.py:118-144](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/stream_certificate.py:118-144) likewise floors pair averages, preserving lower bounds under convex combinations. Independent checks performed for this audit were:

* all 24 converted coefficients of a deterministic three-variable test polynomial matched separately computed exact `Fraction` coefficients and floors;
* 16 random rounded-split cases were bounded above by their exact de Casteljau children;
* same-sign splits at both `+(2^62-1)` and `-(2^62-1)` passed, while `INT64_MAX` and `INT64_MIN` overflow attempts were rejected.

One logging caution: `conversion.scale_bits` is `scale.bit_length()` at line 237, whereas `conversion.quantum_bits` is the actual rounding parameter at line 238. They must not be interchanged during reproduction.

### 3. Seven-variable coverage

The recorded base degrees are `(9,8,7,6,5,7,6)` and every checked r=5 conversion has shape `(10,9,8,7,6,8,7)`, corresponding to `(a_1,a_2,a_3,a_4,a_5,s,h)`. `make_slice` removes exactly the four ratio axes, and `prove_recursive` can split every one of the seven remaining axes. No fixed-base substitution is used in the polynomial conversion or recursive proof. HALVES uses the rational witness only for exact ranking and obstruction checks; the substitution in `ratio_fiber.py` is only for the witness/fixed-base test.

As an additional builder check, summing all ratio powers in `build_k8(r)` exactly equaled `build_k8_flat(r)` for `r=1,2,3`. All audited Python files parsed successfully. Every PASS record examined in the full, remaining, last-slice, and HALVES logs used `bernstein_recursive` (apart from HALVES's six explicit convexity reuses), not a shortcut that reduced the seven-variable scope.

### 4. HALVES weights, supports, and convexity reuse

The 14 local records cover both sides and all seven first indices for suffix `(5,4,3)`: eight direct `PASS` records and six `PASS_BY_CONVEXITY` records. Independent recurrence checks matched every stored support and exact weight vector; every weight vector is nonnegative and sums to one. Every stored local witness value equals the corresponding weighted sum of stored root values. Every convexity reuse has only root supports whose records are `PASS`; the negative root `(4,5,4,3)` is preserved and is not improperly reused.

In addition to the supplied self-tests, 24 direct local/root identities passed at multiple exact base points on `r=2`, and 192 direct Bernstein partition-of-unity reconstructions passed for degrees 1 through 6, including degree 6 and both half orientations. Final/replay HALVES records matched after removing only the documented timing/RSS fields. Duplicate root statistics in STREAM and HALVES also agreed where the same controls occurred.

### 5. The suffix composition is conditionally valid, not a blanket index trick

For a fixed suffix `l`, group the full polynomial as

```text
P_l(x_1,y,z) = B_l(y) * sum_k B_{k,l}(z) * B_{k,6}(x_1),
```

where `y` contains the other three ratios and `z` contains the seven base variables. If every root coefficient `B_{k,l}(z)` is nonnegative for a non-target suffix, that whole group is nonnegative because all ratio Bernstein basis functions are nonnegative.

For the target suffix, exact de Casteljau subdivision replaces the first-axis sum on each closed half by

```text
sum_k B^side_{k,target}(z) * B_{k,6}(u).
```

If all 14 local target coefficients are nonnegative on the seven-base cube, that target group is nonnegative on both halves. Summing the independently nonnegative suffix groups is therefore a valid composition **once** all 833 non-target roots and all 14 target local slices are proved. The current snapshot fails the first condition by 162 roots. Even after index coverage is completed, the composition and its terminal records should be stated explicitly rather than inferred from a top-level `PASS` flag.

## Required disposition

1. Let the remaining run reach a terminal state, then recheck the exact 238-control subset and rerun coverage; the live snapshot above is not a final pass.
2. Fix the remaining-r5 total, completion, exit-status, runtime-estimate, and source-release bookkeeping before using its top-level result operationally.
3. Do not claim a combined full-cube result until the suffix-group argument is recorded and the required recursive certificates are accepted under an explicit verification boundary. Preserve the existing limitations: the negative root is only a slice witness, fixed-base positivity certifies no other base, and neither result alone proves the physical reduction, C1's other premises, H4, or a welfare bound.
