# DIAG_BRIDGE — Exterior-to-Local Bridge for Eight-Cost Diagonal at the Milestone

**Status: FINAL — pilot results and feasibility assessment.**

**Scope.** `unified-k/eight-lab/` only. Writes `DIAG_BRIDGE.md` and `diag_bridge*`.
No git, no delegation, single core, RSS < 2 GiB.
Target: diagonal-family global certification at welfare `819612/1000000 = 0.819612`
(odds `K* = 204903/45097 ≈ 4.543606`).

---

## 1. What the pilots show

Uniform subdivision with the tested direct interval checker would
be expensive near the forced-majorant negative points. The largest
tested centered radius that passes the orthant check is 1/1173.
The largest axis crossing of the forced residual is around 0.01744.
A rational joint-coordinate probe at distance greater than 0.02
also has negative forced residual. The scans therefore leave the
required exterior gate unproved.

The corrected residual `1 − F + cut2` is positive at all 1,712
points in the seeded scan. It would suffice to prove its positivity
throughout the remaining domain. The scan supplies test points for
that approach. The present interval evaluation gives a negative lower
bound even at radius 1/50000 around CENTER.

## 2. Key measurements (all reproducible via `diag_bridge_consolidated.py`)

### 2.1 Values at CENTER (full-precision A2 CENTER)

| Quantity | K=4.535 (A1) | K=4.54 | K*=4.5436 |
|---|---:|---:|---:|
| `1 − F` (forced residual) | `+1.027e-3` | `−4.294e-4` | `−1.480e-3` |
| `1 − F + cut2` (improved) | `+2.507e-3` | `+1.051e-3` | `+1.196e-6` |
| `R = 180388B − 819612·SG` (direct) | — | — | `+0.4534` |

The forced residual changes sign between K=4.535 and K=4.54 at CENTER.
The improved residual stays positive at all three K values but decays by
`~1000×` from K=4.54 to K*.

### 2.2 Forced residual along the coordinate axes

| K | Largest observed axis crossing |
|---|---:|
| 4.54 | 0.00984 |
| 204903/45097 | 0.01744 |

Each crossing was estimated by bisection along a ray starting at
CENTER. The bisection probes only those rays. In eight dimensions,
take the following point in the same (a,x) coordinates, divided by
10^8:

    (4628405, 5774758, 6655780, 7304271, 7801693, 8212345,
     11112145, 91693281)

The exact check gives distance >1/50 from CENTER and
`1−F<0<1−F+cut2` at the milestone odds. The forced residual is
about −6.52e−5. This point rules out containment of its negative
set in the radius 0.0175 box.

### 2.3 Direct checker (orthant method) certified radius for R

| r | Bound | Status |
|---:|---:|---|
| 1/500 | — | FAIL (not PD) |
| 1/1000 | — | FAIL (not PD) |
| 1/1100 | — | FAIL (not PD) |
| **1/1173** | **+0.045** | **OK (largest tested passing)** |
| 1/1200 | +0.045 | OK (matches curvature.py) |
| 1/3000 | +0.045 | OK |
| 1/10000 | +0.045 | OK |

The check certifies `R > 0` at radius 1/1173. Larger tested
radii can fail Sylvester's criterion using the interval Hessian.

### 2.4 Improved residual `(1 − F + cut2)` at K*: broad search

| Metric | Value |
|---|---:|
| Points tested | 1,712 |
| Negative margins found | **0** |
| Minimum margin | `+1.196e-6` at CENTER |
| Search coverage | random cube points, near-CENTER (±0.001 to ±0.1), all 256 diagonal directions × 5 scales |

CENTER gives the lowest value among the seeded scan points.
Increasing its x coordinate by 1/10^6 gives a strictly smaller,
still positive corrected residual. This separate probe and the
seeded search both use exact rational signs.

### 2.5 Certification limits for `(1 − F + cut2)`

**Interval AD (pure interval evaluation):**

| r | Lower bound | Upper bound |
|---:|---:|---:|
| 1/100 | `−7.2e-1` | `+6.5e-1` |
| 1/1000 | `−6.8e-2` | `+6.7e-2` |
| 1/10000 | `−6.7e-3` | `+6.7e-3` |
| 1/50000 | `−1.3e-3` | `+1.3e-3` |

Even at `r = 1/50000`, the interval lower bound is `−1.3e-3`, far below the
true minimum `+1.2e-6`. The dependency problem in the 35-term cut2 expression
makes pure interval evaluation useless for certification.

**Point derivatives at CENTER:**

| Parameter | Value |
|---|---:|
| value | `+1.196e-6` |
| sum\|grad\| | `1.588e-4` |
| sum\|Hessian\| | `449.4` |
| Radius estimate using the point Hessian | `7.26e-5` |

The radius estimate uses second derivatives at one point.
A Taylor certificate would require a Hessian bound on the entire
box, which this row does not provide.

### 2.6 Uniform subdivision scale

The ratio of the largest axis crossing to the tested orthant radius
is about 20.5. Taking its eighth power gives about 3.1×10^10.
This is a comparison of the volumes of two cubes, using the radius
observed on the axes for the larger cube. It is not a count of
boxes required by an adaptive proof.

## 3. What the pilots establish

### 3.1 Direct residual

At the sampled points, `R = 180388·B − 819612·SG` remains
positive. Around CENTER the upper estimates on curvature grow
quickly with box size, so the tested direct enclosure only closes
a small central box.

### 3.2 Exterior coverage

The forced polynomial at the milestone has exact negative values
outside the central box. In particular it fails at the joint
probe in §2.2 outside the largest estimated axis crossing.
A complete exterior test must certify its own excluded region,
or use a stronger residual on the remaining boxes.

### 3.3 The improved residual (1 − F + cut2) appears globally positive

The most promising finding: `(1 − F + cut2)` at K* is positive at all 1,712
test points, with minimum `+1.196e-6` at CENTER. Since
`1 − S_raw ≥ 1 − F + cut2` (SLACK.md §2) and `B − K*·L = 1 − S_raw`
(telescoping), global positivity of `(1 − F + cut2)` would prove
`B/L ≥ K*` everywhere — the milestone — without any localization bridge.

A difficulty for the current implementation is that the cut2 expression
has 35 rational terms with denominators `Z_j`, `Z_j − b_ij`, `Z_l`, `P_l`,
`1 − a_j`. Interval arithmetic on this expression suffers catastrophic
dependency loss: the same variable appears in multiple factors across terms,
and the interval width grows linearly with box size rather than quadratically.

---

## 4. Reproducible partial certificate

### 4.1 What is certified (reusing existing certificates)

1. **A1 global bound** (`python3 -B a1_diagonal_lower.py 907 200 80`):
   `H_{4.535} ≥ 0` on `[0,1]^8` → `B/L ≥ 4.535` everywhere →
   welfare `≥ 907/1107 ≈ 0.819332` on the entire diagonal family.

2. **Curvature local bound** (`python3 -B curvature.py`):
   `R > 0` on the closed box of radius `1/1200` around CENTER →
   welfare `> 0.819612` on that box.

3. **Direct box bound** (`python3 -B direct_box.py`):
   `R > 183/1000` (scaled) on the closed box of radius `1/3000` around CENTER.

### 4.2 What is strongly evidenced but not certified

4. **Global positivity of `(1 − F + cut2)` at K***: positive at 1,712 test
   points (minimum `+1.196e-6` at CENTER). The factored evaluation
   is checked against the recursive evaluator on the first point and
   every 128th point. Run
   `python3 -B diag_bridge_consolidated.py` to reproduce. If certified, this
   proves `B/L ≥ K*` globally — the milestone.

### 4.3 Exact unresolved region

The unresolved region is:

```
U = {p ∈ (0,1)^8 : p ∉ B( CENTER, 1/1200 )}
```

where `B(c, r)` is the closed sup-norm box of radius r around c. On U:
- A1 gives `B/L ≥ 4.535` (welfare `≥ 0.819332`)
- The milestone needs `B/L ≥ 4.543606` (welfare `≥ 0.819612`)
- The gap is `B/L ∈ [4.535, 4.543606)` on U

The measurements do not give a smaller rigorous covering set.
The exact joint probe in §2.2 is outside the proposed annulus
of outer radius 0.0175 and has negative forced residual.

### 4.4 Reproduction commands

```sh
cd unified-k/eight-lab

# All pilot measurements (exact rational scan)
python3 -B diag_bridge_consolidated.py

# Individual pilots
python3 -B diag_bridge_pilot1.py   # H_K and R landscape around CENTER
python3 -B diag_bridge_pilot2.py   # Interval/Taylor bounds on R
python3 -B diag_bridge_pilot3.py   # Orthant method + H_K* boundary map
python3 -B diag_bridge_pilot4.py   # (1-F+cut2) negative set search
python3 -B diag_bridge_pilot5.py   # Broad search + interval AD limits

# Existing certificates (must still pass)
python3 -B a1_diagonal_lower.py 907 200 80   # A1 global bound
python3 -B curvature.py                       # Local R > 0 at r=1/1200
python3 -B direct_box.py                      # Local R > 0 at r=1/3000
python3 -B slack_box.py                       # cut2 uniform bounds
```

Results are saved to `diag_bridge_results.json`.

---

## 5. Directions for closing the gap

### 5.1 Certify `(1 − F + cut2) > 0` globally (most promising)

If the improved residual can be certified positive on the full cube, the
milestone is proved without any bridge. Approaches:

- **Bernstein subdivision on a cleared polynomial**: Clear denominators in
  `(1 − F + cut2)` to get a polynomial, then apply OUTER's Bernstein
  machinery. The challenge is the degree explosion (AUDIT_SLACK Objection 1:
  373× tensor increase for the der1 clearing). The cut2 clearing is worse.

- **Term-wise Bernstein on subboxes**: Instead of clearing all denominators
  globally, convert each of the 35 cut2 terms to Bernstein form on each
  subbox individually. Restricting the domain does not in itself lower
  the degree; retaining the individual denominator factors avoids
  forming the full cleared tensor. Smaller boxes can tighten the range
  estimates.

- **Mean-value form with structured Hessian bound**: Replace the
  sum-of-absolute-Hessian-entries bound (which gives 449) with a structured
  bound exploiting the quadratic form, similar to curvature.py's orthant
  method but applied to `(1 − F + cut2)` instead of R.

### 5.2 Extend the direct checker's certified radius

- **Higher-order Taylor**: Third-order Taylor bounds could extend the
  certified radius beyond `r = 1/1173`. The third derivative of R involves
  the tree recurrence's third-order AD, which is more expensive but might
  be feasible for moderate box sizes.

- **Adaptive box sizing**: Use large boxes far from CENTER (where R is large)
  and small boxes near CENTER. Pilot 2 shows that at offset 0.02 from CENTER,
  some boxes of radius 1/500 pass. This supports trying a nonuniform
  subdivision. The pilot does not predict its total workload.

A follow-up tested the orthant check with the two-generation
corrected residual, the raw score recursion, and two versions of
the direct tree formula in which the common x is canceled within
edge weights. These factorizations agree with the corresponding
exact residual at CENTER. None passed on the tested box of radius
1/1000, while the original direct formula remains the best tested
centered certificate. This points to tightening range bounds on
specific terms or using additional necessary conditions, rather
than expecting cancellation of a single common factor to suffice.

### 5.3 Chain multiple H_K certificates

Use H_K at intermediate K values to progressively shrink the unresolved box:
`H_{4.535} ≥ 0` everywhere → `H_{4.54} ≥ 0` outside B_1 → `H_{4.541} ≥ 0`
outside B_2 → ... → `H_{K*} ≥ 0` outside B_n → direct checker on B_n.

Along the sampled axes the negative region extends further at K*
than at 4.54. To use intermediate odds in a milestone proof, one
must still certify the difference up to K* on the intermediate
regions, for example with a lower bound on the cutoff correction.

### 5.4 Compile the direct checker

The orthant method takes ~0.5-1s per box in Python. A C++ implementation
(similar to seven-cost's `verify_diagonal_localization.cpp`) could be
faster per box. The actual workload depends on the refinement strategy.

---

## 6. Assumptions and limitations

1. **Diagonal family only.** All results concern the equal-profit diagonal
   family. Off-diagonal sellers and the unrestricted `γ_8` are separate
   questions.

2. **Raw monotonicity not assumed.** The telescoping identity
   `1 − S_raw = B − K·L` is unconditional. Identifying `S_raw` with the true
   clipped canonical score requires additional hypotheses (open for `k ≥ 5`).

3. **Boundary faces not treated.** All interval/Taylor certificates are for
   boxes strictly inside `(0,1)^8`. The faces `s=0`, `a_i=0`, `a_i=1` need
   separate arguments (AUDIT_SLACK Objections 2-3).

4. **Denominator positivity.** The direct residual R and the improved residual
   `(1 − F + cut2)` involve divisions. Interval AD raises `ArithmeticError`
   when denominator intervals include nonpositive values. This occurs for
   large boxes and boxes near the cube boundary. All certified boxes have
   strictly positive denominator enclosures.

5. **Search is not proof.** The 1,712-point search for negative
   `(1 − F + cut2)` values is evidence, not certification. A single
   unsampled negative point would invalidate the global positivity claim.

6. **Hessian symmetry.** The interval AD Hessian may have slight asymmetry
   due to rounding (`H[i][j]` vs `H[j][i]` computed via different operation
   orders). The orthant method symmetrizes by taking interval unions. This
   is sound (widens the enclosure) but may lose tightness.

---

## 7. File manifest

| File | Role |
|---|---|
| `DIAG_BRIDGE.md` | This note |
| `diag_bridge_consolidated.py` | Consolidated reproducible pilot (all measurements) |
| `diag_bridge_results.json` | Pilot summaries, with the exact sampled minimum stored as a rational |
| `diag_bridge_pilot1.py` | H_K and R landscape around CENTER |
| `diag_bridge_pilot2.py` | Interval/Taylor bounds on R at varying boxes |
| `diag_bridge_pilot3.py` | Orthant method + H_K* boundary binary search |
| `diag_bridge_pilot4.py` | (1-F+cut2) negative-set boundary search |
| `diag_bridge_pilot5.py` | Broad search + interval AD certification limits |

## 8. Orthant-specific shifts at radius 1/1160

Run `python3 -B diag_bridge_orthant_load.py`. This certifies
the direct residual on the closed centered box of radius 1/1160.
Use the same interval Hessian as curvature.py and the same
symmetric endpoint selection for each displacement sign pattern.
For one sign pattern allow separate nonnegative diagonal shifts
d_i. If the shifted lower matrix is positive definite, the
unshifted quadratic form is bounded below by
−Σ d_i (v_i−CENTER_i)^2. The Taylor residual is therefore at least

    R(CENTER)_lo − r Σ_i |∂_i R(CENTER)|_hi − (r²/2) Σ_i d_i.

For 127 patterns choose the common shift from the Taylor budget
for a residual of at least 1/100. The pattern
`(1,1,1,1,−1,−1,−1,−1)` uses eight stored integer shifts.
Floating-point eigensystems and linear programming supplied
these candidate integers. The verifier uses exact Bareiss
elimination for all positivity decisions and exact rational
bounds for the Taylor budget. It has no numerical optimization
dependency. The minimum certified residual floor is
10001223037/10^12 in the scaled residual units.
