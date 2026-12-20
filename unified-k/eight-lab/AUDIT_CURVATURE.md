# AUDIT_CURVATURE

Independent adversarial audit of [curvature.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/curvature.py) and [direct_box.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/direct_box.py) against [A2.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/A2.md) and the final sections of [README.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/README.md). No git or delegation was used. All replays used `python3 -B` with assertions enabled.

## Verdict

I found no mathematical counterexample to the requested **local, closed-box** claims. The residual sign, interval multiplication, Taylor scaling, Bareiss elimination, 128-sign coverage, and exact residual identity all survived independent checks. Both target scripts and the shared A2 certificate exit successfully.

I have three non-blocking objections about certificate self-containment and auditability. None is evidence that the present numerical certificate is false. Nothing in these scripts closes A2's global-to-local gap or proves a global lower bound for `gamma_8`.

## Objections

### Objection 1: the welfare inference relies on denominator positivity that neither target script checks

The README says to divide `180388*B - 819612*L` by positive `1000000*(B+L)` to infer welfare above `819612/1000000` ([README.md:105](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/README.md:105)). However, [direct_box.py:6](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/direct_box.py:6) returns only the residual, and neither target script evaluates `B+L` or asserts that it is positive. Residual positivity alone would not imply the welfare inequality if `B+L` were negative.

This is **not a present counterexample**. The external diagonal theorem in [DIAGONAL_TELESCOPING.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/prover/DIAGONAL_TELESCOPING.md) proves `B>1` and `L>0` on the open cube, and the scripts' `r < CENTER[i] < 1-r` assertions place both exact closed boxes inside that cube. In addition, my separate interval-AD component evaluation gave these lower endpoints:

| Box radius | lower endpoint of `B` | lower endpoint of `L` | lower endpoint of `B+L` |
|---|---:|---:|---:|
| `1/3000` | 1.3111048483319052 | 0.28877630584524944 | 1.5998811541771545 |
| `1/1200` | 1.2936594219985003 | 0.28521043594371187 | 1.578869857942212 |

The independent canonical `ExactSeller` evaluation also gave `B>1` and `L>0` at `CENTER`. Thus the inference is valid with the external theorem or the additional check, but the two advertised commands are not self-contained proofs of that premise. Make the theorem dependency explicit or add a component-positivity assertion to the replay.

### Objection 2: `curvature.py` does not assert or print its final Taylor bound, and prints a hardcoded count

[curvature.py:20](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/curvature.py:20) checks `shift>0` and positive definiteness, but never evaluates the README's final quantity `(b-4*h*r^2)/SCALE`. [curvature.py:39](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/curvature.py:39) prints the literal `128`, rather than a measured pattern or matrix count.

The algebra does imply positivity, and I independently recomputed the exact bound as `1/(360000*2^224) = 1.0303350418576171e-73` (approximately), so this is not a scale failure. I also counted 128 distinct tested matrices and verified that all 256 sign vectors collapse to exactly those matrices. Nevertheless, the script's own output does not replay either the final residual margin or the claimed count. Compute, assert, and print the exact final bound and the actual number of tested matrices.

### Objection 3: the Bareiss/Sylvester step relies on symmetry without checking it

[curvature.py:5](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/curvature.py:5) updates and reads only the upper triangle. Sylvester's criterion applies to a symmetric matrix; the construction is symmetric only if corresponding interval-Hessian endpoints are symmetric. There is no explicit symmetry assertion before elimination.

The present certificate passes this premise: I checked exact equality of `H[i][j]` and `H[j][i]` endpoints on the `r=1/1200` enclosure, and the AD product and reciprocal formulas preserve symmetry. Therefore this is a robustness objection, not a current mathematical error. An explicit symmetry assertion would prevent a future AD or rounding change from invalidating the elimination silently.

## Reproduction

The following commands all exited 0:

```text
python3 -B a2_hessian.py
python3 -B direct_box.py
python3 -B curvature.py
```

The target outputs were:

```text
PASS direct 1/3000 183998451672
PASS direct curvature 1/1200 128
```

The shared A2 replay printed margin `5376502003`, `Fro2 78689`, `pass True`, and the documented range:

```text
81961228086382037407669502622480287291477010395496
81961228086382037407669502622480287291477010395497
```

## Independent checks

### 1. Exact residual and welfare sign

I wrote a separate exact-`Fraction` tree recurrence and compared it with [direct_box.py:6](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/direct_box.py:6) at 14 rational points, including `CENTER`, the old witness, and 12 deterministic pseudo-random interior points. Every value matched. At every point I also verified exactly:

```text
R = 180388*B - 819612*L
F = B/(B+L)
R = 1000000*(B+L)*(F - 819612/1000000).
```

Thus `R>0` and `B+L>0` give `F>819612/1000000`; the coefficient `180388` is exactly `1000000-819612`.

As a common-mode check on the tree recurrence itself, I compared against the separately implemented `ExactSeller.from_aY(...).staircase_stats()` in [canonical_k.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/breaker/canonical_k.py). It matched `B`, `L`, and `R` exactly at both a simple rational point and the current A2 `CENTER`, with 65 buyer nodes in each case. At `CENTER`, the exact residual is approximately `0.4533577759324121`.

### 2. Interval multiplication and reciprocal rounding

I checked the four-endpoint multiplication rule over all sign regimes:

- 36 signed integer-endpoint interval pairs;
- 250 non-dyadic rational interval pairs, including negative, positive, and zero-crossing intervals;
- rational product probes for every non-dyadic pair;
- 100 non-dyadic positive reciprocal intervals.

Every lower endpoint equaled the exact floor on the `2^-224` grid, every upper endpoint equaled the exact ceiling, and every probe lay inside the resulting enclosure. I found no sign or outward-rounding error in [a2_hessian.py:37](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/a2_hessian.py:37).

A separately written exact second-order AD implementation was enclosed by the interval value, all 8 gradient components, and all 64 Hessian components at a small-denominator rational point. This checks the AD product and reciprocal derivative rules independently of their interval implementation.

### 3. `direct_box.py` Taylor scale and center curvature

I recomputed [direct_box.py:36](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/direct_box.py:36) directly from the integer endpoints, converting value, gradient, and Hessian endpoints by `SCALE` exactly once. The result agreed exactly with `floor(mid,r)`:

```text
lower bound = 0.18399845167298304 (approximately)
required threshold = 0.183
margin above threshold = 0.000998451672983045 (approximately)
```

The center congruence assertion `min(margins(mid.H))>0` also passed. Dropping the center Hessian quadratic is therefore justified by the congruence/diagonal-dominance argument in SLACK section 8. The full-matrix error sum includes both off-diagonal triangles, as required by `d^T H d`.

As a sanity check only, all 256 exact rational corners of the `r=1/3000` box had residual at least the advertised lower bound; the smallest sampled corner value was approximately `1.077618828223973`. Corner sampling is not the proof; the interval Taylor argument is.

### 4. Sign selection and 128-pattern coverage

For a displacement `d`, the code chooses the lower Hessian endpoint when `sign[i]==sign[j]` and the upper endpoint otherwise. This is the correct termwise minimum:

- if `d_i*d_j>=0`, the lower endpoint minimizes `H[i][j]*d_i*d_j`;
- if `d_i*d_j<0`, the upper endpoint minimizes it;
- if either component is zero, either endpoint gives the same zero term.

The constructed matrix is full and symmetric, so its off-diagonal quadratic terms are counted twice, as they should be. Global sign reversal leaves every equality test `sign[i]==sign[j]` unchanged and hence leaves `M` unchanged.

I enumerated all 256 sign vectors. They produced exactly 128 distinct matrices, identical to the set generated with `sign[0]=1`. For any nonzero first displacement component, global reversal normalizes its sign; if it is zero, the tested `sign[0]=1` choice is already valid. Zero coordinates in other positions may take either sign. I also ran 256 exact rational quadratic-form comparisons with random symmetric matrices inside the Hessian enclosures, including zero displacement coordinates; every selected endpoint matrix gave the required lower bound.

### 5. Bareiss elimination and Sylvester criterion

I cross-checked `positive(M)` against independently computed exact leading determinants on 350 random 8-by-8 symmetric matrices plus fixed positive-definite and indefinite edge cases. The mixed test set contained 50 positive-definite and 50 indefinite matrices; all predicates agreed.

More importantly, I regenerated all 128 actual shifted matrices for `r=1/1200`. Every matrix passed both:

1. the supplied exact Bareiss routine; and
2. a separate ordinary Gaussian elimination using exact `Fraction` arithmetic.

No premature positive pivot, divisibility failure, or false positive was found. Objection 3 concerns the unchecked symmetry premise, not the elimination arithmetic.

### 6. `curvature.py` Taylor scale, exactly

Let `S=SCALE=2^224`, `r=1/1200`, `A=mid.v.lo`, and `B=sum(norm(g) for g in mid.g)`. The code's scaled linear bound is

```text
b = A - B/1200.
```

Value, gradient, and Hessian endpoints are integers representing actual quantities multiplied by `S`, while `r` and `d` are unscaled coordinates. Since `4*r^2 = 1/360000`,

```text
b/(4*r^2) = 360000*A - 300*B = 300*(1200*A-B),
```

which is an integer. Therefore `h=floor(b/(4*r^2))-1 = b/(4*r^2)-1`, and the final bound is exactly

```text
(b - 4*h*r^2)/S = 4*r^2/S = 1/(360000*2^224).
```

It is strictly positive and approximately `1.0303350418576171e-73`. The very small margin comes from subtracting one integer in scaled Hessian units; it is not evidence of a missing or extra factor of `S`.

For each sign matrix `M0`, positive definiteness of `M0+hI` gives `d^T M0 d >= -h*||d||^2`. Taylor's term `1/2*d^T H d` and `||d||^2<=8*r^2` then yield exactly the README's `b-4*h*r^2` scaled remainder bound. The segment remains in the evaluated closed box, and the interval divisions reject nonpositive denominator enclosures.

## Verification limit

A full independent exact-`Fraction` second-order AD evaluation at the 80-digit A2 `CENTER` was attempted but exceeded 300 seconds and was stopped. I do not count that attempt as a passed check. Exact residual value checks at `CENTER`, the independent canonical tree evaluation, the small-point exact derivative check, and the supplied interval-AD replays did complete successfully.

## Scope conclusion

The evidence supports the stated residual positivity on the closed boxes of radii `1/3000` and `1/1200`, subject to the explicit denominator dependency in Objection 1. It does not support any claim outside those boxes, any off-diagonal seller claim, or a global eight-cost welfare lower bound. The README's final statement that the result covers the closed box only is correct and should remain attached to both certificates.
