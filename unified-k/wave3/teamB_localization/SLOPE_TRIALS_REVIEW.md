# Independent review of SLOPE_TRIALS, adaptive_trials.py, local_density.py, LOCAL_DENSITY.md

## Verdict

No mathematical error found. The use of a **lower f** for both the triangle
cap and the debit is sound: the code threads the same `frac` value through
the trial increment, the bin-test RHS, and the cap guard, so the debit being
charged and the gap being tested are calibrated to the same f. All fixed-point
rounding directions are conservative (verified numerically). All guard
comparisons are correct. Six nonblocking objections are recorded (§5); the
most substantive are O2 (the lam<0.40 precondition is structural, not checked
in the guard) and O3 (the bin-test RHS drops the `max(0,...)` clamp present
in the prior templates).

This was an analytic and static-generation review, not a replay. Per
instruction I did not run verify_134.py or verify_139.py; the box counts,
margins, and chord excesses cited in SLOPE_TRIALS.md, LOCAL_DENSITY.md, and
DENSITY_PRICE.md are unverified by me. No git mutations or delegates used.

## Files reviewed

- [SLOPE_TRIALS.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/SLOPE_TRIALS.md)
- [adaptive_trials.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/adaptive_trials.py)
- [local_density.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/local_density.py)
- [LOCAL_DENSITY.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/LOCAL_DENSITY.md)

Reviewed against: [DUAL_GAP.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/DUAL_GAP.md),
[ADAPTIVE_BINS.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/ADAPTIVE_BINS.md),
[DENSITY_PRICE.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/DENSITY_PRICE.md),
plus supporting context from SHORTER_FLOOR.md, OVERLAP.md, narrow_bins.py,
adaptive_bins.py, density_price.py, verify_mean_gap.py, verify_tangent_price.py,
verify_density_price.py, verify_local_density.py, verify_134.py, verify_139.py.

## 1. Lower f for the triangle cap and the debit — sound

### 1.1 The same `frac` flows through all three computations

In [adaptive_trials.py:14-16](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/adaptive_trials.py:14):

- **Cap guard**: `if frac>cap*10000000:continue` — `cap` (f_max) is used
  only here, to decide whether the 1.55 factor is valid for this λ.
- **Trial increment**: `md(md(frac,frac),1550000000)` — uses the actual `frac`
  (f), not the cap. Lower f → lower f² → lower j*, conservative.
- **Bin-test RHS**: `mu(frac,1550000000)` — uses the same actual `frac`.
  Lower f → lower RHS, but the debit being compensated (1.55·f·e/(1−λ))
  is also lower by the same factor, so the test remains calibrated.

The proof closes because the tangent bound h² ≥ f²−2fe/λ holds for
**any** f ≥ 0 when h=(f−e/λ)₊ (since (f−e/λ)₊² ≥ (f−e/λ)² =
f²−2fe/λ+e²/λ² ≥ f²−2fe/λ). The proof does not require f to be the true
unused fraction; it requires only that the same f is used in the increment,
the debit, and the bin test. The code satisfies this.

### 1.2 The 1.55 factor remains valid for f ≤ f_max

The factor A = [b + h(1/c−1)/3]^(−2) is decreasing in both b and h.
Since h=(f−e/λ)₊ ≤ f ≤ f_max and b ≤ 39/50 (from `rat>=220000000`
i.e. Z/D ≥ 0.22), we have A ≥ [39/50 + f_max(1/c−1)/3]^(−2).
The generator check verifies this exceeds 31/20 = 1.55 for each pair.
Using a lower f only increases A, so 1.55 remains a valid lower bound. ✓

### 1.3 Generator checks — all 11 pass in exact rational arithmetic

The check `(31/20)·[39/50 + f_max·(1/c−1)/3]² < 1` with
`(1/c−1)/3 = (2λ−1)/(3(1−λ))` was verified for all 11 pairs using exact
Fraction arithmetic:

| (100λ, 100f_max) | mean denominator | inverse square | 31·sn² < 20·sd² | margin |
|---|---|---|---|---|
| (68,5) | 639/800 = 0.798750 | 1.567394 | 12657951 < 12800000 | 142049 |
| (66,7) | 409/510 = 0.801961 | 1.554869 | 5185711 < 5202000 | 16289 |
| (65,7) | 4/5 = 0.800000 | 1.562500 | 496 < 500 | **4** |
| (64,8) | 1081/1350 = 0.800741 | 1.559610 | 36225391 < 36450000 | 224609 |
| (62,10) | 761/950 = 0.801053 | 1.558396 | 17952751 < 18050000 | 97249 |
| (60,13) | 481/600 = 0.801667 | 1.556010 | 7172191 < 7200000 | 27809 |
| (58,16) | 2521/3150 = 0.800317 | 1.561261 | 197018671 < 198450000 | 1431329 |
| (56,16) | 437/550 = 0.794545 | 1.584027 | 5920039 < 6050000 | 129961 |
| (54,16) | 2723/3450 = 0.789275 | 1.605251 | 229856599 < 238050000 | 8193401 |
| (52,16) | 353/450 = 0.784444 | 1.625083 | 3862879 < 4050000 | 187121 |
| (50,16) | 39/50 = 0.780000 | 1.643655 | 47151 < 50000 | 2849 |

All inverse squares exceed 1.55. The tightest absolute margin is (65,7)
at 496 < 500 (diff 4); the tightest relative margin is (58,16) at
≈0.72%. Both are exact — no floating-point risk in the generator.

### 1.4 The generator formula matches the doc

[adaptive_trials.py:9](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/adaptive_trials.py:9)
computes `F(y*(2*x-100), 300*(100-x))` where x=100λ, y=100f_max.
This equals `y(2x−100)/(300(100−x))` = `f_max·(2λ−1)/(3(1−λ))` =
`f_max·(1/c−1)/3`, matching [SLOPE_TRIALS.md:14](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/SLOPE_TRIALS.md:14). ✓

## 2. Rounding directions — all conservative (numerically verified)

Fixed-point helpers: mu=mul-up, md=mul-down, du=div-up, dd=div-down, U=10⁹.

### 2.1 Trial (j* lower bound) — all roundings down ✓

`trial = j + md(dd(target,U-target), md(md(frac,frac),1550000000))//2`

- `dd(target,U-target)`: λ/(1−λ) rounded **down**
- `md(frac,frac)`: f² rounded **down**
- `md(·,1550000000)`: 1.55·f² rounded **down**
- outer `md`: product rounded **down**
- `//2`: floor division

Numerical check (4 sample pairs): fixed-point trial ≤ exact trial in all
cases (max deficit ≈ 10⁻⁹, consistent with 5 nested floor operations). ✓

### 2.2 Bin-test LHS ((u−d/v)₊²/d lower bound) — all roundings down ✓

- `du(trial,budget)`: j*/a rounded **up** → `U−du(trial,budget)` is a
  **lower** bound on u = 1−j*/a
- `du(length,vlow)`: d/v rounded **up** (length≥d, vlow≤v, then ceil)
- `diff = max(0, u_lower − (d/v)_upper)`: lower bound on (u−d/v)₊
- `md(diff,diff)`: diff² rounded **down**
- `dd(·,length)`: division by upper length, rounded **down**

Numerical check: fixed-point LHS ≤ exact LHS in all sample cases. ✓

### 2.3 Bin-test RHS (1.55·f·(λ−g)/[(1−λ)g] upper bound) — all roundings up ✓

`mu(du(mu(frac,1550000000),U-target), du(target-low,low))`

- `mu(frac,1550000000)`: 1.55·f rounded **up**
- `du(·,U-target)`: 1.55f/(1−λ) rounded **up**
- `du(target-low,low)`: (λ−g)/g rounded **up**
- outer `mu`: product rounded **up**

Numerical check: fixed-point RHS ≥ exact RHS in all sample cases. ✓

### 2.4 Test direction — conservative ✓

`if LHS < RHS: break` rejects when the **lower** bound on LHS is below the
**upper** bound on RHS. This makes rejection more likely and acceptance
harder — the safe direction. A failed test retains the original OVERLAP
bound. ✓

### 2.5 length (d upper bound) and vlow (v lower bound) ✓

- `length = du(U, md(s, U−du(mu(high,B),4037000000)))`: mu rounds hB up,
  du rounds hB/4.037 up, U−(·) rounds down, md rounds s·(·) down,
  outer du rounds 1/(·) up. Net: length ≥ d. ✓
- `vlow = U−du(max(0,mu(P,K)−l),s)`: mu rounds PK up, du rounds (PK−l)₊/s
  up, U−(·) rounds down. Net: vlow ≤ v. ✓

## 3. Guard comparisons — correct

| Guard | Location | Verdict |
|---|---|---|
| `frac>cap*10000000` | per-choice skip | Strict >; f=f_max allowed. Generator check is strict <, so f=f_max sits exactly at the validated boundary. ✓ |
| `vlow<=0 or trial>=budget` | per-choice skip | vlow≤0: denominator non-positive. trial≥budget: j*≥a, dual parameter t=j*/(a−j*) undefined. Both correct. ✓ |
| `high<=low` | inner loop skip | Skips empty/reversed bins. Since lam<0.40<0.50≤target (see O2), low<target on entry and low only increases to values ≤target. target−low≥0 always. ✓ |
| `lam>=100000000 && s>=24*U && rat>=220000000` | entry guard | lam≥0.10 (score floor), s≥24 (frozen recursion), rat≥0.22 (b≤0.78). No global frac guard — per-choice caps handle it (f>0.16 skips all choices, retains OVERLAP). ✓ |
| `lam>=500000000` (post-block) | j-increment factor select | Changed from `lam>=580000000`. Original lam<0.40, all targets≥0.50, so this correctly distinguishes trial success (apply 1.55) from failure (factor U=1.0). ✓ |

### 3.1 Python `else` vs C++ `if(low==target)` — equivalent under the precondition

The Python inner loop uses a `for...else` clause (executes when the loop
completes without `break`); the C++ uses `if(low==target)` after the loop.
These are equivalent **when lam<target** (guaranteed: lam<0.40<0.50≤target,
see O2): the last grid point is target itself, so a fully successful loop
sets low=target in both languages. The loop is never empty (minimum target
0.50 > 0.11 start) and never fully skipped (lam<target). ✓

### 3.2 Post-block j increment consistency

After the trial block, `j+=md(dd(lam,U-lam),md(md(frac,frac),(1550000000 if lam>=500000000 else U)))//2`.
When a trial succeeds, lam=target and this recomputes the same increment
that was tested as `trial` inside the loop (same formula, same roundings).
When no trial succeeds, lam retains its original OVERLAP value (<0.40) and
the factor is U=1.0 (no 1.55 boost). ✓

### 3.3 Length denominator positivity

[SLOPE_TRIALS.md:24](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/SLOPE_TRIALS.md:24)
claims `.68·5.065 < 4.037`. Verified: 0.68×5.065 = 3.4442 < 4.037 (verify_134,
B=5.065) and 0.68×5.064 = 3.44352 < 4.037 (verify_139, B=5.064). The maximum
bin endpoint is the maximum target 0.68, so hB ≤ 0.68·B < 4.037 for all bins,
keeping 1−hB/4.037 > 0. ✓

## 4. LOCAL_DENSITY.md and local_density.py

### 4.1 Centered kernel correction term — correctly added, conservatively rounded

[local_density.py:14](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/local_density.py:14)
replaces `du(2*length,span)` with `du(2*length,span)+dd(length+md(length,length)//2,mu(span,span))`.
In the source context ([density_price.py:9](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/density_price.py:9)):

    area=max(0,dd(2*length,2*U+length)-du(2*length,span))

After replacement, left-to-right evaluation gives
`...−du(2*length,span)+dd(...)` — the correction **is added** (not
subtracted), matching [LOCAL_DENSITY.md:5](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/LOCAL_DENSITY.md:5)
`2v/(2+v) − 2v/u + (v+v²/2)/u²`. ✓

Rounding of the correction term:
- Numerator `length+md(length,length)//2`: md rounds length² down, //2 floors
  → lower bound on v+v²/2 ✓
- Denominator `mu(span,span)`: rounds span² up → upper bound on u² ✓
- `dd(numerator,denominator)`: rounds down → lower bound on (v+v²/2)/u² ✓

### 4.2 Monotonicity claim — verified

[LOCAL_DENSITY.md:7](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/LOCAL_DENSITY.md:7)
claims the derivative of `2v/(2+v) − 2v/u + (v+v²/2)/u²` with respect to u
is `2v(u−1−v/2)/u³`. Verified symbolically:
d/du[−2v/u + (v+v²/2)/u²] = 2v/u² − (2v+v²)/u³ = (2vu−2v−v²)/u³ =
2v(u−1−v/2)/u³. For u≥1+v, u−1−v/2 ≥ v/2 > 0, so the estimate increases
in u. Evaluating at the lower span is therefore conservative. ✓

### 4.3 Band intersection — outward enclosure correct

[local_density.py:11](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/local_density.py:11):
- Lower: `max(band[0]*U, U+md(p,U+k))` — md rounds p(1+k) down → lower
  bound on S=1+p(1+k′) ✓
- Upper: `min(band[1]*U, U+mu(P,U+K))` — mu rounds P(1+K) up → upper
  bound on S ✓

The structural asserts (`block.count(lower)==3`, `block.count(upper)==1`)
confirm the transformation hits exactly the expected sites: `band[0]*U`
appears twice in `dd(band[0]*U,band[0]*U+A)` and once in `md(band[0]*U,area)`;
`band[1]*U` appears once in `dd(U+p,band[1]*U+A)`. ✓

### 4.4 G constant change — consistent with doc

`G=md(p,k)+4*U` → `G=md(p,k)+4037000000` implements "use K≥4.037 from
FAMILY" ([LOCAL_DENSITY.md:11](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/LOCAL_DENSITY.md:11)).
The cap `85*U` is unchanged (it is the end marker, not modified). ✓

### 4.5 Additional lower-k provision

[verify_local_density.py:8](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_local_density.py:8)
adds `k=dd(g,p)` alongside the existing `K=du(g,p)`. The `sharpen`
transformation references `md(p,U+k)` (lower k) in the band intersection,
which requires this additional lower-bound variable. The provision is
correct and necessary. ✓

## 5. Objections

**O1 (nonblocking): The (65,7) generator check has minimal absolute margin.**
The check 31·4² = 496 < 500 = 20·5² passes by only 4 in exact integer
arithmetic. While there is no floating-point risk (the generator uses
Fraction), the margin is two orders of magnitude smaller than most other
pairs. If the b≤39/50 bound or the f≤7/100 cap is ever relaxed, this pair
would be the first to fail. Consider documenting the margin.

**O2 (nonblocking): The lam<0.40 precondition is structural, not checked in
the guard.** [SLOPE_TRIALS.md:20](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/SLOPE_TRIALS.md:20)
states g∈[.10,.40) "by SHORTER_FLOOR", which [SHORTER_FLOOR.md:75-77](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/SHORTER_FLOOR.md:75)
derives from the template running the harmonic block only for L≤1 (giving
λ=(4.037/B)·L/(1+L) < 0.4). The entry guard in adaptive_trials.py checks
only `lam>=100000000` — there is no `lam<400000000` check. If the template
structure ever changes to admit L>1, lam could exceed 0.40, and for targets
≤lam the Python `else` clause would set lam=target (lowering it) while C++
`if(low==target)` would not — a silent divergence. The current template
makes this unreachable, but a defensive `lam<400000000` guard would
eliminate the fragility.

**O3 (nonblocking): The bin-test RHS drops the `max(0,...)` clamp.**
The prior templates (verify_mean_gap.py, adaptive_bins.py via adapt()) use
`du(max(0,580000000-low),low)`; adaptive_trials.py uses `du(target-low,low)`
without the clamp. This is safe because low≤target is invariant under the
loop structure (low starts at lam<0.40<0.50≤target and only increases to
grid points ≤target). But the clamp's absence means a future modification
that breaks the invariant would produce a negative numerator silently.
Restoring `max(0,target-low)` would be harmless and defensive.

**O4 (nonblocking): The Python/C++ structural difference is undocumented.**
[SLOPE_TRIALS.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/SLOPE_TRIALS.md)
does not mention that the Python implementation uses a `for...else` clause
while C++ uses `if(low==target)`. They are equivalent under the lam<target
precondition (§3.1), but a reader comparing the two generated paths would
not find this explained.

**O5 (nonblocking): The post-block sentinel change to 500000000 is not
justified in the doc.** [adaptive_trials.py:53](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/adaptive_trials.py:53)
changes `lam>=580000000` to `lam>=500000000`. The value 500000000 is the
minimum target across all choices, so any successful trial sets lam≥0.50.
The doc says "Only a success can produce a value ≥.50" but does not
explicitly connect this to the sentinel change in the j-increment factor
selection.

**O6 (nonblocking): LOCAL_DENSITY coverage limitation is documented but
worth repeating.** [LOCAL_DENSITY.md:14](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/LOCAL_DENSITY.md:14)
states "This does not check the startup integral." The 3150 rational checks
in verify_local_density.py cover the centered increment only. The full
integral coverage must be verified separately (as the doc notes for the
134–138 window: "Integral coverage must be verified separately before using
this window"). This is correctly disclosed but remains an open verification
item.

## Replay-dependent claims not independently confirmed

Per the no-lengthy-replay instruction, I did not run verify_134.py,
verify_139.py, or verify_local_density.py. Consequently I do not independently
confirm: the box counts, chord excesses (42845030 and 35068508 trillionths),
minimum projected margins (1583675 and 603915 trillionths), the 534-record /
144024-cell structural counts, successful exit statuses, or paired C++/Python
agreement cited in LOCAL_DENSITY.md, DENSITY_PRICE.md, and SLOPE_TRIALS.md.
