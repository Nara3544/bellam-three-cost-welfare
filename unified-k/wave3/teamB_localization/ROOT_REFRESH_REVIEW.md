# Review of ROOT_REFRESH, verify_129, verify_125, verify_121

## Scope and method

Reviewed this snapshot:

- [ROOT_REFRESH.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/ROOT_REFRESH.md)
- [verify_129.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_129.py)
- [verify_125.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_125.py)
- [verify_121.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_121.py)

Reference points: [verify_134.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_134.py), [PREFIX_MEAN.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/PREFIX_MEAN.md), [prefix_mean.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/prefix_mean.py), [verify_mean_gap.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_mean_gap.py), [verify_band_mass.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_band_mass.py), [verify_tangent_price.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_tangent_price.py).

Method: line-by-line diff of all three target scripts against verify_134.py and against each other; traced every string replacement in the patch chains; cross-checked every numeric claim in ROOT_REFRESH.md against the corresponding code substitution; traced the `widened()` loading path for verify_band_mass.py. No replays executed, no git mutations, no delegation.

## Verdict

The fresh root search is correctly implemented and is the sole algorithmic addition relative to verify_134.py. All parameter substitutions (κ, δ, N, chord steps, denominators, shift allowances, legacy bounds, below-20/below-24 thresholds, reduced-error minimums, length floors, threshold tables, new totals) match ROOT_REFRESH.md exactly. The mass-floor 143→142 substitution reaches both integral implementations and verify_band_mass.py through the `widened()` chain as documented.

One documentation discrepancy (O1: initial totals for bands 24/29/30 are consistently 3000/3000/1000 higher in the note than in code), one documentation omission (O2: length floor at band 36 not stated for the 129–133 window), and unverified runtime claims (O3) are the remaining objections. No blocking implementation error found.

## Findings

### 1. Fresh root search: correctly implemented, correctly scoped

The sole structural difference between the three target scripts and verify_134.py is the 24-bisection block in `refine()` (present at lines 76–85 of verify_129.py, verify_125.py, verify_121.py; absent from verify_134.py):

```python
if 32*Q < U <= 36*Q and p:
    a,b=0,low-t
    for _ in range(24):
        test=(a+b+1)//2
        if not test:break
        try:
            env['root'](low,t,test)
            a=test
        except AssertionError:b=test-1
    p=a
```

- **Scope.** The guard `32*Q < U <= 36*Q` uses the band's right endpoint U. Since S ranges up to U within a band, this correctly captures "32 < S ≤ 36" as stated in [ROOT_REFRESH.md:5-6](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/ROOT_REFRESH.md:5). At U=32 the block is skipped (strict inequality), consistent with S=32 belonging to the lower band.
- **Search interval.** `a,b=0,low-t` searches [0, L−t] as documented. The `if not test:break` guard prevents testing 0, so a=0 is never validated by a call — it serves only as the initial lower bound, which is safe because p=0 means "no positive floor" and is trivially admissible.
- **Bisection invariant.** `test=(a+b+1)//2` is the ceiling midpoint. On success `a=test`; on failure `b=test-1`. The invariant "all values ≤ a pass, all values > b fail" is maintained throughout. 24 iterations on an interval of size at most ~16·10¹² gives resolution ~10⁶, sufficient for integer search.
- **Zero interpretation.** The `and p` guard means p=0 skips the block entirely, matching "Zero has the same interpretation as in PROJECTED."
- **Midpoints.** The `fine` loop retains `for _ in range(16)` for midpoint bisections, matching "Midpoints still use 16 bisections."
- **No optimality needed.** ROOT_REFRESH.md argues the full PROJECTED check re-verifies every record, so the bisection need not find the true maximum. This is sound: an under-estimate of p only weakens the floor, and the downstream check catches any invalid record.
- **Mesh boundary assertions.** `assert all(any(4*row[0]==i*Q for row in out) for seq in steps.values() for i,_ in seq)` and the analogous 8× check for `optional` verify every threshold coincides with an actual mesh boundary, as claimed by "All thresholds are checked against the actual mesh."

### 2. All parameter substitutions match ROOT_REFRESH.md

Every numeric claim in the note was cross-checked against the corresponding code replacement. All match:

| Parameter | 129–133 doc | verify_129.py | 125–128 doc | verify_125.py | 121–124 doc | verify_121.py |
|---|---|---|---|---|---|---|
| κ | 4.066 | `4055→4066` | 4.067 | `4055→4067` | 4.068 | `4055→4068` |
| δ ceiling | .028 | `170,10000→280,10000` | .029 | `→290,10000` | .030 | `→300,10000` |
| chord steps | 128 | `213,g0→128,g0` | 124 | `→124,g0` | 120 | `→120,g0` |
| N | 133 | `226→133` (×3) | 128 | `→128` (×3) | 124 | `→124` (×3) |
| 2N | 266 | `452→266` (×4) | 256 | `→256` (×4) | 248 | `→248` (×4) |
| denominator | 4.037·4.065 | `,4037→,4065` | 4.037·4.066 | `→,4066` | 4.037·4.067 | `→,4067` |
| shift 1 | .077 | `47000000→77000000` | .07975 | `→79750000` | .0825 | `→82500000` |
| shift 2 | .070 | `425,10000→700,10000` | .0725 | `→725,10000` | .075 | `→750,10000` |
| legacy bound | .084 | `500,10000→840,10000` | .087 | `→870,10000` | .090 | `→900,10000` |
| below 20 | .119 | `73,1000→119,1000` | .124 | `→124,1000` | .128 | `→128,1000` |
| below 24 | .0731 | `444,10000→731,10000` | .0757 | `→757,10000` | .0783 | `→783,10000` |
| reduced error | .0719 | `437,10000→719,10000` | .0744 | `→744,10000` | .077 | `→770,10000` |
| min r_lo | .0221 | `133,10000→221,10000` | .0229 | `→229,10000` | .0237 | `→237,10000` |

The `F(406,100)→F(4066,1000)` / `F(506,100)→F(5066,1000)` replacements and the `A=405*U//100→A=4066*U//1000` replacements are consistent with each window's κ and B values. The `134000000+0*box_x→133000000+0*box_x` replacement is uniform across all four scripts (including verify_134.py) and appears to be a mesh-structure constant independent of N.

### 3. Threshold tables and new totals match exactly

All values in the ROOT_REFRESH.md tables match the `optional` and `steps` dictionaries:

- **129–133:** `optional=(6966,6862,6753,6639,6520,6396,6267)` at 233–239 (i.e. 29.125–29.875 in eighths); `steps[32]` = 5672,5568,5204,4821,4418 at 122,124,125,126,127 (30.5–31.75 in quarters); `steps[36]` = 3500,3050,2600,2100,1100,100 at 129,130,131,132,134,136 (32.25–34). All match the doc table.
- **125–128:** `optional=(7227,7125,7017,6904,6786,6663,6535)`; `steps[32]` = 5945,5847,5484,5103,4703; `steps[36]` = 3800,3350,2900,2400,1400,400. All match.
- **121–124:** `optional=(7489,7388,7281,7169,7052,6930,6804)`; `steps[32]` = 6219,6125,5765,5386,4988; `steps[36]` = 4100,3650,3200,2700,1700,700. All match.

The threshold-to-mesh-boundary mapping (8× for band 30 eighths, 4× for bands 32/36 quarters) is identical across all three scripts and consistent with the PREFIX_MEAN.md description for verify_134.py.

### 4. Mass floor 1.42: substitution reaches all three consumers

ROOT_REFRESH.md states "The mass floor on [24,30] is 1.42, verified by the same substitution in verify_band_mass.py as in both integral implementations." Tracing the chain:

1. `scale()` in each target script replaces `143*U/` → `142*U/` (2 occurrences), changing `low_mass=143*U//100` to `low_mass=142*U//100` in the generated startup sources (both Python and C++ integrals).
2. The same `scale()` call prepends `replace('F(143,100)','F(142,100)')` before the existing `replace('r=(1+4/S)/B',...)` in the `widened()` loading path.
3. `widened('verify_band_mass.py')` (defined in verify_tangent_price.py:55-57) reads verify_band_mass.py and applies the accumulated replacements, so `F(143,100)` on line 15 becomes `F(142,100)` and `r=(1+4/S)/B` on line 8 becomes `r=(1+F(4037,1000)/S)/B`.
4. The B parameter in verify_band_mass.py (`B=1+F(501,124)`) is upgraded through the `common` chain: `F(501,124)` → `F(4050,1000)` (original `widened`) → `F(4055,1000)` (verify_mean_gap.py `common`) → `F(4066,1000)` / `F(4067,1000)` / `F(4068,1000)` (per-window), yielding B = 5.066 / 5.067 / 5.068 respectively, matching each window's κ+1.

This contrasts with verify_134.py, which has no `143*U/→142*U/` block and retains M=1.43 per PREFIX_MEAN.md. The lower mass floor (1.42 vs 1.43) for the smaller windows is consistent with their tighter parameter budgets.

### 5. Length floors match the documentation

| Window | Band 29 (coarse, final) | Band 36 (coarse, final) | Doc match |
|---|---|---|---|
| 129–133 | .140, .232 | .164, .104 | 29: .232 stated; 36: not stated (O2) |
| 125–128 | .140, .230 | .164, .104 | both stated, match |
| 121–124 | .138, .229 | .162, .104 | both stated, match |
| 134–143 (ref) | .140, .234 | .164, .104 | per PREFIX_MEAN.md |

The code replacements are:
- verify_129.py: `29,235,140→29,232,140`; `36,165,105→36,164,104`
- verify_125.py: `29,235,140→29,230,140`; `36,165,105→36,164,104`
- verify_121.py: `29,235,140→29,229,138` (also `29:140→29:138`); `36,165,105→36,162,104`

### 6. Generated-script replacements are consistent

The `scale()` function is structurally identical across all three target scripts and verify_134.py, with only numeric substitutions differing. The total-versus-addition accounting (band 30 stores `total−1000` in the projection dictionary; bands 32/36 store totals directly since their original epsilon is zero) is unchanged from the verify_134.py pattern previously reviewed in PREFIX_MEAN_REVIEW.md finding 5. The Python/C++ error-scope separation (`optional_error` in C++, moved `err` assignments in Python) is also unchanged.

## Objections

### O1 — Initial totals in ROOT_REFRESH.md do not match code values for bands 24, 29, 30

ROOT_REFRESH.md states initial totals that are consistently higher than the code for the first three bands across all three windows:

| Window | Band | Doc "initial" | Code value | Difference |
|---|---|---:|---:|---:|
| 129–133 | 24 | 7369 | 4369 | +3000 |
| 129–133 | 29 | 8402 | 5402 | +3000 |
| 129–133 | 30 | 7064 | 6064 | +1000 |
| 125–128 | 24 | 7586 | 4586 | +3000 |
| 125–128 | 29 | 8655 | 5655 | +3000 |
| 125–128 | 30 | 7325 | 6325 | +1000 |
| 121–124 | 24 | 7802 | 4802 | +3000 |
| 121–124 | 29 | 8907 | 5907 | +3000 |
| 121–124 | 30 | 7586 | 6586 | +1000 |

Bands 32, 36, 42 match exactly in all three windows. The consistent +3000/+3000/+1000 pattern suggests the doc may be reporting totals inclusive of band-specific epsilons that the code subtracts (analogous to the 1000 epsilon on band 30 documented in PREFIX_MEAN.md), but this is not explained in ROOT_REFRESH.md. If the doc values are the intended totals, the code understates the first three bands; if the code values are correct, the doc overstates them. Either way the note should clarify the relationship, as PREFIX_MEAN.md does for the band-30 epsilon.

### O2 — Length floor at band 36 not documented for the 129–133 window

ROOT_REFRESH.md states "The length floor for the band ending at 29 is .232" for the 129–133 window but does not state the band-36 length floor. The code sets it to .164 coarse / .104 final (same as 125–128 and 134–143). The smaller-windows table does document band-36 lengths for 125–128 (.104, .164) and 121–124 (.104, .162), so the omission for 129–133 appears accidental rather than intentional.

### O3 — Runtime claims not independently reproduced

The following claims in ROOT_REFRESH.md require execution to verify and were not reproduced per the no-long-replay instruction:

- Chord excess: 24984504 (129–133), 56735668 (125–128), 68209640 (121–124) trillionths
- Projected margins: 952270 (129–133), 406573 (125–128), 87489 (121–124) trillionths
- 534 intervals / 144024 cells for all three projection replays
- [32,36] box counts: 11929 (129–133), 14671 (125–128), 19535 (121–124)
- "The earlier construction failed to resolve [32,36]" — the nature of the prior failure is not documented

The static structure (threshold values, mesh boundary assertions, parameter substitutions) is consistent with these claims, but the actual numeric outcomes remain unverified by this review.
