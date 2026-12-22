# Review of MIXED_TRIALS.md, mixed_trials.py, verify_98.py, verify_91.py

Independent review sub-agent. Scope: mathematical bins, rounding, parameter
substitutions. Static analysis plus one execution of `python3 -B mixed_trials.py`
(all six rows PASS). No replays of verify_98.py / verify_91.py (they exec a large
pipeline); those are reviewed statically only.

## Verified correct

### 1. Coefficient scaling (mixed_trials.py `coefficients`)

With t = h/8 and c in hundredths, the integer coefficients satisfy:

- 1600·A = 1600 + 4h(100−c)  where A = 1+2t(1−c)
- 1600·B' = 25h² + 4hc       where B' = t²+2tc
- 1600·T = 25h²              where T = t²

Checked algebraically and numerically for all six rows. The in-code assert
`A==1+2*t*(1-C) and B==t*t+2*t*C and T==t*t` (with A,B,T = F(x,1600)) is
consistent. Matches MD: "integer coefficients 1600(A,B',t²)".

### 2. Bin counts

`range(200, 10*lam)` gives 10·λ−200 bins per row: 370, 420, 370, 440, 420, 440.
Matches MD exactly and matches program output.

### 3. Chord condition for α ≥ λ

Assert `(1-C)**2*L >= C*C` is equivalent to √λ ≥ c/(1−c), which JOINT_RECIPROCAL.md
shows is the condition for the chord √α ≥ c+(1−c)α on [λ,1]. Numerically:

| row (c,λ) | (1−c)²λ | c² | margin |
|---|---|---|---|
| (.43,.57) | 0.185193 | 0.1849 | +0.000293 |
| (.44,.62) | 0.194432 | 0.1936 | +0.000832 |
| (.44,.64) | 0.200704 | 0.1936 | +0.007104 |

All pass. Row 1 margin is thin (~3×10⁻⁴) but positive. Since c ≤ 0.44 < 0.5, the
chord slope 1−c exceeds the derivative of √x at x=1 (which is 1/2), so the concave
curve stays above the chord on the whole interval — the analytic α≥λ argument is
sound for all rows.

### 4. Denominator mean bound

Assert `(.78+.07·7/27)²·1.55 < 1`: numerically 0.79814…² × 1.55 ≈ 0.98741 < 1.
The bound (λ/(1−λ)−1)/3 ≤ 7/27 for λ ≤ 0.64 holds, with equality at λ = 0.64
(exactly 7/27). Consistent with MD and with JOINT_RECIPROCAL.md's λ≤.60 → .78+.07/6.

### 5. Endpoint checking logic

The residual R(α) = α/u + t²/(1−u) − Aα − B' − A·1.55·0.07·(λ−α)₊/(1−λ) is affine
in α on each side of λ (the (λ−α)₊ term is piecewise linear). On a bin [g,h] with
h ≤ λ, the minimum is at an endpoint. The code checks both `i` and `i+1`. Correct.

### 6. Minimization over u ∈ (0,d]

f(u) = α/u + t²/(1−u) has unrestricted minimum at u* = √α/(√α+t) with value
(√α+t)². The condition u* ≥ d is equivalent to t²d² ≤ α(1−d)². The code:

- `if d<1 and T*d*d <= x*(1-d)**2:` → use endpoint value x/d + T/(1−d). Correct:
  f decreasing on (0,u*] ∋ (0,d], so min at u=d.
- else → use x + T + 2t·√x ≈ (√x+t)². Correct for both sub-cases (d≥1, or u*<d).

### 7. Integer square root rounding

`isqrt(endpoint*10**15)/10**9` = floor(√(x·10¹⁸))/10⁹ = floor(√x·10⁹)/10⁹ ≤ √x.
Rounding √x down makes `lower` smaller, which makes the assert harder to satisfy —
conservative direction. Spot-checked at endpoints 200, 500, 569, 640: all
conservative. Matches MD: "rounded down by integer square root."

### 8. d formula

`d = 1/[(sv/100)·(1 − h·5100/4037)]` where h = (i+1)/1000 (right endpoint).

Derivation from JOINT_RECIPROCAL.md's frozen score inequality Bα ≥ K(1−1/(Sℓ_i)):
u = ℓ_i/V_i ≤ 1/[S·V·(1−Bα/K)] ≤ 1/[SV_floor·(1−5.1h/4.037)] using B≤5.1, K≥4.037,
α≤h. Using the right endpoint h gives the largest d, which is the conservative
choice valid across the whole bin. Using the product floor sv/100 instead of
separate S_min·V_min is the refinement described in MD ("use the exact
SV_i≥S−J=1+p+L"). Numerically d ∈ (0,1) for all rows and all bins (min ≈ 0.064,
max ≈ 0.270), so no division-by-zero or sign issues.

### 9. RHS of the pointwise assert

`A*x + B + A*1.55*0.07*(L-x)/(1-L)` equals Aα + B' + A·1.55·0.07·(λ−α)₊/(1−λ)
for x ≤ L (at x=L the last term vanishes). Matches the pointwise inequality in
JOINT_RECIPROCAL.md generalized to t>0. The 0.07 is the f ≤ min(.07, …) cap,
consistent with `fj = min(frac, 70000000)` in `strengthen`.

### 10. strengthen() generated code

- `tj = rawScore + md(dd(lam·10⁷, U−lam·10⁷), md(md(fj,fj), 1550000000))//2`
  decomposes as j + [λ/(1−λ)]·[1.55·f²]/2 = j + 1.55·λ·f²/(2(1−λ)). Matches MD.
- `net = A*tj + B*j0 − T*haz` with A,B,T the 1600-scaled integer literals, then
  `net//1600` only when net>0, rounding down. Matches MD: "divides only the
  positive net, rounding down."
- Condition `alphaMin>=200000000` enforces α ≥ 0.20, matching MD "Require α_i≥.20".
  (JOINT_RECIPROCAL used 150000000 = 0.15; the tightening to 0.20 is intentional
  per MD.)
- Condition `U+p+l >= sv*10**7` checks 1+p+L ≥ sv/100, the product floor.
  Consistent with MD's "SV_i ≥ S−J = 1+p+L".

### 11. Parameter substitutions in verify_91.py vs MD (91–97)

| MD claim | verify_91.py | OK? |
|---|---|---|
| N=97 | `('226','97',3)`, `charge(source,97)`, `boost(s,97)` | yes |
| κ=4.078 | `('4055','4078',1)`, `F(4078,1000)`, `A=4078*U//1000` | yes |
| e=.040 | `('170,10000','400,10000',1)`, `('17000000','40000000',1)` | yes |
| shift .110 | `('47000000','110000000',2)`, `('470,10000','1100,10000',1)` | yes |
| shift .100 | `('425,10000','1000,10000',1)` | yes |
| caps 1.11, 1.12 | `F(110,100)→F(111,100)`, `F(111,100)→F(112,100)` in `scale` | yes |
| local denom 4.037·4.077 | `old.replace(',4037',',4077')` | yes |
| legacy .120 | `('500,10000','1200,10000',1)` | yes |
| error .170 below 20 | `('73,1000','170,1000',1)`, `('73000000','170000000',1)` | yes |
| .1049 below 24 | `('444,10000','1049,10000',1)`, `('44400000','104900000',1)` | yes |
| reduced to .1027 for r≥.0317 | `('437,10000','1027,10000',1)`, `('133,10000','317,10000',1)` | yes |
| range 91–97 | `('214..226','91..97',1)` | yes |
| 2N substitution | `('452','194',4)` where 194 = 2·97 | yes |

### 12. Execution

`python3 -B mixed_trials.py` passes all six rows with the exact bin counts
claimed in MD.

## Findings

### F1. Projected totals in MD do not match verify_91.py (first three bands)

MD: "Initial projected totals are 9142,10893,10219,9444,7464,4503 in the
ROOT_REFRESH convention."

verify_91.py substitutes: `24:6142, 29:7893, 30:9219, 32:9444, 36:7464, 42:4503`.

| band | MD | code | diff |
|---:|---:|---:|---:|
| 24 | 9142 | 6142 | +3000 |
| 29 | 10893 | 7893 | +3000 |
| 30 | 10219 | 9219 | +1000 |
| 32 | 9444 | 9444 | 0 |
| 36 | 7464 | 7464 | 0 |
| 42 | 4503 | 4503 | 0 |

The last three match; the first three differ by round thousands. If "ROOT_REFRESH
convention" adds a per-band baseline, that baseline and its derivation are not
documented in MIXED_TRIALS.md or in either verify script. This needs either a
correction to the MD numbers or an explicit explanation of the convention.

### F2. "90 chord steps" is ambiguous

MD: "For 91–97 use 90 chord steps (excess 64207420 trillionths)".

verify_91.py contains `tangent_cut.cpp.replace('ix<4','ix<10')` and
`tangent_cut.py.replace('range(4)','range(10)')` — i.e. 10 chord steps, identical
to verify_98.py. The value 90 appears only as the substitution `('213,g0','90,g0',1)`
and in `witness(90,…)`. It is unclear whether "90 chord steps" refers to the
parameter 90 or to a step count; if it is a step count, the code changes 4→10, not
to 90. The excess figure 64207420 trillionths is not derivable from the reviewed
files.

### F3. α ≥ λ case is asserted, not bin-checked

MD says "For α≥λ use the same chord on √α." mixed_trials.py's bin loop covers only
α < λ (`range(200,10*lam)`). The α≥λ case relies entirely on the analytic chord
argument, whose precondition √λ ≥ c/(1−c) is checked by the assert
`(1-C)**2*L >= C*C`. This is mathematically sufficient (see §3 above, including
the slope condition c<0.5), but there is no explicit computational check of the
chord inequality √α ≥ c+(1−c)α at any α ≥ λ. A one-line assert sampling a few
α ∈ (λ,1] would close this gap.

### F4. UPPER408 and FINITE_MASS are not referenced in the reviewed scripts

MD: "Both use UPPER408 above 54 and JOINT_RECIPROCAL below" and "Apply these
additional trials in verify_98.py using FINITE_MASS".

JOINT_RECIPROCAL is imported in both verify_98.py and verify_91.py
(`from joint_reciprocal import strengthen as combine`). Neither UPPER408 nor
FINITE_MASS appears in either file's imports or substitutions. They may be applied
inside verify_mean_gap.py (the common base) or in modules further down the pipeline
(e.g. projected_mass, finite_hazard), but this cannot be confirmed from the four
reviewed files. The MD should name the file where each is applied.

### F5. The 4.037 in the d formula vs κ = 4.075 / 4.078

mixed_trials.py hardcodes `F(5100,4037)` in the d formula (i.e. B≤5.1, K≥4.037).
verify_98.py uses κ=4.075 and local denominator 4.037·4.074; verify_91.py uses
κ=4.078 and local denominator 4.037·4.077. The 4.037 lower bound on K is
consistent with JOINT_RECIPROCAL.md's "4.037≤K", but MIXED_TRIALS.md does not
state that the same 4.037 floor applies to both the 98–109 and 91–97 windows
despite their different κ values. If K can be lower than 4.037 in either window,
the d formula would be invalid. This should be stated explicitly.

### F6. Preliminary numbers are unverifiable from static review

"excess 64207420 trillionths", "projection margin was 18195 trillionths at 534
intervals and 144024 cells", "Mass checks used 321 and 1187 boxes", "The six
moment checks used 2863,1267,1339,1211,407,173" — none of these can be confirmed
without running the full pipeline. The MD itself states "These preliminary checks
require separate integral verification," which is an appropriate caveat, but the
numbers should be traceable to a named script or log.

## Objections

1. **F1 must be resolved before sign-off.** Either the MD's projected totals are
   wrong, or the code's band values are wrong, or the ROOT_REFRESH convention
   adds undocumented offsets of +3000/+3000/+1000 to bands 24/29/30. Silent
   discrepancies of this size in load-bearing constants are not acceptable in a
   verification document.

2. **F2 should be clarified.** "90 chord steps" either misdescribes the code
   (which sets 10 steps) or mislabels the parameter 90. Fix the MD wording.

3. **F5 needs an explicit invariant.** State in MIXED_TRIALS.md that K ≥ 4.037
   holds in both windows (with a pointer to where it is enforced), since the
   correctness of every d computation depends on it.

## Minor observations (no action required)

- The `print('PASS',…)` in `verify()` fires once per row both in `__main__` and
  when called from `strengthen()`. Harmless, but `strengthen` triggers six PASS
  lines per engine generation as a side effect.
- The `d<1` guard in the endpoint condition never triggers for the given rows
  (d ≤ 0.27 always); it is dead code defensively retained. Fine to keep.
- Row 1's chord margin ((1−c)²λ − c² ≈ 3×10⁻⁴) is the thinnest in the set. If c
  or λ are ever revised, this row is the most likely to break.
