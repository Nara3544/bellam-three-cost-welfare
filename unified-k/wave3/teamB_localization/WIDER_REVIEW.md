# Review of WIDER_PRICE.md, verify_cap4042.py, verify_wider_price.py

Reviewer: independent sub-agent. All verifiers run under
`~/.local/bin/uv run --offline --python 3.12 python -B`.

## 1. Execution results

Both scripts pass end-to-end.

`verify_cap4042.py`:
- S54: 17 intervals, 4360 mesh cells, least scaled margin 49493441613
  (i.e. 0.049493441613). Matches WIDER_PRICE.md §Global inputs.
- PROJECTED: 150 intervals, 19928 mesh cells, least scaled margin
  478639946 (i.e. 0.000478639946). Matches WIDER_PRICE.md.

`verify_wider_price.py` (C++ mode):
- CHORD_WITNESS 901-cost excess: 4100907 trillionths. Matches
  WIDER_PRICE.md §Full activation (4100907/10^12).
- Box counts: 8583 7933 24175 2905 4561 7467 17199 21987 28473.
  Matches WIDER_PRICE.md exactly.

`verify_wider_price.py --python`:
- Same box and cell counts per band as C++ mode.
- Max scaled sum 2238958613967. Matches WIDER_PRICE.md.

## 2. verify_cap4042.py audit

### 2.1 Regex replacement is complete and correct

The substitutions `\b501\b`→`2021` and `\b124\b`→`500` were checked
against both target files:

- `verify_S.py`: 501 and 124 appear only on line 7
  (`g, loss = 501, 124`). All downstream uses reference the variables
  `g`/`loss`, so the single substitution propagates everywhere.
- `verify_projected.py`: 501 appears on lines 25, 50, 87, 89; 124 on
  lines 25, 50, 87. All are the cap ratio or its scaled comparisons.
  No other numeric literal contains 501 or 124 as a substring, and
  word boundaries prevent partial matches (verified: `1240`, `1124`,
  `5010`, `1501` are all untouched).

The comment on verify_S.py line 7 also has its literals replaced;
this is harmless.

### 2.2 Root-adjustment argument order is correct

- For S_data: `fun = checkroot(U, t, p)`. The driver calls
  `fun(rec[0], left, row[2])` with `left` tracking the current mesh
  left endpoint (starts at Q, updates to `row[0]`). This matches
  `checkroot(U, t, p)` as called inside `check()`.
- For projected: `fun = root(L, t, p)`. The driver calls
  `fun(lower, row[0], row[2])` with `lower` tracking the interval
  left endpoint (starts at 20Q, updates to `rec[0]`=U after each
  record). This matches `root(L, t[i], p[i])` as called inside
  `check()`.

### 2.3 Root-reduction direction is correct

The root inequality `(t+p)·exp((U-t-p)/p) ≥ U + A₀` has a LHS that is
strictly decreasing in p (PROJECTED.md §3). Reducing p therefore
makes the inequality easier to satisfy, which is the correct
direction when A₀ increases from 501/124≈4.04032 to 2021/500=4.042.

Empirical check: with the new constants and no reduction, 4350/4360
S-roots and 17868/17868 projected roots fail. After reduction:
- S: 10 roots need 0 steps, 4350 need exactly 1 step. Max steps = 1.
- projected: all 17868 need exactly 1 step. Max steps = 1.
- Minimum reduced p: 557900692123 (S), 4443382653399 (projected).
  No root is reduced to zero.

The 100-iteration cap in the driver is never approached. The single
9999/10000 reduction (~0.01%) suffices because the relative change in
A₀ is only ~0.04%.

### 2.4 Reduced roots remain semantically valid

A reduced p is a weaker lower bound on the profit P(z), so the root
check still certifies a valid floor. Downstream uses of p (in `C =
ceildiv((U-t-p)*Q**2, t*t)` for S; in `up(area2, 2*pn)` etc. for
projected) become more conservative with smaller p. The final
`env['verify'](data)` re-runs the complete check on the mutated data
and passes, confirming the certificate remains valid with positive
margin.

### 2.5 Minor observation: in-place mutation

The driver mutates `row[2]` in place before calling `env['verify']`.
This is fine for a standalone script but means the original
certificate values are altered during the run. Not an objection.

## 3. verify_wider_price.py audit

### 3.1 All 16 rational assertions independently verified

Each assertion at the top of the script was recomputed with exact
rational arithmetic (BigInt-based). All pass:

| # | Assertion | Value | Threshold |
|---|-----------|-------|-----------|
| 1 | Σ (5/2)^i/i! (i=0..8) | ≈12.1686 | >12 |
| 2 | (12−(13/28.05)(11−2.5−.011))/4 | ≈2.01643 | <2.03 |
| 3 | (2.03−0.65)(1+1/4.05) | ≈1.72074 | >1.7 |
| 4 | 0.801504/0.198496+.004 | ≈4.04188 | <2021/500=4.042 |
| 5 | 29/(1+1/4.05) | ≈23.257 | <24 |
| 6 | k+19(k²/2+k³/6), k=11/18 | ≈4.8817 | >4.05 |
| 7 | 28/(4.05+1) | ≈5.5446 | >5.5 |
| 8 | (1+1.63)/4.05 | ≈0.64938 | <0.65 |
| 9 | d=(1+1/4.05)(.135²/48+5.5²/(48·1500)) | ≈0.000997 | <.004 |
| 10 | (30/16)δ+2.03(δ−d)+0.65d | ≈0.014244 | <.0145 |
| 11 | (30/16+.69)·.004 | =0.01026 | <.0103 |
| 12 | 23/2.63 | ≈8.745 | >8 |
| 13 | 2v/(2+v)−v/9, v=.215 | ≈0.17024 | >4.05·.04=.162 |
| 14 | e=(1+1/4.05)·.185²/48 | ≈0.000889 | — |
| 15 | (24/16)δ+3(δ−e)+0.65e | ≈0.015911 | <.017 |
| 16 | (1+1/4.05)·.0026+min(d,e) | ≈0.004131 | >.004 |

### 3.2 The `edit()` helper is safe

`edit()` asserts `s.count(a)==1` before each replacement, so every
edit target is guaranteed unique. All edits applied without tripping
this assert, confirming each target string occurs exactly once in its
source file.

### 3.3 The `widened()` replacements are correct

- `verify_band_mass.py`: `B=1+F(501,124)` → `B=1+F(2021,500)`. Single
  occurrence, correctly replaced.
- `verify_step_moment.py`: `K=F(501,124);L=1+K` → updated. Single
  occurrence, correctly replaced.
- Both import `bounds` from `verify_inactive_mass.py`, which uses
  `K=R(91,20)=4.55`. The `bounds` function itself is K-independent
  (pure Taylor-sum computation), so the import is unaffected by the
  cap change. The module-level branch-and-bound in
  verify_inactive_mass.py (printing "PASS 22519") runs with K=4.55
  and is not modified; this is a separate prerequisite check, not
  part of the widened verification.

### 3.4 verify_startup_length.py edits

Three distinct executions:
1. Mass check: return statement replaced with `return H>F(6,5)`.
   Uses `C/59` (unchanged). Valid because S+K ≤ 54+4.042 < 59, so
   C/59 remains a conservative lower bound on Qh=C/(S+K). Prints
   "PASS mass 79".
2. Per-band length checks (9 executions): `C/59`→`C/(end+K)` and
   `F(16500,284089)`→`x/(1+x)**2`. The first change tightens the Qh
   bound using the band-specific S upper endpoint (valid since
   S ≤ end). The second parametrizes the length threshold by the
   floor value x. All 9 pass.
3. The original floors {20:250, 24:185, 29:140, 30:135, ...} are used
   for these length checks; the updated floors {20:460, 24:320,
   29:225, 30:215, ...} (from verify_step_moment.py's L bounds) are
   used only for the startup box initialisation. This separation is
   correct: the length checks verify the x-floors, the step-moment
   checks verify the L-floors, and the box initialisation uses the
   L-floors.

### 3.5 C++ and Python edits are consistent

Both modes apply the same semantic changes:
- `low_mass` global set per band (1.43 for Slo∈[24,30), 1.2 otherwise).
- Additional slope constraint in `integral()`/`optimize()`.
- `beta<U` early-exit branch disabled.
- Initial box L lower bound set from the floors dict.
- Price/error logic replaced for bands below S=30.
- Fallback integral check changed from `(base,0)` to `(price,err)`
  for bands in [20,30).

The C++ edit `('if(beta<U){','    if(false && beta<U){')` introduces
extra indentation (8 spaces vs. the original 4). Syntactically valid;
cosmetic only.

### 3.6 Floor values trace to verified sources

The updated floors {20:460, 24:320, 29:225, 30:215} match the L lower
bounds verified by `verify_step_moment.py` (run with the widened cap):
its output "PASS 20 23/50 165", "PASS 24 8/25 331", "PASS 29 9/40 501",
"PASS 30 43/200 625" corresponds to (U,u,v) = (20,.460,.250),
(24,.320,.185), (29,.225,.140), (30,.215,.135). The u values are the
L floors used in the box initialisation; the v values are the x floors
used in the length checks. Consistent with MOMENT_PRICE.md.

## 4. Independent rederivation of WIDER_PRICE.md mathematics

### 4.1 Identity ∫ G·f/z² = S·∫ f/z² − p — verified

With G = S−z−Y/X, f = X/X(1), Y' = −X:
(Y/z)' = (−Xz−Y)/z² = −X/z − Y/z².
∫ G·f/z² = (1/X(1))·∫[S·X/z² − X/z − Y/z²]
         = (1/X(1))·∫[S·X/z² + (Y/z)']
         = (1/X(1))·[S·∫X/z² + Y/S − Y(1)]
         = S·∫f/z² − p,
using Y(S)=0 and Y(1)=p·X(1). Correct.

### 4.2 Bang-bang maximum for ∫ f/z² — verified

Let f* = 1 on [1,1+a], c on [1+a,S], with a=(p−c(S−1))/(1−c) so that
∫f* = p. For any other feasible f, let g = f*−f. Then ∫g = 0, g≥0 on
[1,1+a], g≤0 on [1+a,S]. Since w(z)=1/z² is decreasing:
∫g·w ≥ w(1+a)·∫g = 0, so ∫f*·w ≥ ∫f·w. The bang-bang profile
maximises the integral. Correct.

Maximum value: ∫f*/z² = 1 − (1−c)/(1+a) − c/S.

### 4.3 Improved coefficient formula — verified algebraically

From BRIDGE §4, the increase in integrated high loss is
(1−c)[G(1) − ∫G·f/z²] with 1−c = Δ/A. Combined with bar_H = H−Δ:
J_bar ≤ H/A − (Δ/A)[1 + G₁ − ∫G·f/z²].

Using §4.1: 1+G₁−∫G·f/z² = 1+G₁−S·∫f/z²+p = S(1−∫f/z²) (since
1+G₁+p = S). With the §4.2 maximum:
S(1−∫f/z²) ≥ S((1−c)/(1+a) + c/S) = c + S(1−c)/(1+a).

With c=(1+p)/(S+K), 1+a = (1+p)K/(G₁+K), 1−c = (G₁+K)/(S+K):
c + S(1−c)/(1+a) = (1+p)/(S+K) + S(G₁+K)²/((S+K)K(1+p)).
Matches WIDER_PRICE.md. Correct.

### 4.4 Shifted activation bound (§The other direction) — verified

The excess density above b is bar_x(z)/z²·∫₁ᵇ 1/bar_x ≥
(b−1)·f(z)/z² (since 1/bar_x is nondecreasing). The missing integral
below b is at most (b−1)G₁. The effective coefficient becomes
[1+G₁−∫_b^S G·f/z²]/A.

For the upper bound on this coefficient:
- G(z) ≥ G₁−(z−1) (since G' = −1−P' ∈ [−1,0]). Correct.
- ∫₁^S max(0,G₁−(z−1))/z² dz = G₁−log(1+G₁) (direct integration).
- ∫₁ᵇ max(0,G₁−(z−1))/z² dz ≤ G₁(b−1) ≤ G₁·δ/A. With G₁≤11, δ≤.004,
  A≥4: ≤ .011. This .011 bounds the integral WITHOUT the c factor,
  and is correctly placed INSIDE the parentheses (it is multiplied by
  c together with the G₁−log(1+G₁) term):
  ∫_b^S G·f/z² ≥ c·[(G₁−log(1+G₁)) − .011].
- c ≥ (S−11)/(S+4.05) ≥ 13/28.05 for S≥24 (the function is increasing
  in S). Correct.
- log(12) < 2.5 is used as an upper bound; since the term is
  subtracted, this gives a conservative (larger) final result.

Final: [1+G₁−(13/28.05)(G₁−log(1+G₁)−.011)]/4 ≤ 2.03.
Numerically ≈2.0164 < 2.03. Correct.

### 4.5 Error bounds for the Δ<δ case — verified

The claim: (30/16)·.004 + 2.03(.004−Δ) + .65Δ ≤ .0145−1.7r.

The LHS is decreasing in Δ (coefficient .65−2.03 = −1.38 < 0). Using
Δ ≥ (1+1/4.05)r + d:
LHS ≤ (30/16+2.03)δ − 1.38d − 1.38(1+1/4.05)r.

Since 1.38(1+1/4.05) ≈ 1.7207 > 1.7 (assertion #3), the LHS decreases
faster in r than the RHS. It suffices to check r=0:
(30/16+2.03)δ − 1.38d < .0145, which is assertion #10 (≈0.014244 <
0.0145). The logic is sound.

### 4.6 CHORD_WITNESS cap chain — verified

The code calls `witness(900, g0/(1−g0)+.004)` with
g0 = 0.8015037351341863, and separately asserts
g/(1−g)+.004 < 2021/500 with g = 0.801504. Since g0 < g, we have
g0/(1−g0) < g/(1−g), so the witness is evaluated at a strictly
smaller odds value than the documented g/(1−g)+.004. The score is
increasing in K, so passing at the smaller value implies passing at
the larger. The documented claim is weaker than what is verified.
The chain K < g0/(1−g0)+.004 < g/(1−g)+.004 < 2021/500 = 4.042 is
valid. No objection.

## 5. Objection: the A ≥ 4 assumption is load-bearing and must be
   justified elsewhere

The shifted-activation coefficient bound uses `/4` in the denominator
and `.011 = 11·(.004/4)` for the below-b loss. Both rely on A ≥ 4
(i.e. Γ ≥ 0.8).

Sensitivity analysis:
- At A = 4.00: coefficient bound ≈ 2.0164 < 2.03. Error ≈ 0.014244
  < 0.0145. Holds.
- At A = 3.76 (from Γ ≥ 0.790, the one-parameter lower bound):
  coefficient bound ≈ 2.1452 > 2.03. Error ≈ 0.014574 > 0.0145.
  FAILS.
- The minimum A for the 2.03 bound to hold is ≈ 3.973.

If the only established lower bound on Γ at this point in the proof
is 0.790 (giving A ≥ 3.76), the 2.03 coefficient and the downstream
.0145 error bound are both invalid. The same A≥4 assumption appears
in SHORT_STARTUP.md §2 ("(1+G(1))/A ≤ 4.92" uses (1+18.67)/4), so
this is an inherited assumption, not new to WIDER_PRICE.md — but it
is critical and should be explicitly cited.

Recommendation: WIDER_PRICE.md should cite the specific prior result
that establishes A ≥ 4 (or Γ ≥ 0.8) at this step of the proof.

## 6. Minor observations (non-blocking)

1. verify_cap4042.py mutates certificate data in place during root
   reduction. Fine for a standalone script; worth noting if the
   script is ever imported rather than run directly.
2. The C++ edit for `if(beta<U){` adds 4 extra spaces of indentation
   compared to the Python equivalent. Cosmetic.
3. verify_inactive_mass.py runs its module-level check with
   K=91/20=4.55, not updated to 2021/500. The imported `bounds`
   function is K-independent so the widened checks are unaffected,
   but the module-level "PASS 22519" check uses the old constant.
   If that check is meant to be cap-sensitive, it should be updated.
4. The first exec of verify_startup_length.py (the "PASS mass 79"
   check) uses C/59 rather than the band-tightened C/(end+K). This is
   conservative (valid but weaker). Not an objection.

## 7. Summary

The two verifiers pass end-to-end under Python 3.12. The regex
replacement in verify_cap4042.py is complete and correct; the
root-reduction logic is sound (correct argument order, correct
direction, ≤1 step needed, no zero roots). All 16 rational assertions
in verify_wider_price.py independently verified. The mathematical
derivations in WIDER_PRICE.md (§4.1–4.6 above) are correct.

One objection: the A ≥ 4 assumption underlying the /4 denominator and
the .011 loss bound is load-bearing (at A=3.76 the bounds fail) and
should be explicitly justified by citation to a prior result in the
proof chain.
