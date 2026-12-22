# Independent review of GRID.md, cutoff 87001 costs

**Verdict.** No blocking error found in the three requested areas
(adverse trade changes, endpoint estimates, odds conversion), conditional
on SHORT_STARTUP §§1–2, EFFECTIVE_STARTUP §4, and the FAMILY seller
definition. I replayed `python3 -B verify_grid.py` and it printed
`PASS grid 87000`. All seven assertions correspond to explicit claims in
GRID.md and use parameter monotonicity in the correct (conservative)
direction. This is not independent certification of SHORT_STARTUP,
EFFECTIVE_STARTUP, or the upstream STARTUP/BRIDGE certificates.

## 1. Adverse trade changes: sound

### Low buyer v≤1, draws outside new trades

GRID.md retains SHORT_STARTUP §3's bound (h/2)[(1−Γ)(1−p) +
Γ(F(min(1,v+h))−p)] and improves the convexity step. The seller CDF
F(r)=(H−1)/(H−max{r,w}) is the pointwise maximum of the constant
p=(H−1)/(H−w) and the strictly convex function (H−1)/(H−r) on [0,1].
The maximum of a constant and a convex function is convex, so F lies
below its chord on [w₀,1]:

    F(r) ≤ p + (1−p)(r−w₀)/(1−w₀),  r∈[w₀,1].

Since w₀=.134 < w (FAMILY gives w>.13473), F is flat at p on [0,w₀],
so F(min(1,v+h))−p ≤ (1−p)(v+h−w₀)₊/(1−w₀) holds for all v. I verified
this chord inequality numerically at several points; it holds with
slack. The substitution into the compensated bound gives

    (1−p)/2 · [(1−Γ) + Γ(v+h−w₀)₊/(1−w₀)]
      ≤ .22 · [.2 + .801504(v+h−w₀)₊/(1−w₀)],

using (1−p)/2 ≤ .22 (from p>.56), 1−Γ < .2 (from Γ>.8015), and
Γ ≤ .801504. Each replacement enlarges the bound, so the direction is
safe. The use of .2 for 1−Γ is conservative but not explicitly
justified in the text; it follows from Γ>0.8, itself immediate from
the FAMILY bracket.

### Low buyer v≤1, new trades

New trades require w≤R<v (for R<w the original profit is still
attained; for R≥v the buyer does not gain from trade). GRID.md claims
(v−R)/(H−R)² decreases in R. The derivative numerator is 2v−H−R;
for v≤1, H>2.119, R≥0 this is at most 2−2.119 < 0, so the function is
strictly decreasing. The maximum over R∈[w₀,v) is at R=w₀, giving

    (v−R)(F(s)−F(R)) ≤ h(v−w₀)₊(H−1)/[(H−w₀)²(1−h/(H−R))].

Replacing 1−h/(H−R) by 1−h/(H−1) enlarges the bound (since R<1 implies
H−R > H−1, so h/(H−R) < h/(H−1) and the denominator shrinks). This is
the conservative direction. The coefficient is verified in assertion 4
below.

### High buyer v=H

The case split is exhaustive. If there are no new trades, the
pointwise compensated increase is at most h: on retained trades both
welfare and first best are unchanged (welfare=H, first best=H); on
joint non-trades welfare rises by at most h and first best is unchanged
(=max(C,H)=H before and after); on lost trades welfare changes from H
to C′≤1+h, a strict decrease since H>2.119, and first best is
unchanged. All three sub-cases give compensated change ≤ h.

If w≤R<1, let s be the first grid point ≥R. The rounded seller's CDF
agrees with F at every grid point and is constant between grid points,
so acceptance values are exactly {F at grid points}. EFFECTIVE_STARTUP
§4 bounds the acceptance by F(s); since the bid is ≥R and hence ≥s,
acceptance is ≥F(s). Therefore acceptance equals F(s) exactly, and the
bid is at s. The claim "no intermediate acceptance is possible" is
correct because the rounded CDF only jumps at grid points.

Draws through R still trade (bid s≥R covers all costs ≤R) and
contribute zero compensated change (welfare=H, first best=H in both
instances). On (R,s] the welfare gain per draw is H−C < H−R, and first
best is H in both instances, so the integrated compensated increase is
at most (H−R)(F(s)−F(R)). The identity (H−R)(F(s)−F(R)) = (s−R)F(s)
holds for the FAMILY seller: F(s)−F(R) = (H−1)(s−R)/[(H−s)(H−R)], and
multiplying by (H−R) gives (H−1)(s−R)/(H−s) = (s−R)F(s). I verified
this algebraically and numerically.

On remaining draws (cost >s, mass 1−F(s)): retained trades contribute
0; joint non-trades contribute at most h each (first best unchanged at
H); lost trades contribute negatively. So the integrated increase is at
most h(1−F(s)). The sum is (s−R)F(s)+h(1−F(s)) ≤ hF(s)+h(1−F(s)) = h,
using s−R≤h. Finally h < .473hH because .473·2.119 > 1 (assertion 3),
and D_H ≥ H, so h < .473hD_H. The benchmark D_v can only increase
under upward rounding, which only helps the compensated comparison.

### Reserve R≥1 for the high buyer

GRID.md does not explicitly mention R≥1, but the first case ("no new
trades") covers it: for R≥1 all costs are ≤1≤R, every draw trades in
both instances, and the compensated change is 0 ≤ h. No gap.

## 2. Endpoint estimates: all seven assertions verified

I confirmed each assertion in verify_grid.py maps to a specific claim
in GRID.md and uses extreme parameters in the conservative direction.

| # | Assertion | GRID.md claim | Max value | Bound | Margin |
|---|-----------|---------------|-----------|-------|--------|
| 1 | (H−1)/(H−w)>p | zero mass p>.56 | 0.56373 | 0.56 | 0.0037 |
| 2 | 1/(2U)+1/(6U²)+1/(12U³)>.28 | D_v>.28 | 0.28152 | 0.28 | 0.0015 |
| 3 | .473·H>1 | h<.473hH | 1.00229 | 1 | 0.0023 |
| 4 | (U−1)/(H−w)²/(1−h/(H−1))<.286 | new-trade coeff ≤.286 | 0.28450 | 0.286 | 0.0015 |
| 5 | .22(.2+g·h/(1−w))<.473·w | B(w₀)<.473w₀ | 0.04400 | 0.06338 | 0.0194 |
| 6 | .22(.2+g(1+h/(1−w)))+.286(1−w)<.473 | B(1)<.473 | 0.46801 | 0.473 | 0.0050 |
| 7 | err<.00012(1−g)(1−g−err) | odds tolerance | 4.7083e−6 | 4.7280e−6 | 2.0e−8 |

Directional check for each parameter:

- **Assertion 1**: (H−1)/(H−w) is increasing in H and in w. Minimum at
  H=2.119, w=0.134. Using the lower bounds gives the minimum, which
  must exceed 0.56. Correct direction.
- **Assertion 2**: 1/(2H)+1/(6H²)+1/(12H³) is decreasing in H. Minimum
  at H=U=2.121 (upper bound). Correct direction.
- **Assertion 4**: The coefficient (H−1)/[(H−w₀)²(1−h/(H−1))] is
  maximized by taking the numerator at its maximum (U−1=1.121) and each
  denominator factor at its minimum: (H−w₀)² ≥ (2.119−0.134)² and
  1−h/(H−1) ≥ 1−h/1.119 (both minimized at H=2.119). The script
  computes (U−1)/(H−w)²/(1−h/(H−1)) with H=2.119, U=2.121, w=0.134,
  which is a valid upper bound for the true coefficient. Correct
  direction. Note that the numerator max and denominator min occur at
  different H values, but taking max numerator over min denominator
  still gives a valid (conservative) upper bound.
- **Assertion 5**: Larger h enlarges the LHS; the script uses
  h=0.866/87000, an upper bound on the actual width (1−w)/87000 since
  w>0.134. Conservative direction.
- **Assertion 6**: Same h direction as assertion 5. Conservative.
- **Assertion 7**: err=r·h; larger h enlarges err (LHS) and shrinks
  (1−g−err) (RHS). Using the upper-bound h is conservative.

### The affine endpoint argument

GRID.md claims the combined bound B(v) = .22[.2+.801504(v+h−w₀)₊/
(1−w₀)] + .286(v−w₀)₊ is affine on [w₀,1] and below .473v at both
endpoints, hence below .473v throughout. I computed the slope of B on
[w₀,1] as ≈0.4896, which exceeds 0.473. This is not a problem: the
difference B(v)−.473v is affine (hence monotone) and negative at both
endpoints (assertions 5 and 6), so it is negative on the whole
interval. The endpoint check is sufficient despite B having a steeper
slope. For v≤w₀, B(v) ≤ B(w₀) < .473w₀ < .473·.28 < .473D_v, using
D_v>.28 (assertion 2). For v∈[w₀,1], B(v) ≤ .473v ≤ .473D_v since
D_v ≥ v.

### Comparison with SHORT_STARTUP §3

SHORT_STARTUP uses n=112000, h<0.866/112000, coefficient 0.59, and
new-trade bound .251hv with convexity bound (1−p)(v+h). GRID.md uses
n=87000 (larger h by factor ≈1.287), coefficient 0.473, new-trade
bound .286h(v−w₀)₊, and convexity bound (1−p)(v+h−w₀)₊/(1−w₀). The
larger .286 coefficient (vs .251) is offset by multiplying (v−w₀)₊
instead of v, and the improved convexity bound is dramatically tighter
for v near w₀. The net effect allows the smaller 0.473 coefficient
despite the larger grid width. The trade-off is mathematically
coherent.

## 3. Odds conversion: sound

GRID.md claims γ_{87001} ≤ Γ+.473h and then converts to odds. With
e=.473h and g=.801504≥Γ:

    K−A = γ_{87001}/(1−γ_{87001}) − Γ/(1−Γ)
        ≤ (Γ+e)/(1−Γ−e) − Γ/(1−Γ)
        = e/[(1−Γ)(1−Γ−e)]
        ≤ e/[(1−g)(1−g−e)].

The first inequality uses that x↦x/(1−x) is increasing; the second uses
Γ≤g. Assertion 7 verifies e < .00012(1−g)(1−g−e), which is exactly
e/[(1−g)(1−g−e)] < .00012 = δ. The margin is thin (≈2.0e−8, about
0.4% of the RHS) but positive and verified with exact fractions.

The integration step ("by the same coupling as SHORT_STARTUP") is:
per-buyer compensated change ≤ .473hD_v; integrating over the buyer
gives total ≤ .473h·E[D_V] = .473h·D_old. Then
sup_R W_new(R) ≤ ΓD_new + .473hD_old ≤ (Γ+.473h)D_new since
D_new ≥ D_old. The ratio for the rounded pair is at most Γ+.473h, and
γ_{87001} ≤ Γ+.473h follows because γ_k is the infimum over all pairs
with ≤k costs. For k≥87001, monotonicity of γ_k gives the same bound.
The odds tolerance then extends to all larger support budgets.

## 4. Minor observations (non-blocking)

1. **Reproduction scope.** GRID.md says "The startup integral checks
   and length test are unchanged." verify_short_startup.py bundles
   those integral/length checks together with scalar assertions
   hardcoded for n=112000 (mesh=F(866,1000*112000), coefficient 0.59).
   Running verify_short_startup.py would re-check the wrong scalars
   alongside the correct integral checks. The intended reproduction is
   presumably: run verify_grid.py for the new scalars, and separately
   run the integral/length portions of verify_short_startup.py. The
   text could state this more precisely.

2. **The .2 constant.** GRID.md uses .2 as an upper bound for 1−Γ
   (true value ≈0.198496) without comment. It is conservative and
   correct, but a one-line justification (Γ>0.8 from the FAMILY
   bracket) would help readability.

3. **"Actual width h" vs verification h.** GRID.md says "use n=87000
   cells with actual width h," but verify_grid.py uses
   h=(1−0.134)/87000, an upper bound on the actual width (1−w)/87000.
   All seven assertions are monotone in h in the conservative
   direction, so this is sound, but the text could note that the
   verification uses the worst-case width.

4. **Thin margin in assertion 7.** The odds-conversion margin is
   ≈2.0e−8 out of ≈4.73e−6 (about 0.4%). This is exact arithmetic and
   passes, but there is little room for any future perturbation of the
   constants.
