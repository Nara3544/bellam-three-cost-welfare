# Independent review of DUAL_GAP.md and verify_mean_gap.py

**Verdict.** No mathematical error found in the harmonic dual gap
compensation, the sharper triangle integral, or the final bound
aj*/(a−j*). All inequalities re-derived independently and confirmed
numerically. The fixed-point rounding directions in verify_mean_gap.py
are conservative throughout. Five documentation objections are recorded
(§5); the most substantive is O1 (Section 1 describes an approach that
verify_mean_gap.py never executes — the script either uses Section 2
or falls back to OVERLAP's original λ, skipping Section 1 entirely).
Per instruction I did not run the full replay; the nine band counts
and chord excess in the Trial parameters section are unverified by me.

## Scope and method

Reviewed: DUAL_GAP.md and verify_mean_gap.py against OVERLAP.md,
HARMONIC.md, SECOND_LAYER.md (frozen equation), INACTIVE_MASS.md, and
the original verify_dual_gap.py for comparison. All algebra re-derived
symbolically; all scalar constants re-computed numerically (exact
Fraction arithmetic where possible). The fixed-point helper semantics
(mu=mul-up, md=mul-down, du=div-up, dd=div-down) inferred from usage
patterns across the codebase and confirmed consistent with every
observed call site.

## 1. Harmonic dual gap compensation (DUAL_GAP.md §1) — verified

1. **V_i bound.** The claim l_i+r_i ≤ min(1−Z/D+u'_i, 1−z/D+(u'_i+e)/λ)
   follows from OVERLAP's two HARMONIC bounds. The second candidate
   uses λz'_h ≤ w'_h+e_h (verified: equality when α_h<λ, strict when
   α_h≥λ), summed to Σ_{h<i} z'_h ≤ (u'_i+e)/λ. Both candidates ≥
   v=1−z/D since Z≤z and u'_i+e≥0. ✓
2. **Triangle height and extent.** The improvement at prefix u is
   ≥ (f−e/λ)−cu where c=(1−λ)/λ. Height at zero: (f−e/λ)₊. The
   triangle ends at u=(f−e/λ)/c ≤ Z/D, which reduces to λz ≤ Z+eD —
   verified by summing the per-rank λz'_i ≤ w'_i+e_i. ✓
3. **Triangle area bound.** h² ≥ f²−2fe/λ (tangent of x² at f,
   confirmed numerically on 3 instances). Hence
   λh²/[2(1−λ)] ≥ λf²/[2(1−λ)] − fe/(1−λ). The left rectangle sum
   of a decreasing function overestimates the integral. ✓
4. **Gap inequality.** (1/l+t²/r)/(1+t)² − 1/V =
   (1/(1+t)−l/V)²/[l(1−l/V)] when r=V−l. Verified symbolically (the
   numerator of LHS−RHS simplifies to (V−l(1+t))²−(V−l(1+t))²=0) and
   numerically on 4 instances (max diff 8.9e-16). Since r_i ≤ V_i−l_i
   and t²/r is decreasing in r, replacing r by V−l gives a lower
   bound, so the ≥ holds. ✓
5. **Gap lower bound.** With 1/(1+t) ≥ 1/4 (from 4j*≤3a) and l≤d,
   V≥v: gap ≥ (1/4−d/v)₊²/d. The denominator l(1−l/V) ≤ d·1 = d. ✓
6. **Bin test pays for fe/(1−λ).** For ranks in bin [g,h]: gap
   contribution ≥ g·Σz'_i·(1/4−d/v)₊²/d and e_contribution ≤
   Σz'_i·(λ−g)₊. The bin inequality (1/4−d/v)₊²/d ≥
   [f/(1−λ)](λ−g)₊/g multiplied by g·Σz'_i gives gap ≥
   [f/(1−λ)]·e_bin. Summing over bins: total gap ≥ fe/(1−λ). ✓
7. **Final bound.** Σw'_i/l_i ≥ (1+t)²j* − t²a = aj*/(a−j*) when
   t=j*/(a−j*). Verified symbolically and numerically on 3 instances
   (max diff 4.4e-16). ✓
8. **Frozen recursion step.** Bα_i ≥ K(1−1/(S·l_i)) follows from the
   frozen equation L_v·n_v = K(L_v−y)+Σg_j·n_child ≥ K(L_v−y), giving
   n_v ≥ K(1−y/L_v). With y=D/S (since D=Sy) and L_v=l_i·D: y/L_v =
   1/(S·l_i). Then α_i≤h implies l_i ≤ 1/[S(1−hB/K)] ≤
   1/[S(1−hB/4.037)] since K>4.037 (asserted in code via
   g₀/(1−g₀)>4.037, confirmed: 4.03788…>4.037). The larger
   denominator makes d larger, which is conservative for an upper
   bound on l_i. ✓ (See O4 for a documentation gap here.)

## 2. Sharper triangle integral (DUAL_GAP.md §2) — verified

1. **Extra reciprocal form.** Bound 2 at prefix u is (b+u)−T(u)
   where T(u)=(h−cu)₊, h=(f−e/λ)₊, b=1−Z/D. The improvement
   1/(b+u)−1/((b+u)−T(u)) = T(u)/[(b+u)(b+u−T(u))]. ✓
2. **Monotonicity.** T decreasing, denominator increasing, so the
   expression is decreasing — left rectangle sum valid. ✓
3. **Triangular density means.** Under density ∝ T on [0,h/c]:
   E[u]=h/(3c), E[T]=2h/3. Verified by direct integration. ✓
4. **AM-GM + Jensen bound.** (b+u)(b+u−T) ≤ [b+u−T/2]² by AM-GM;
   1/x² convex so E[1/(b+u−T/2)²] ≥ 1/E[b+u−T/2]² =
   [b+h/(3c)−h/3]^(−2). ✓
5. **Numerical constant.** h/(3c)−h/3 = h·(λ/(3(1−λ))−1/3) =
   h·(11/27−9/27) = 2h/27 (verified: factor = 0.074074…= 2/27).
   With b≤.78, h≤.16: denominator ≤ .78+.32/27 = 0.79185…,
   bound ≥ 1/0.79185² = 1.5948… > 1.55. ✓
6. **Threshold change.** 18j*≤13a ⇔ j*/a≤13/18 ⇔ 1/(1+t) =
   1−j*/a ≥ 5/18. ✓ (Confirmed: 1−13/18 = 5/18.)

## 3. Exact integer rounding in verify_mean_gap.py — verified conservative

Helper semantics: mu=mul-round-up, md=mul-round-down, du=div-round-up,
dd=div-round-down. All values are fixed-point integers with U=10⁹.

1. **trial computation** (boost block):
   `md(dd(550000000,450000000), md(md(frac,frac),1550000000))//2`
   — dd rounds λ/(1−λ)=11/9 down; md(frac,frac) rounds f² down;
   md(·,1550000000) rounds 1.55·f² down; outer md rounds the product
   down; //2 rounds down. Five separate downward roundings, each
   conservative for a lower bound on j*. ✓ (See O2.)
2. **diff computation**: `max(0, 5*U//18 − du(length,vlow))` — du
   rounds d/v UP, making the subtraction yield a LOWER bound on
   (5/18−d/v)₊. Conservative for the LHS of the bin test. ✓
3. **Bin test LHS**: `dd(md(diff,diff),length)` — md rounds diff²
   down, dd rounds diff²/d down. LHS under-estimated. ✓
4. **Bin test RHS**: `mu(du(mu(frac,1550000000),450000000),
   du(max(0,550000000−low),low))` — mu rounds 1.55·f up, du rounds
   /0.45 up, du rounds (λ−g)/g up, mu rounds the product up. RHS
   over-estimated. ✓
5. **Test direction**: LHS < RHS → reject. Under-estimated LHS and
   over-estimated RHS make rejection more likely — conservative. ✓
6. **j increment**: `md(dd(lam,U−lam), md(md(frac,frac), factor))//2`
   where factor=1550000000 if lam==550000000 else U. All roundings
   down. The conditional factor correctly applies 1.55 only when the
   boost succeeded. ✓
7. **length (d) computation**: `du(U, md(s, U−du(mu(high,B),
   4037000000)))` — du(mu(high,B),4037000000) rounds hB/4.037 up,
   making U−(·) smaller, md(s,·) rounds down, outer du rounds
   1/(s·(1−hB/4.037)) up. Net effect: length is an upper bound on d.
   Correct direction for use as upper d in the bin test. ✓
8. **C++ /2 vs Python //2**: both floor for nonnegative operands.
   Equivalent. ✓

## 4. Application constants — verified consistent

| Doc constant | Code value | Status |
|---|---|---|
| λ=.55 | 550000000 | ✓ |
| 1−λ=.45 | 450000000 | ✓ |
| 1.55 factor | 1550000000 | ✓ |
| K≥4.037 | 4037000000 | ✓ (asserted via g₀/(1−g₀)>4.037) |
| 4j*≤3a (§1) | 4*trial<=3*budget | ✓ (original script only) |
| 18j*≤13a (§2) | 18*trial<=13*budget | ✓ |
| 1/4 (§1) | U//4 | ✓ (original script only) |
| 5/18 (§2) | 5*U//18 | ✓ |
| bins .25/.40/.55 (§1) | 250000000,400000000,550000000 | ✓ (original script only) |
| bins .25/.35/.45/.50/.55 (§2) | 250000000,350000000,450000000,500000000,550000000 | ✓ |
| b≤.78 | rat>=220000000 | ✓ (rat=(1+4.037/S)/B ≈ Z/D) |
| f≤.16 | frac<=160000000 | ✓ |
| λ≥.10 | lam>=100000000 | ✓ |
| S≥24 | s>=24*U | ✓ |
| m_chord=213, κ=4.055, n=226 | 4050→4055 patch, 48*328→48*226 | ✓ |

The mapping frac = dd(unused,S) with unused = max(0, md(p,k)−L−
du(S+B−U,B)) matches OVERLAP's m/D = [J−(S+K)/B]/S (since
du(S+B−U,B) = (S+B−1)/B = (S+K)/B when B=1+K). ✓

## 5. Objections

**O1. Section 1 describes an approach verify_mean_gap.py never
executes.** DUAL_GAP.md §1 presents the λ=.55 compensation without
the 1.55 factor (4j*≤3a, 1/4 threshold, bins at .25/.40/.55) as the
main result. But verify_mean_gap.py's boost block requires
`rat>=220000000 and frac<=160000000` — when these fail, the script
falls back to OVERLAP's original λ (with factor U=1.0), not to
Section 1's λ=.55 without 1.55. There is no code path that sets
lam=550000000 with factor=U. Section 1's configuration is implemented
only in the original verify_dual_gap.py, which DUAL_GAP.md never
instructs the reader to run. The doc should either (a) present §1 as
"the approach taken by verify_dual_gap.py" and §2 as "the improvement
in verify_mean_gap.py", or (b) remove §1's specific constants and
present only the general framework. As written, a reader implementing
§1 would produce a different script from the one the doc says to run.

**O2. "Downward rounded addition" understates the rounding.** DUAL_GAP.md
says "Put j*=j+λf²/[2(1−λ)], using a downward rounded addition."
The code performs five separate downward roundings: dd for λ/(1−λ),
md for f², md for the 1.55 factor, md for the product, and //2 for
the division. Each is individually conservative, but the doc's
singular "addition" misrepresents the computation. A reader checking
the code against the doc cannot match the rounding structure.

**O3. Code-to-doc variable mapping undocumented.** The boost condition
uses `rat>=220000000` and `frac<=160000000`, and the bin test uses
`vlow` and `length`. DUAL_GAP.md states the mathematical conditions
(1−Z/D≤.78, f≤.16, upper d, lower v) but never maps them to the code
identifiers. A reader cannot verify that rat≈Z/D, frac=f, vlow≤v, or
length≥d without reverse-engineering the fixed-point arithmetic.

**O4. Frozen recursion step skips a justification.** The claim
"the frozen recursion implies Bα_i≥K(1−1/(S l_i))" does not explain
where the "1" in 1/(S·l_i) comes from. The derivation requires y=D/S
(from D=Sy) so that y/L_v = y/(l_i·D) = 1/(S·l_i). This is correct
but nontrivial; the doc should state the y=D/S identification
explicitly, as SECOND_LAYER.md does for its frozen equation usage.

**O5. "OVERLAP score floor (at least .10 here)" is not in OVERLAP.md.**
DUAL_GAP.md says the bins start "at the OVERLAP score floor (at least
.10 here)". OVERLAP.md defines λ=(4.037/B)L/(1+L) but never asserts
λ≥.10. The .10 bound appears only as a boost precondition
(`lam>=100000000`) in the code. If L is small enough that λ<.10, the
boost is skipped and the bins are never tested — but the doc reads as
if .10 were a proven floor rather than a checked precondition.

## Dependencies accepted as cited (not re-derived here)

OVERLAP's two HARMONIC bounds on L_i+Y_i; the left-rectangle-sum
principle for decreasing functions; the HARMONIC equation (1) form
aj*/(a−j*); the frozen equation itself (SECOND_LAYER.md); K>4.037
via the g₀ assert; the identification rat≈Z/D and frac=m/D; the
projected error rows and chord parameters in the Trial parameters
section; the nine band box counts and chord excess 25967453
trillionths (not re-run per instruction).

## Reproduction

- All algebra in §1–§2 re-derived symbolically and confirmed
  numerically (gap equality to 8.9e-16, final bound to 4.4e-16,
  tangent bound on 3 instances, λz≤Z+eD on 3 instances).
- Sharper integral constant: 1/0.79185² = 1.5948… > 1.55 confirmed.
- 2/27 factor: λ/(3(1−λ))−1/3 = 11/27−9/27 = 2/27 confirmed exactly.
- K bound: g₀/(1−g₀) = 4.03788… > 4.037 confirmed.
- Not re-run (per instruction): verify_mean_gap.py C++ and --python
  replays; the nine band counts 5363 9077 236983 116519 94997 49669
  13073 15999 19359 and chord excess 25967453 remain unverified.
