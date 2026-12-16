# Simultaneous very-low and high hazard exclusion

Under the existing seven-cost strict-failure hypotheses in MASS, with six ordered active hazards and all baseline scalar/range gates, there cannot simultaneously be a hazard \(a_r\le z=1/64\) and another \(a_j\ge Z=15/64\). The roles of the indices do not affect the proof. In particular for cell 0 one may restrict to every \(a_j<15/64\) on its low-first subregion \(a_1\le1/64\). This is an exact **true canonical score exclusion**, not a claim of unconditional forced-deficit sign on the discarded wedge.

## 1. Sharp aggregate product under two endpoint constraints

Given \(A=\sum a_i\in[3/8,3/4]\), write \(u=a_r\le z\), \(v=a_j\ge Z\). By AM–GM on the four other coordinates,
\[
 q=\prod_i(1-a_i)\le (1-u)(1-v)\left(1-\frac{A-u-v}{4}\right)^4.
\]
For fixed feasible \(u\), the right side is nonincreasing in \(v\) when \(v\ge(A-u)/5\). This condition holds since \(v\ge15/64> (3/4)/5\); replacing \(v\) by \(Z\) thus increases the upper bound, and is feasible for the product bound since \(A-u\ge3/8-1/64>Z\). For fixed \(v=Z\), its stationary point as a function of \(u\) is \((A-Z)/5\); the expression increases up to that point. It follows that when a whole aggregate box has lower endpoint \(A_-\ge Z+5z\), use
\[
 q\le (1-z)(1-Z)\left(1-\frac{A_--Z-z}{4}\right)^4 .
\]
Otherwise use the weaker one-large-coordinate bound \((1-Z)(1-(A_--Z)/5)^5\), obtained independently by AM–GM on all other coordinates and the same monotonicity in the large one. These give the single lower reciprocal \(L_Q\le1/q\) required by the existing MASS interpolation in every box; no limit or unverified numerical branch is used.

## 2. Two contributions to the weighted gain variance

Use MASS notation \(t_i=1-Y_i\), \(t=\sum a_i t_i/A\), \(W_i=a_i(1-t_i)\), \(S=\sum W_i=A(1-t)\), and any boxwise lower \(r_*\le d/k\) on actual first switch. The low hazard satisfies \(W_r\le z(1-r_*)\) by activation and \(t_i\ge r_*\). The high hazard satisfies \(W_j\ge Z-A t+(A-Z)r_*\), because \(a_j t_j\le A t-(A-a_j)r_*\), and the resulting bound increases in \(a_j\). Distinct indices therefore give
\[
 \sum_i (W_i-S/6)^2
 \ge (S/6-z(1-r_*))_+^2+
       (Z-A t+(A-Z)r_*-S/6)_+^2 .
\]
Consequently the mean-expenditure abscissa used in MASS is bounded by
\[
 m_{\rm abs}=\frac{S^2-\sum_iW_i^2}{2S}
 \le \frac{5S}{12}
 -\frac{(S/6-z(1-r_*))_+^2+(Z-A t+(A-Z)r_*-S/6)_+^2}{2S}.
\]
Use the upper \(S\) in the divisor and conservative lower each positive gap over the rectangle. All other true-score interpolation inequalities are precisely MASS; no independent assumptions on profit-order ratios added.

## 3. Exact replay and integration scope

Run the standalone derivative of the audited MASS checker, named verify_two_extreme_mass.py, with Python 3.10+ standard library, assertions enabled. It covers the entire closed scalar rectangle \([3/8,3/4]\times[0,9/32]\) using outward dyadic arithmetic, in the scale \(2^{-36}\). Exact output, successful exit:

    12270 24539 18
    PASS: a1<=1/64 AND another hazard>=15/64 excluded

First number is leaves, second total visited nodes, third maximum depth. At the target \(k=462573/100000\) every accepted leaf uses a strict-violation contradiction as in MASS. Existing 6D matrix and 7D matched proofs need no change to their already-completed closed domains; any **new** partition may omit this wedge only for the canonical strict-failure target and only after audit. At the split \(a_1=1/64\), both valid child domains can close jointly without gap. A compressed certificate that globally reports the pure forced-deficit inequality would not be justified by this prune.

## Final directed-rounding adjustment

When multiplying the upper-rounded K+1 by an upper intercept, clamp the intercept above by zero if it is negative (`max(0,F1)` and `max(0,mix)`). This sacrifices only harmless slack and makes both products unconditionally upper bounds. The finalized script text with one terminal LF has SHA-256 `30751a418473e5e06515d4cc64ae8560e3538d51557fa41dcc1df0962250f4eb`. Exact replay exit 0 at 12,270 leaves, 24,539 calls, depth 18 (2026-12-16 17:56 UTC). Existing long-run checker binaries were not modified.

## Calibrated strengthened thresholds

The exact same arithmetic gate with a loop over four rational threshold pairs yields the following. At low threshold (1/36) the endpoint is rounded *up* to the next dyadic tick, so the stated true domain is contained in the computed one. Every high threshold is exact dyadic. The formulas of §1 only need (Z>(3/4)/5), (3/8-z>Z) and (0<z<Z<1/4), all satisfied here. These hypotheses also make the maximum (Z+5z) test in the branch valid as written.

|Low hazard at most|Some high hazard at least|Certified leaves|Visited nodes|Depth|
|---:|---:|---:|---:|---:|
|1/64|15/64|12,270|24,539|18|
|1/36|15/64|158,999|317,997|26|
|1/32|121/512|40,698|81,395|22|
|10/256|123/512|15,655|31,309|19|

Run the standalone `python3 -B verify_two_extreme_mass_multiple.py` (source checkpoint alongside this note). SHA-256 with one terminal LF `80ac398301aab064f0364275850ff687ee7edb3c9f7dc31fda36dc7d4557cdbc`; exit 0 repeated at 2026-12-16 17:59 UTC. Geometry applications must preserve the distinction between true violation and the stronger unconditional forced score.

## Applying the caps to producer octants

The optional `verify_first_hazard_octants_capped.cpp` (checkpoint prefix ``) is the independently audited original 36-bit octant checker with only a main-selector restriction and a `CAPPED OUTER` output label. Build via `g++ -std=c++20 -O3 verify_first_hazard_octants_capped.cpp -o outer-capped`; do not define NDEBUG. Source SHA-256 with one terminal LF `f2d558fc7d2bcf3fdac815ce7cb0c87102016f941d18a4cee29ed5a11c7ccdcb`. Selector `0 0 j` uses the identical original first-hazard closed octant ([L+\lfloor (H-L)j/8\rfloor,L+\lfloor(H-L)(j+1)/8\rfloor]/B), with (B=2^{36},L=\lfloor B/125\rfloor,H=B/32). For octants 0–5, that entire first-hazard interval lies at or below (\lfloor B/36\rfloor/B), so each other coordinate is searched through 15/64 instead of 1/4. Octants 6–7 use 121/512, as does the non-octant selector `0 0`; upper selector `0 1` uses 123/512. The relevant Python threshold lemma excludes every omitted strict canonical violation, regardless of which other index exceeds its cap. Thus a capped exact exit 0 with zero contact deferrals contributes the same true-violation coverage for that octant as the original full-bound exit 0. Closed endpoints are unchanged, so mixing capped and uncapped logs within the 36-bit octant decomposition creates no gap. Do not mix 36-bit and 40-bit octant selectors arbitrarily; their arithmetic endpoints differ.

Sibling checked all four exact Python outputs and the C++ selector against original source on 2026-12-16 17:59–18:00 UTC. Capped octant 0 launched at 18:00 UTC, no accept claimed yet. Use accepted octant/cell table in OUTER-AFFINE rather than treating starts as results.

Optional 40-bit 6D counterpart: `six_bregman_modular_subtrees_capped.cpp` with a single terminal LF SHA-256 `2a89e214ac872828676ec281349174fca1182d3290fa780be36caf2d006160ba`. Select `0 d...` as with the uncapped exact 6D partition. The program first constructs the original dyadic prefix box and only then intersects it with three adjacent closed (a_1) strips at endpoints (\lfloor B/125\rfloor,\lfloor B/36\rfloor,B/32,10B/256) in units of (B=2^{40}). The other upper hazards become (min(mathrm{old upper},15/64)), (121/512), (123/512) respectively (all exact dyadic). Each geometrically nonempty strip intersection must independently pass the original gate; overlap at shared faces is safe. The exact Python threshold conditions apply: floor(B/36)/B is below 1/36, and the other two edges are exact rationals. Every true strict failure in the original prefix remains contained. The root box and all untouched prefix comparisons use the old 40-bit boundaries, so prefix pieces may independently mix capped and uncapped variants; mixing those pieces directly with 36-bit octant cells still requires a separate geometric proof. Source audit independently passed at 18:09 UTC; compiled, no proof run launched on this optional variant yet.
