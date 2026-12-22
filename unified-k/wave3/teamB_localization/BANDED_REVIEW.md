# Independent review of BUYER_GRID.md, verify_buyer_grid.py, BANDED_STARTUP.md, verify_bands.py

**Verdict.** No blocking error found in the six requested areas (trade
threshold, low compensation, grid, band constants, paired error choices,
C++ wrapper replay), conditional on SHORT_STARTUP, EFFECTIVE_STARTUP and
continuous/global {FAMILY, BRIDGE, STARTUP, PROJECTED} exactly as those
notes state them. I replayed `python3 -B verify_buyer_grid.py`,
`python3 -B verify_bands.py` (C++ path) and
`python3 -B verify_bands.py --python`; all exit 0, and the two integral
implementations agree exactly per band (boxes, cells, depths). This is
not independent certification of the upstream notes. All algebra below
was checked by hand against continuous/global/README.md's mechanism
(buyer bids p≥R maximizing (V−p)F(p), least-acceptance ties, opt-out at
zero profit; **welfare is V on trade and C otherwise**; first best is
E max(C,V)).

## 1. Framework and trade threshold (BUYER_GRID)

- Rounded CDF equals F at grid points and is constant between them, so
  for R inside cell (l,r) an open buyer's acceptance is exactly F(l) or
  F(r): bids in [R,r) give F(l) (best at R), bid r gives F(r), and later
  grid points are dominated because (v−π)F(π) = (v−π)(H−1)/(H−π) is
  strictly decreasing in π on [w,1] for v≤H (and (v−π)p decreasing on
  [0,w]). Verified.
- F(r) is chosen iff (v−r)F(r) > (v−R)F(l) ⟺ α=(r−R)/(r−l) <
  (v−r)/(H−r); algebra verified (uses F(r)/F(l) = (H−l)/(H−r)). Equality
  choosing the smaller acceptance matches the README's adverse tie rule.
  No new trades outside cell interiors (at grid points the adverse tie
  keeps acceptance F(R); below w the flat CDF gives identical
  acceptance) — verified, including the high buyer's exact tie
  (H−r)F(r) = H−1 = (H−l)F(l) at R=l.
- Low buyer gaining new trades ⇒ v>r and α < (1−r)/(H−r) < 1/2 since
  H>2. Verified.
- Combined new-trade increase ≤ [F(r)−F(R)]ψ(R); the identity
  [F(r)−F(R)]ψ(R) = (r−R)F(r)Z(t,h) = α d_r F(r) Z(t,h) verified
  algebraically (F(r)−F(R) = (H−1)(r−R)/((H−r)(H−R)); ψ(R) = (H−R)Z from
  FAMILY §1). The step ≤ d_r F(r) holds via αZ<1 (α<1/2 and Z<s<2; the
  checker asserts S<2) or, when only the high buyer gains, via
  ψ_high=H−R giving (r−R)F(r) ≤ d_r F(r). Verified.
- High buyer trades through r whenever any new trade occurs:
  (H−r)F(r)−(H−R)F(l) = [(v−r)F(r)−(v−R)F(l)] + (H−v)(F(r)−F(l)) > 0.
  Verified (in fact always at cell interiors, since (H−r)F(r)=H−1 >
  (H−R)F(l) for R>l).

## 2. Grid constants (BUYER_GRID)

- Endpoints equally spaced in √(H−r) with spacing
  a=(√(H−w)−√(H−1))/n; the cell ending at r has width
  d_r = 2a√(H−r)+a² (from r−r' = a(2√(H−r)+a)). Verified.
- d_r ≤ T/√F(r) with T=2a√(H−1)+a², since
  T/√F(r) = 2a√(H−r)+a²√((H−r)/(H−1)) ≥ d_r for r≤1. Verified; hence
  d_r F(r) ≤ T√F(r) and "together with d_r F(r) the bound is T".
- Max width m ≤ 2a√(H−w)+a². The checker's a, T, width are upper bounds
  (isqrt brackets rounded down plus eps=1e−10 on the upper root only) —
  conservative direction verified.
- High draws outside new trades: only costs above r can increase welfare
  (welfare is C on joint non-trades and rises by the rounding increment;
  costs ≤ r give change ≤ 0; new trades on (R,r] are counted separately).
  Verified against the README welfare definition.
- Full cell contributes ≤ (d/2)·mass by Chebyshev (density
  (H−1)/(H−r)² increasing, distance to upper endpoint decreasing);
  summing with d_cell ≤ T/√F(upper) gives ≤ (T/2)∫_r^1 dF/√F =
  T(1−√F(r)); without new trades, all cells give T(1−√p). Verified.

## 3. Low compensation (BUYER_GRID)

- Per remaining draw: ΔW ≤ δ (rounding increment; lost trades change
  welfare v→C′ with C′−v ≤ C′−C since old trades have C≤v) and
  ΔD ≥ δ·1[C≥v] (first best E max(C,v) rises by exactly δ when C≥v under
  upward rounding), so compensated change ≤ δ(1−Γ)+Γδ·1[C<v]. Verified.
- The bound is nonnegative, so extending partial cells to full cells is
  safe; cells meeting C<v have upper endpoints ≤ min(1,v+m); summing as
  in §2 gives ≤ T[(1−Γ)(1−√p)+Γ(√F(min(1,v+m))−√p)]. Verified.
- √F is convex on [w,1] (second derivative (3/4)√(H−1)(H−r)^{−5/2} > 0),
  so the chord bounds √F(x)−√p ≤ (1−√p)(x−w)/(1−w). Integrating over low
  buyers gives ≤ (1−√p)(φ(w)+m(W−1))/(1−w). The edge case v∈(w−m,w) is
  handled correctly: no grid cell meets C<v there (cells lie on [w,1]),
  so those buyers contribute 0 to the true count. Verified.
- φ(w) = (H−w)(s−bW−1) verified from FAMILY §1 (ψ(w)/(H−w) = Z(b,h) =
  s−bW, φ = ψ−(H−w)).
- Total ≤ T[1+(1−√p)((1−Γ)(W−1)+Γ(φ(w)+m(W−1))/(1−w))]; assembly
  verified (new trades all buyers + high remaining ≤ T; low remaining
  per buyer as above).
- D = (H+(W−1)(H−(H−1)s))/Γ is first best in original money per unit
  high mass: the numerator equals N_orig = H+(W−1)m_orig with seller
  mean m_orig = H−(H−1)s (verified by direct integration of 1−F), and
  N_orig/Γ = N+U = first best at the FAMILY optimum. Dividing by D is
  valid since first best cannot fall under upward rounding. Verified.

## 4. verify_buyer_grid.py direction audit

- log(1/p) enclosed by twice atanh: lower loglo(1/P) (odd-truncated
  series < log), upper loglo(1/p)+2r¹⁷/(17(1−r²)) (geometric tail bound).
  Verified.
- W enclosure: e^{−k} by expminus(L,9) (odd degree ⇒ lower) /
  expminus(l,10) (even ⇒ upper); ∫e^{−x}/(b+x)dx by 1024 rectangles —
  lower via right endpoints scaled by L with expminus(·,9) and denominator
  B+x (upper), upper via left endpoints scaled by l with expminus(·,10),
  denominator b+y (lower), plus 1e−10 truncation compensation. All
  directions conservative. Output "W bounds 3647 3661 in thousandths"
  matches the doc's 3.647<W<3.661.
- D is a lower bound (H, W lower; (U−1)S upper; g upper). The `low`
  bracket upper-bounds the doc's bracket term by term: 1−root(p) ≥ 1−√p;
  1/5 ≥ 1−Γ (FAMILY lower bracket gives 1−Γ < 0.1984963 < 0.2); V−1 ≥
  W−1; g ≥ Γ; phi ≥ φ(w); width ≥ m; 1/(1−v) ≥ 1/(1−w). Verified.
- Final assert err < δ(1−g)(1−g−err) is exactly e/((1−g)(1−g−e)) < δ
  with e ≤ err and Γ < g — correct monotone direction. Measured with
  exact rationals: N=58000, δ=.00012: err=4.692074e−6 vs rhs
  4.727968e−6 (margin 3.6e−8, 0.76% of rhs); N=11600, δ=.0006, scale
  1+1/10000: err=2.346326e−5 vs rhs 2.363760e−5 (margin 1.7e−7, 0.74%).
  Thin but positive.
- Thresholds: 58000 cells + kept zero atom = 58001 support points;
  with δ<.00012 and k≥8, SHORT_STARTUP §§1–2 give full activation, and
  γ_k monotone in k extends it to all k≥58001. BANDED_STARTUP: 11600+1 =
  11601 with δ<.0006. Both consistent with the titles.

## 5. BANDED_STARTUP band constants and length floors

- The (U, 1000u) table {20:250, 24:185, 29:140, 30:135, 32:120, 36:105,
  42:87, 48:75, 54:67} matches the `floors` dict exactly; the nine upper
  endpoints match the nine STARTUP/BRIDGE/PROJECTED bands.
- Wrapper edits audited against the sources (each old string occurs
  exactly once; `edit` asserts this): 'C/59'→'C/(end+K)' implements
  Qh ≥ C/(U+501/124) (K=501/124 inside verify_startup_length.py);
  'F(16500,284089)'→'x/(1+x)**2' implements the target
  x/(1+x)² > u/(1+u)² (16500/284089 = 0.066/1.066² exactly); the length
  floor is inserted as l = u·U in both wrappers (Python
  repr(floors)[hi]*U//1000; C++ nested ternary on u.Shi terminating in
  67 — equivalent). The floor L≥u is the same L=d−1 as BRIDGE §5
  (EFFECTIVE_STARTUP §1: L=d−1 ≥ (c−h)/h). Verified.
- u=.135 is valid for all S≤30 (minimum over the U≤30 bands); p<24 for
  S≤30 via BRIDGE §5 S=1+p(1+k') and §6 k'>1/4.05:
  p < 29/(1+1/4.05) = 23.26 (asserted). G(1)=pk ≤ √(2p·4.05) < 14 via
  BRIDGE (10) (pk²/2 ≤ p(e^k−1−k) ≤ A₊) (asserted 2·24·4.05 < 14²).
  d₀ = .135²/(2(24+.135)) = 3.775e−4 < δ=.0006 (asserted).
  Δ ≥ ∫₀^u s/(p+s)ds ≥ u²/(2(24+u)) verified (1−e^{−s/p} ≥ s/(p+s);
  hole extends past 1+u since L>u; x̄(1)≥1; original slope dominates).
- Base error .0024 for S≤30: Δ≥δ case (30/16+1)δ ≤ 0.001725 (asserted;
  EFFECTIVE_STARTUP §3 pattern with S≤30 replacing 54). Δ<δ case: from
  SHORT_STARTUP §2's J_bar ≤ (S+K−Δ)/A+(δ−Δ)G(1)/A, algebra gives
  J_bar+μ_bΔ−1−S/K ≤ Sδ/16+(1+G(1))(δ−Δ)/A+μ_bΔ (using
  1/A−1/K = δ/(AK) < δ/16 for A,K>4); the Δ-coefficient is negative
  since μ_b=(1+pk'/(1+p))/4.05 < (1+pk')/A ≤ (1+G(1))/A (A<4.05), so the
  max is at Δ=d₀: ≤ (30/16)(.0006)+(15/4)(.0006−d₀)+d₀ = 0.002337 <
  .0024 (asserted; (1+G(1))/A < 15/4 via G(1)<14, A>4; μ_b<1). S=30 is
  covered in either neighboring band (closed bands, PROJECTED endpoint
  convention). Verified.
- δ≤.0006 still ensures K ≤ g/(1−g)+.0006 < 501/124 (asserted; FAMILY
  upper bracket < g=.801504), so BRIDGE §6, PROJECTED's A≤A₀ and S54
  inputs remain valid.

## 6. Paired error choices (verify_bands.py)

- Pair logic audited line by line in both languages. Slo<30: first pair
  (base, 2400000) = (μ_b, 0.0024 in 10⁹ fixed point); second pair
  (u.price, u.error) only if 20≤Slo<30. Slo≥30: row pair only. This
  matches the doc: S≥30 rows only; 20≤S≤30 row unchanged with original
  error plus base with .0024; S<20 base only (no PROJECTED row exists
  below 20). Band row values match BRIDGE §6 / PROJECTED / STARTUP
  exactly (0.60/.03, 0.70/.03, 0.80/.01, 0.80/0, 0.90/0, 1.00/0,
  1.15/0, 1.30/0; [1,20] base only).
- Validity direction: a checker error ≥ the available error is
  conservative (the (12) quantity increases in ε and (11) weakens).
  The base pair is available with error ≤ .0024 for S≤30 (derived in §5).
  The rows pay zero additional error at K: PROJECTED's bound
  J+μ₀Δ < 1+S/A+ε holds for any hypothesis odds A ≤ A₀=501/124 using
  only the projected seller's analytic conditions (no global
  feasibility), so instantiating A:=K (≤501/124 by the scalar assert)
  yields the row at K unchanged. This differentiation is tighter than
  EFFECTIVE_STARTUP's / SHORT_STARTUP's uniform enlargements (6e−6 /
  0.001), which covered the base-pair patch for all pairs; sound.
- Beta shortcuts disabled in both wrappers ('if beta<U:'→'if False and
  beta<U:'; 'if(beta<U){'→'if(false && beta<U){') — conservative (the
  fast accepts only skip integral work). Verified.
- The BUYER_GRID exec edits ('N=58000'→'N=11600',
  'F(12,100000)'→'delta', '50000)\nscale=1+F(1,50000)'→
  '10000)\nscale=1+F(1,10000)') each occur exactly once and produce the
  intended N=11600, δ-target and 1+1/10000 scale; the width assert
  still passes (7.61e−5 < 1e−4). Verified by execution.

## 7. Replay results

- `python3 -B verify_buyer_grid.py` → "PASS buyer grid 58000 W bounds
  3647 3661 in thousandths" (matches doc).
- `python3 -B verify_bands.py` (clang++ -std=c++17 -O3 in a temp dir) →
  exit 0: "PASS buyer grid 11600"; length subdivisions
  83 97 91 139 57 83 59 47 45 (match doc); nine bands PASS with boxes
  10133 9877 72829 3995 4561 7467 17199 21987 28477 (match the doc's
  stated counts), cells 42538 78064 1590993 31177 19014 33065 100493
  151978 222924, depths 26 28 38 31 27 28 30 31 32; "PASS: all nine
  startup bands".
- `python3 -B verify_bands.py --python` → exit 0: identical box, cell
  and depth counts per band; max scaled sum 2419636640193. Exact
  cross-implementation agreement.
- No repository files were modified; both wrappers write only to
  temporary directories. No git commands were run.

## 8. Minor observations (non-blocking)

1. BANDED_STARTUP.md calls 10133 … 28477 the "C++ integral counts";
   they are the **box** counts printed by the checker (the cell counts
   are 42538 … 222924). The numbers match exactly and SHORT_STARTUP uses
   the same loose convention, but "box counts" would be precise
   (EFFECTIVE_STARTUP uses that term).
2. BUYER_GRID.md calls the 1+1/50000 factor on T "slack", while
   verify_buyer_grid.py also asserts width/(H−1) < 1/50000 (1/10000
   after the BANDED edit). The assert passes with headroom (1.52e−5 vs
   2e−5; 7.61e−5 vs 1e−4) and every use of `scale` is conservative, but
   the doc does not say which step, if any, the factor covers.
3. BUYER_GRID.md attributes "Z≤s<2" to FAMILY; FAMILY proves Z<s (from
   Z=s−tW, W≥1) but s<2 at the minimizer is enforced by the checker's
   `assert S<2`, not by FAMILY's text (its exclusion rectangle allows
   h≤8). The claim is verified in code; the attribution is imprecise.
4. BUYER_GRID.md's "1024 left and right rectangles after scaling to unit
   length" loosely describes the code (unit-interval cells scaled by the
   log bounds l/L); the code itself is correct and conservative.
5. The odds margins are thin (0.76% and 0.74% of the right side) though
   computed in exact rational arithmetic; as in GRID_REVIEW's
   assertion 7, there is little room for future perturbation of the
   constants.
