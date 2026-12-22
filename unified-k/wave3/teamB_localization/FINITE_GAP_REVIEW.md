# Independent review of FINITE_GAP.md, CHORD_WITNESS.md, verify_finite_gap.py, verify_chord.py

**Verdict.** No mathematical error found in the three requested
re-derivations (finite gap, cell deficit, chord bounds) or in the
interval directions of the two scripts. All scalar constants
re-computed exactly and all re-derivations check out against the
sources (BRIDGE, BANDED_STARTUP, SHORT_STARTUP, STARTUP,
DIAGONAL_TELESCOPING, EFFECTIVE_STARTUP, FAMILY, LIVE_BLOCK,
PREFIX_REDUCTION). Four non-blocking documentation objections are
recorded in §6; the most substantive is O3 (the note does not explain
that disabling the β<1 fast acceptances in verify_finite_gap.py is
*necessary*, not merely conservative). Per instruction I did not
re-run the startup integral replay (already running); the nine
integral counts in FINITE_GAP.md are therefore unverified by me
(§5). Everything else was executed or re-derived independently.

## Scope and method

Reviewed: FINITE_GAP.md, CHORD_WITNESS.md, verify_finite_gap.py,
verify_chord.py in this directory, against the cited sources in
`continuous/global/` (BRIDGE.md, STARTUP.md, startup_check.cpp,
startup_independent.py, FAMILY.md), `unified-k/prover/`
(DIAGONAL_TELESCOPING.md, PREFIX_REDUCTION.md) and this directory
(BANDED_STARTUP.md, SHORT_STARTUP.md, EFFECTIVE_STARTUP.md,
LIVE_BLOCK.md, STEP_LENGTH.md, verify_startup_length.py).

Executed (all cheap, none is the integral replay):
- `python3 -B verify_chord.py` → `PASS chord 17 excess 72000635538`,
  `PASS chord 6001 excess 842286` (trillionths) — confirms
  CHORD_WITNESS's 842286/10^12 exactly.
- `witness(3600, g0/(1-g0)+1/1000)` → excess 1359445 trillionths —
  confirms FINITE_GAP's 1359445/10^12 exactly. (For reference,
  `witness(2400, ...)` at the same odds fails, value<1: each band
  needs its own (m, δ) pair, consistent with STEP_LENGTH.md using a
  different pair for 2401–3600.)
- The mass-check exec of verify_finite_gap.py → `PASS mass 79` —
  confirms the doc's "79 mass boxes".
- The nine per-band length-floor execs → `PASS length` with counts
  83 97 91 139 57 83 59 47 45 — exactly BANDED_STARTUP's stated
  subdivisions.
- Independent exact-`Fraction` re-implementation of the chord
  recursion vs `n_raw` (DIAGONAL_TELESCOPING eq. (9)) on 9 random
  instances (m=3..7): all six checks pass (§4).
- Numerical sawtooth replay of the finite-gap integral inequality on
  7 structurally valid random instances (§2).
- Exact re-computation of every scalar assert in verify_finite_gap.py
  (§2, §3).

## 1. Finite gap (FINITE_GAP.md §"Finite projection decrement") — verified

Re-derived from BRIDGE §1 definitions (P₀=Y/x, P=max_{u≥z}P₀(u),
G=S−z−P):

1. **Slope structure.** Between cost atoms F is constant, so x is
   constant and P₀'=−1; at atoms x jumps down, so P₀ jumps up. On an
   inter-cost interval P=max(P₀,M) with M constant (P₀ decreasing
   there), so noncontact parts have P'=0 and G'=−1, contact parts
   have G'=0. Hence total noncontact length in [d,S] equals
   G(d)−G(S)=J−0=J, using P(d)=p (P constant through the startup
   hole, continuous) and BRIDGE §5's J=S−d−p. ✓ matches the note.
2. **Piece count.** A right contact of a hole cannot lie inside an
   inter-cost interval (there P₀(z)=P₀(d)+(d−z)>P₀(d)=P(d) for z<d,
   contradicting the hole), so right contacts are cost levels; the
   terminal interval [t,S] is all contact (P₀=S−z=P); within one
   inter-cost interval the noncontact set {P₀<M} is a single tail
   interval. So beyond d there is at most one piece per inter-cost
   interval and at most k−1<k pieces — the note's "at most k" holds
   (loose by one, safe).
3. **Integral bound.** On a piece of length v with left endpoint a,
   gap=P−P₀ grows at rate 1 from a nonnegative value, so gap≥z−a;
   with P₀≤P≤p=P(1) (P nonincreasing), 1/P₀−1/P=gap/(P₀P)≥(z−a)/p²,
   giving ∫≥v²/(2p²) per piece, and Σv²≥J²/(#pieces)≥J²/k by
   Cauchy–Schwarz. ✓. Confirmed numerically on 7 random structurally
   valid sawtooths (backward construction guaranteeing P₀≤S−z,
   slope −1 between atoms, up-jumps at atoms): ∫≥Σv²/(2p²) and
   Σv=J held in every trial (one trial showed a 2e-5 grid artifact on
   the equality case n=1, not a math failure).
4. **Initial segment.** On [1,1+u] (inside the hole since L>u, constant
   inverse slope per BANDED_STARTUP), P₀(z)=q−(z−1), gap=p−q+(z−1)≥z−1,
   so ∫₁^{1+u}≥u²/(2p²). ✓.
5. **Δ bound.** H=r(1)+Y(1)≥x(1)+Y(1)=(1+1/q)Y(1)≥(1+1/p)Y(1)
   (q≤p); H̄=(1+1/p)Ȳ(1) exactly (BRIDGE §5 r̄(1)=Ȳ(1)/p); BRIDGE (1)
   gives Y(1)/Ȳ(1)=exp∫₁^S(1/P₀−1/P); e^I−1≥I; Ȳ(1)≥pe^{k'} (BRIDGE
   §5). Chain: Δ≥(1+1/p)(Y(1)−Ȳ(1))≥(1+1/p)Ȳ(1)·I≥(1+p)e^{k'}·I
   ≥(1+p)e^{k'}[u²+J²/k]/(2p²). ✓ exactly the note's display.
6. **d₀.** Term 1: e^{k'}(1+p)u²/(2p²)≥u²/(2p)>u²/48 (p<24, from
   p(1+k')=S−1≤29 and k'>1/4.05 ⇒ p<29·4.05/5.05=23.26). Term 2:
   e^{k'}(1+p)J²/(2p²k)≥(1+k')J²/(2pk)>(1+1/4.05)·5.5²/(48·6000)
   (e^{k'}≥1+k', k'>1/4.05 from BRIDGE (10)'s second inequality with
   L>0; p<24; k≤6000; J≥(S+K)/(1+K) from J≥H/(K+1), H=S+K in the
   scaled coordinates of EFFECTIVE_STARTUP §§1–2, and
   (24+501/124)/(1+501/124)=5.5632>5.5). d₀=0.00051066<0.001 ✓.
   All match the note and the script asserts.
7. **pk'<11 for S≤30.** From BRIDGE (10)'s first inequality
   (re-derived: (1+r)e^{k'}+p(e^{k'}−1−k')=(1+p+r)e^{k'}−p(1+k')≤H−(S−1)
   = odds+1 ≤ 4.05+1 = 5.05, with odds = A in BRIDGE and odds = K≤501/124
   in the scaled setting of EFFECTIVE_STARTUP §2)
   and e^{k'}≥1+k'+k'²/2+k'³/6: 4.05≥k'+(1+p)(k'²/2+k'³/6). If
   pk'≥11 then p≤29−11=18 and k'≥11/18; at fixed pk' the RHS increases
   in k' (derivative 1+(1+p)(k'+k'²/2)>0), so the minimum over
   {pk'≥11, p(1+k')≤29} is at (p,k')=(18,11/18), value
   11/18+19((11/18)²/2+(11/18)³/6)=4.8817>4.05 — contradiction.
   Confirmed by exact grid minimization (min 4.8817 at p=18, k'=11/18).
   ✓.
8. **Base error.** (1+G(1))/A≤3 (G(1)=pk'<11, A>4 per FAMILY via
   EFFECTIVE_STARTUP); μ_b=(1+pk'/(1+p))/4.05≤(1+k')/4.05≤2.63/4.05=
   0.6494<0.66. Δ<δ case (SHORT_STARTUP §2 structure, re-derived:
   J_bar+μ_bΔ−1−S/K ≤ S(1/A−1/K)+(1+G(1))(δ−Δ)/A+μ_bΔ, with
   S(1/A−1/K)=Sδ/(AK)≤Sδ/16 since A,K>4): coefficient of Δ is
   −3+0.66<0, so worst case at Δ=d₀: [24,30] gives
   (30/16)·.001+3(.001−d₀)+.66d₀=0.00368<0.0038 ✓; S≤24 (Δ≥0 only):
   (24/16+3)·.001=0.0045<0.006 ✓. Δ≥δ case (EFFECTIVE_STARTUP §3
   re-derived): ≤(S/16+1)δ≤(30/16+1)·.001=0.002875<0.0038 ✓. All
   script asserts recomputed exactly and pass.

## 2. Cell deficit (FINITE_GAP.md §"A second upper bound") — verified

1. **b>6/5.** The mass check is verify_startup_length.py with the final
   rejection replaced by `H>6/5` (guards C>Lz, C≥L, D≤0 retained —
   these are infeasibility conditions per LIVE_BLOCK's C≤(K+1)z).
   Boxes with H≤6/5 are bisected; failure below width 10⁻⁶ aborts.
   So PASS proves H=(C+C/D)/(1+κ−C)>6/5 on t∈[9/40,11/10] at
   K=501/124 (weakest case). H lower-bounds W (SHORT_STARTUP §1's
   W≥(C+C/D)/(B−C), B=1+κ), and the note identifies BRIDGE's low mass
   b with the nonroot mass at one unit high. Ran it: `PASS mass 79` ✓.
   Dependency (not re-derived here): the b=W identification and the
   t-range, both source-level.
2. **Deficit bound.** BRIDGE §3: per-low deficit ≤g(z)K(z,u); BRIDGE §5:
   K(z,u)≤K(1,u) for u>z (and K(z,u)=0≤K(1,u) for u≤z), and the budget
   b+q∫K(1,u)dQ≤J. Hence deficit at 1+s ≤ g(1+s)∫K(1+s,u)dQ
   ≤ g(1+s)(J−b)/q < g(1+s)(J−6/5)/q. ✓ exactly the note (q=P₀(1),
   correctly distinguished from the seller zero mass).
3. **Second cell bound.** In STARTUP §3 notation the normalized
   integrand is bounded by CW(y)·Φ; replacing the low term by the new
   deficit bound and using D≤CW, price/(CW)≥m₀g/(p₊−g)≥m₀g/p₊ gives
   normalized integrand ≤ g[(J−6/5)/q − m₀/p₊]. ✓. Box-computable
   upper coefficient: J≤p₊k'₊−L₋ and 1/q=(1+r)/p≤(1+r₊)/p₋, floored
   at zero, times cap (upper bound on the W-weighted mean of g).
   Code mapping verified line by line in both edits:
   `slope=du(mu(max(0,mu(P,K)-l-12*U//10),U+R),p)` upper-bounds
   max(0,J₊−6/5)·(1+r₊)/p₋ (mu/du round up, division by lower p);
   `dd(lam,P)`≤m₀/p₊ (rounds down, P upper); `max(0,slope-dd(lam,P))`
   floors the coefficient; `mu(cap,·)` multiplies by cap rounding up;
   `val=min(val,·)` takes the minimum before summing. All directions
   conservative. ✓ matches the note's sentence for sentence.
4. **Length floors.** The nine per-band execs replace C/59 by
   C/(end+K) (BANDED_STARTUP's Qh≥C/(U+501/124)) and the constant by
   x/(1+x)²; all nine PASS with counts 83 97 91 139 57 83 59 47 45,
   identical to BANDED_STARTUP's stated subdivisions. ✓.

## 3. Chord bounds (CHORD_WITNESS.md + verify_chord.py) — verified

1. **Geometry.** With v=1−hx, segment i is h∈[P_i,P_{i−1}]; for j<i,
   t_j(v)=1−(P_{j−1}−ρ_jh)x lies in segment j at fraction h/P_j from
   its left endpoint — re-derived exactly (fraction = ρ_jh/(P_{j−1}−P_j)
   = h/P_j since P_{j−1}−P_j=a_jP_{j−1} and ρ_j=a_j/(1−a_j)) and
   confirmed exactly on random instances. h/P_j∈[0,1] since h≤P_{i−1}≤P_j.
2. **Numerator bound.** DIAGONAL_TELESCOPING (9) with f_j/q=a_j/P_j and
   v−c_j=(P_j−h)x gives D·n_raw=KD−d+xΣ_{j<i}a_j(1−h/P_j)n(t_j); with
   previous chords as lower bounds this is ≥KD−d+xΣa_j(1−h/P_j)
   [l_j+(r_j−l_j)h/P_j]. ✓ matches the note.
3. **Concavity/induction.** Each summand is quadratic in h with leading
   coefficient −a_j(r_j−l_j)/P_j²≤0 (r_j≥l_j), D is affine increasing
   in v (D'=1/P_{i−1}), the chord is affine nondecreasing nonnegative,
   so D·chord is convex and F=numeratorLB−D·chord is concave; endpoint
   checks therefore suffice. At a common endpoint U_i the entering term
   j=i−1 vanishes ((1−h/P_{i−1})=0) and chord values agree
   (r_{i−1}=l_i), so only right endpoints plus l_1≤K−d/s are tested. ✓.
   Confirmed numerically: F concave on every segment and
   endpoints≥0⇒interior≥0 on 9 random instances.
4. **Running sums.** Expanding, the sum at h=P_i is
   Σa_jl_j+P_iΣa_j(r_j−2l_j)/P_j−P_i²Σa_j(r_j−l_j)/P_j²
   =U+P_i(V−P_iW). ✓ verified exactly (identity holds to the last
   Fraction on all instances).
5. **Root and conclusion.** S_raw=Σf_i(1−c_i)n_raw(U_i)=qxΣa_in_raw(U_i)
   ≥qxΣa_il_i≥value; value>1⇒1−S_raw<0⇒B_k−KL_k<0 (Theorem 2(1),
   unconditional)⇒K>B_k/L_k≥K_D^(m+1) since L_k>0. ✓. Extension to all
   larger k is source-backed: PREFIX_REDUCTION.md Theorem 1(2)
   (K_D^(k)<K_D^(k−1), [PROVED]) plus DIAGONAL_TELESCOPING Theorem 4
   (γ_k≤τ_D^(k)) — this is the "staircase construction" the note cites.
6. **Directed rounding audit (verify_chord.py).** P_i are exact chosen
   rationals (down-rounded hazards; doc states this); a_i=1−P_i/P_{i−1}
   exact; d=1/q−1−xΣdown(a_i) is an upper bound on true d (hazard sum
   down) and K·s>d is checked against it; l_1=down(K−d/s)≤n_raw(s);
   per segment: A=Σdown(a_j)≤p_i gives D=s+xA a lower bound used in the
   numerator (K·D lower, conservative), while the division denominator
   s+x(A+m/10^16)≥s+xp_i=D_true is an upper bound (each down(a_j) loses
   <10⁻¹⁶, i≤m terms); U,V rounded down and W up, matching their signs
   in U+p(V−pW) (V may be negative — down still lower-bounds, and p>0
   preserves the direction); right=down(num/den) with num≤num_true,
   den≥D_true, and `assert right>=left>=0` forces num≥0, which is
   exactly what makes num/den≤num_true/D_true valid (the doc states
   this). value=P_m·x·Σdown(a_il_i)≤qxΣa_il_i≤S_raw. All directions
   correct; the m≤32 regression re-checks both ends and the midpoint of
   every segment with exact (unrounded) sums and the upper d, i.e.
   conservatively. ✓ matches the doc's rounding paragraph.
7. **Witness outputs.** Ran: 6001-cost excess 842286/10^12 at
   K=g/(1−g)+.0006 (doc ✓); 3601-cost excess 1359445/10^12 at
   K=g₀/(1−g₀)+.001 (FINITE_GAP ✓). δ≤.001 (resp. .0006) follows from
   Γ>g₀ (FAMILY bracket: Γ>0.80150373513418632624…>g₀) and
   K<g₀/(1−g₀)+δ; K≤501/124 confirmed exactly
   (g/(1−g)+.001=4.03888<4.04032 with the larger g=0.801504).

## 4. Independent exact replay of the chord argument

Re-implemented n_raw per DIAGONAL_TELESCOPING eq. (9) and the chord
recursion per CHORD_WITNESS.md in exact Fractions (no rounding) on 9
random instances (m=3..7, random hazards, K=9/2, x=93644/100000):
(i) chord≤n_raw on a 21-point exact grid per segment — PASS all;
(ii) t_j fraction = h/P_j exactly — PASS; (iii) running-sum identity
U+P_i(V−P_iW) exact — PASS; (iv) F concave per segment (second
differences ≤0) — PASS; (v) nonnegative endpoints ⇒ nonnegative
interior — PASS; (vi) qxΣa_il_i≤S_raw — PASS. (An initial version of
my own script had f₀=1 instead of q and showed spurious violations;
after fixing, all pass — the violations were my bug, not the note's.)

## 5. Interval directions in verify_finite_gap.py vs sources — verified

Edit sites match both `startup_independent.py` and `startup_check.cpp`
exactly (grep-confirmed, each old_string unique). Directions:
- Length floors inserted as the box's L lower endpoint (L≥u restricts
  the box — correct direction); per-band Qh bound C/(end+K) replaces
  C/59 per BANDED_STARTUP. ✓
- `if beta<U:` → `if False and beta<U:` disables all three fast
  acceptances. **Necessary, not merely conservative** (see O3): the
  shortcuts invoke zero-error prices, and in the scaled odds-K setting
  the base pair (μ_b,0) is unavailable for δ>0 (EFFECTIVE_STARTUP §3
  gives error ≥(S/16+1)δ even when Δ≥δ; SHORT_STARTUP §2's error when
  Δ<δ). Shortcut 3 (band price row, zero error) remains valid for S≥30
  per BANDED_STARTUP, so disabling it there costs runtime only.
- chosen/chosenerr: S<30 forces the base pair with fixed error
  6000000 (.006, S<24) or 3800000 (.0038, 24≤S<30); S≥30 uses the
  projected row alone; the second integral try becomes the projected
  row for 20≤S<30. Matches the note's error bounds (§1.8 above); err is
  subtracted from rhs (`rhs=md(base,r)-err+...`), so a larger assigned
  error makes the test harder — conservative direction ✓. The removed
  fallback `(base,0)` is correctly removed (unavailable for δ>0).
- Second cell bound directions: audited in §2.3 — all conservative. ✓
- The checker proves LHS(12)<−err for an available pair (μ,err),
  contradicting BRIDGE (12)'s requirement LHS≥0 for every available
  pair; availability of (μ_b,.0038/.006) is exactly the note's base
  error section. Direction consistent with STARTUP §1. ✓
- Unverified (per instruction, replay running): the nine integral
  counts 11621 15751 239935 6179 4561 7467 17199 21987 28473. Internal
  consistency check: bands 5–8 (S≥30) are identical to BANDED_STARTUP's
  counts (4561 7467 17199 21987), as expected since those bands use the
  projected rows alone with the same floors; band 9 differs by 4
  (28473 vs 28477), consistent with the added second cell bound only
  shrinking cell values.

## 6. Objections (all non-blocking; no mathematical error found)

**O1. Undefined "g" in FINITE_GAP.md.** The note says "odds g/(1−g)+.001"
without defining g, and verify_finite_gap.py uses two different values:
g₀=8015037351341863/10^16 in `witness(3600, g0/(1-g0)+delta)` and
 g=801504/10^6 in `assert g/(1-g)+delta<F(501,124)`. Both checks pass
and the assert is conservative (g₀<g), and δ≤.001 follows from Γ>g₀
(FAMILY). But a reader cannot tell which g the prose means; the note
should name it (CHORD_WITNESS.md does define its g).

**O2. CHORD_WITNESS.md does not document the witness parameters.**
The "Exact witness" section describes the rounding scheme but not the
construction: x=93644/100000, the hazard schedule
hazard_i=(5725/10000+(1/5)((2i+1)/m−1))/m, and the per-run K appear
only in verify_chord.py. Reproduction works from the code, but the note
is not self-contained about what witness is being certified.

**O3. FINITE_GAP.md does not describe verify_finite_gap.py's edits, and
one of them is mathematically necessary.** Unlike BANDED_STARTUP.md
(which describes its wrapper's changes), FINITE_GAP.md says only "Run
python3 -B verify_finite_gap.py and repeat with --python." The script
makes five substantive edits to the STARTUP checkers (second cell bound
in opt/optimize; disabling the β<1 fast acceptances; per-band length
floors; forced base pair with fixed errors for S<30; projected-row-only
for S≥30 with the projected row as the second try for 20≤S<30). The
disabling of the fast acceptances is not a conservative extra: STARTUP
§2's shortcuts rely on zero-error prices, and in the scaled odds-K
setting the base pair (μ_b,0) is unavailable whenever δ>0 (even the
Δ≥δ case carries error (S/16+1)δ per EFFECTIVE_STARTUP §3). A reader
comparing against STARTUP.md §2 would wrongly conclude the shortcuts
still apply. The note should state this. (Related nit: "The C++ run
checked 79 mass boxes" — the mass check is the Python
verify_startup_length.py exec common to both runs; the count 79 is
confirmed.)

**O4. The μ_b<0.66 assert is terse about its denominator.** The script
asserts (1+1.63)/4<0.66, while the checker's base price divides by
A=4.05. The valid chain is μ_b≤(1+k')/4.05<(1+k')/4≤2.63/4<0.66 —
correct, but the /4.05 step is undocumented; a future editor changing
the assert to /4.05 would silently weaken nothing, and one reading the
assert alone cannot reconstruct the derivation.

## Dependencies accepted as cited (not re-derived here)

BRIDGE (10) both inequalities; Ȳ(1)≥pe^{k'} and J≥H/(K+1) (BRIDGE
§§5–6, scaled per EFFECTIVE_STARTUP §§1–2); A>4 and the Γ bracket
(FAMILY.md); t∈[9/40,11/10] and the Qh bounds (SHORT_STARTUP §1 via
INACTIVE_BYPASS/INACTIVE_GAP/S54); the b=W identification (BRIDGE low
mass = LIVE_BLOCK nonroot mass at one unit high); guards C≤(K+1)z, D>0
(LIVE_BLOCK/INACTIVE_MASS); K_D^(k) strict monotonicity (PREFIX_
REDUCTION.md Thm 1); the k≤3600 coverage outside this note's scope
(STEP_LENGTH.md covers 2401–3600; smaller k not audited here); the
projected-dual rows (BRIDGE §6 table) used unchanged.

## Reproduction

- `python3 -B verify_chord.py` (0.4s): PASS chord 17 excess
  72000635538; PASS chord 6001 excess 842286.
- `witness(3600, g0/(1-g0)+F(1,1000))`: excess 1359445 (trillionths).
- Mass-check exec (as in verify_finite_gap.py): `PASS mass 79`.
- Nine length-floor execs: PASS length 83 97 91 139 57 83 59 47 45.
- Not re-run (per instruction): verify_finite_gap.py's startup
  integral replay, C++ and --python; the nine integral counts in
  FINITE_GAP.md remain unverified by this review.
