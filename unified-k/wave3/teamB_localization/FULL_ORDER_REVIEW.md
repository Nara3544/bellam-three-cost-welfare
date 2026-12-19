# Review of FULL_ORDER.md, verify_decline.cpp, verify_wide.py

Independent audit. Focus: final decline inequality and boxes (§1),
covariance cancellation (§2), completion mean (§2), transfer to block
repair (§3). Both checkers were replayed; all experiments below were
run from /tmp copies, no repository files were modified.

## Replays (all reproduced exactly)

* `clang++ -O3 -std=c++17 -ffp-contract=off verify_decline.cpp` then run:
  **PASS 10255577**, matching §1. A nextafter variant (lo/hi moved one
  ULP toward −/+∞, logR padding retained) also gives **PASS 10255577**,
  confirming the stated robustness claim.
* `python3 -B verify_wide.py`: **PASS 1/10 2993, PASS 1/8 2257,
  PASS 3/20 4915**, matching §2's counts for [0,.10], [.10,.125],
  [.125,.15] (each run uses e = upper endpoint, l = e−1/40, l=0 for the
  first run; this matches the code's `low`).
* `diff` of `test()` against verify_top_floor.cpp: byte-identical
  through the chord test; only the p-slice machinery is new. Confirms
  "the outer tests through the chord are FIRST_GLOBAL as extended in
  TOP_FLOOR".
* `diff` against verify_uniform.py isolates the new logic: the
  `low`/`offset` r-update, the `B<=Q(27,100)` line (replacing
  verify_uniform.py's sound `B<=1/(K+1)`), the `factor` min-cap, the
  `frac`/(1−f) factor, and the three gap runs.

## §1 final decline inequality and boxes — verified

* Inequality (1) derivation checks out. TAIL_MOTION (1) divided by xK
  gives (r+p+g)(H+n̄)+(1−p−g)n₀ ≤ K(1−g). The left side is increasing
  in g (derivative H+n̄−n₀ ≥ 0), so replacing g by ε on the left only
  is valid under g≥ε; then n̄≥C/a (high equality 1/q ≤ Z·n̄ with
  Z/x = a) and n₀/K ≥ ν = 1−δ/(KD) (n₀ ≥ K−δ/D_exact, D_exact ≥ D)
  give (1). The needed 1−p−ε ≥ 0 holds: p < .17(1+r), ε = .15, r < 4
  gives 1−p−ε > .68−.17r ≥ 0.
* a ≤ A−ε(A−p)₊ checks out: a = p + Σ_suffix aᵢyᵢ ≤ p+(1−ε)(A−Σ_prefix
  aᵢ) ≤ p+(1−ε)(A−p) = A−ε(A−p), using Σ_prefix aᵢ ≥ p.
* Inequality (2) checks out: every suffix-record block profit is ≥ Y_m
  (each suffix contains rank m), so block denominators are ≤ r+z+g, and
  = r+z on the top plateau; splitting the rectangle crossing p₀
  (TOP_FLOOR: xΣ_{i≤b}aᵢ > 3/100) and integrating the decreasing
  minorants gives exactly log(1+p₀/r)+log(1+(a−p₀)/(r+p₀+g)).
* Code slice logic checks out: 8 slices over [.03(1+r), .17(1+r)];
  both upper bounds on a match the text; applying TOP_FLOOR (2) at
  P ≥ p_b is valid because (2) is monotone in p (all LHS terms
  decreasing, RHS increasing — TOP_FLOOR itself states the RHS
  derivative −(Kpr+Kp²/2+δ)/(r+p)²), and the guard is checked at P with
  D = r+P+ε, stronger than at p_b since (r+p)p−r(1−p) is increasing;
  the ν lower bound nn is valid (δ ≤ Kr gives (p+ε)/D; the (3)-based
  δ/K upper uses the increasing-in-e rearrangement, matching
  GAP_CONTACT's protocol of dividing by K before replacing K by κ);
  the five alternating passes of (1) and (2) use correct interval
  directions (ymax upper on g, hl lower on H, c/upper.h lower on C/a);
  an unresolved slice returns false and subdivides; w<1e-6 or
  n>1.5e8 exits 1. No unsound acceptance path found.

## §2 covariance cancellation — verified

* The f-factor directions check out. f = (r/B+t)h(1−e)/[(1−h+e)(1+r/B+e/B)]
  is increasing in r/B (derivative sign 1+e/B−t ≥ 0), so using a lower
  r/B in both numerator and denominator is valid; upper e/B in the
  denominator is valid; the code's b·r lower-bounds r/B via
  r_actual ≥ B²R (also after the `low`/`offset` update, which stays
  ≤ r_actual/B²). frac is a valid lower bound on f, so max(0,1−frac)
  upper-bounds (1−f)₊.
* The subtraction logic is sound: net debit ≤ actual·(1−f)₊ ≤
  original estimate·(1−f)₊ because actual ≤ original estimate; the
  text's remark that this works even when UNIFORM's refined derivative
  estimate is below K/V is correct.
* The Taylor cap checks out: weight sum ≤ B−(1−η)(1−exp(−B)) gives
  factor ≤ 2η/B+(1−η)(1−B/3+B²/12) via
  1−exp(−B) ≥ B−B²/2+B³/6−B⁴/24; the cap is decreasing in B on B≤9/5
  (derivative −2η/B²+(1−η)(B/6−1/3) < 0 for B<2) and increasing in η,
  so evaluating at B_lo and e is valid, as the text states.
* The degree-9 Taylor lower bound for h = exp(−B(1−t−u)) is valid on
  l ≤ 9/5 < 10 (alternating tail with decreasing terms from i=10), and
  positivity is enforced by the ArithmeticError guard.

## §2 completion mean — verified

* "Actual repaired mean dominates the completed mean" checks out via
  TOP_CONTACT §5: later ranks have Yᵢ ≤ y, so completed costs
  1−yPᵢ ≤ actual costs 1−YᵢPᵢ, hence completed mean ≤ actual mean.
* δ ≥ (1+r)C−B+l[B−J(1+r)] checks out algebraically: 1/q ≥ 1/P_i ≥ C+1
  gives δ ≥ (1+r)C−a, and a ≤ (1−l)B+lJ(1+r) (pre-terminal hazards
  ≤ J(1+r) since each gain per hazard ≥ 1−e and total pre-terminal
  normalized gain ≤ .17(1+r); post-terminal yᵢ ≤ 1−l).
* "Both r and δ/κ are at least B²·max(R, X)" checks out, including the
  δ/κ step: with X_full = [(C−B)+l(B−J)]/(κ−C+lJ) one has the identity
  κ·X_full = (C−lJ)(1+X_full)−B(1−l), so evaluating the increasing
  affine bound at r = X_full (≤ r_actual) gives δ/κ ≥ X_full; the
  code's updated r stays a valid lower bound on r_actual/B² (the
  b > J guard keeps the offset positive, which the fraction
  monotonicity requires).

## Objection 1 (main): "A exceeds .27", "Hence B>.27" is numerically false

§2 states: "The total hazard A exceeds .27 since exp(A)≤κ(A+A²/4) …
impossible for A≤.27 by exp(A)≥1+A+A²/2. Hence B>.27." This step is
wrong, and verify_wide.py's `if gap and B<=Q(27,100):return True`
rests on it.

* At A = 0.27 the sandwich is satisfied, not violated:
  exp(0.27) = 1.30996445 < κ(0.27+0.27²/4) = (91/20)(0.288225) =
  1.31142375, and 1+A+A²/2 = 1.30645 < 1.31142375. So A = 0.27 (and
  every A in (0.26962, 0.27]) is consistent with exp(A) ≤ κ(A+A²/4).
* The exact crossover of exp(A) and κ(A+A²/4) is A₀ = 0.2696214
  (bisection); the crossover of the quadratic bound 1+A+A²/2 actually
  invoked in the text is 0.2687225. The sandwich therefore proves only
  A ≥ 0.26962 (with A < 9/5 excluding the upper branch), hence
  B ≥ A ≥ 0.26962 — not B > 0.27.
* The same fallacious step appears in FIRST_PROOF.md C10: with
  g(A) = (91/20)(A+A²/4) − (1+A+A²/2+A³/6+A⁴/24) strictly increasing
  and g(27/100) = +0.00147181625 > 0 (exact rational, reproduced), the
  constraint g(A) ≥ 0 holds exactly for A ≥ root(g) ≈ 0.26962 < 0.27;
  e.g. A = 0.2697 satisfies g ≥ 0. Concluding "A ≥ 27/100" would
  require g(27/100) ≤ 0. The monotonicity inference is inverted there
  and here; this looks like the origin of the .27 figure.
* Load-bearing evidence: removing the `B<=Q(27,100)` line makes all
  three runs fail with ValueError at box
  ((0, 9/163840), (1/2, 8193/16384), (1/2, 8193/16384)) (B ≈ 0,
  t ≈ u ≈ 1/2) — small-B boxes are excluded only by this line.
  Instrumented counts of boxes returned at that line: 22, 49, 86.
* Verified fix: replacing Q(27,100) by Q(2696,10000) (0.2696 < A₀ =
  0.2696214, so sound given B ≥ A ≥ A₀) passes all three runs with
  **identical** counts 2993 / 2257 / 4915. So the .27-vs-.2696 margin
  is not realized in these runs, but as written the discard excludes
  boxes with B ∈ (0.2696, 0.27] that the established bound does not
  exclude. Either lower the threshold below 0.26962 (0.2696 verified)
  or prove B > .27 by other means; note verify_uniform.py's strip run
  used the sound bound B > 1/(K+1) = 20/111 ≈ 0.180 for the same
  purpose.

## Objection 2: §2's "in either use … by SPLIT_JOINT" is unargued for use (a)

§2 asserts that in both uses "all ranks before the terminal level have
normalized gain at most .17(1+r) in total by SPLIT_JOINT", and §3
relies on the completed seller being ordered for UNIFORM's strip
induction. For use (b) (original ordered seller, y = Y_m) this is fine:
ranks before the terminal level are exactly the prefix of the last
strict split, whose gain t/x < .17(1+r) by SPLIT_JOINT. For use (a)
(repaired first nonsingleton block) no argument is given, and there is
a plausible counter-scenario: if the block lies after the last strict
split j*, then y = Y_m, and ranks between j* and the block may have
profits strictly below y (holes below the tail maximum are consistent
with j* being the last strict split, since suffix maxima stay constant
while individual ranks dip). The completed seller then has profits
>y, possibly <y, then =y — not ordered — and the pre-terminal gain is
not bounded by the last split's t. Please either supply the missing
argument (e.g. that the first nonsingleton block cannot lie after the
last strict split, or that such holes are excluded elsewhere — cite
it) or restrict use (a) accordingly.

## Objection 3 (minor): §3 is a sketch with unverified transfer steps

§3 asserts, without derivation, that (i) the repaired prefix through
the block agrees with the completion "including the denominators and
arguments needed for the slope induction", (ii) later actual costs
matter only through the mean, (iii) the strict original low moment is
unchanged, and (iv) TOP_CONTACT §4's credit/debit comparison goes
through with the new slopes. I verified the mean-domination direction
(ii) but could not independently check (i), (iii), (iv) within this
audit; they inherit TOP_CONTACT §§2–5 whose own review file does not
exist in this directory (unlike TOP_FLOOR, FIRST_GLOBAL, UNIFORM,
SPLIT_JOINT, TERMINAL). Recommend spelling out (i)–(iv) or citing the
review that covers them.

## Minor notes

* §1 says "Four passes use …" but the code's loop performs five
  updates (d, c, G, kl, al); G ≥ (C+δH)/κ is the intermediate for kl.
  Cosmetic only.
* §1's `al=max(al.l,(c/(k+1)).l)` is duplicated inside the slice loop;
  harmless (monotone update).
* Scope: inherited bounds from TERMINAL_GLOBAL, TOP_CONTACT, TOP_FLOOR,
  FIRST_GLOBAL, TAIL_MOTION, GAP_CONTACT, UNIFORM, PREFIX_INTEGRAL,
  SPLIT_JOINT were taken as given (several have their own *_REVIEW.md);
  the audit above checked the new derivations, all interval directions
  in the two checkers, and both replays. The exp(A) ≤ C ≤ κ(A+A²/4)
  sandwich itself (via 1/q ≥ exp(A), C = KG−δH, G ≤ A+A²/4) was
  checked and is sound — only the .27 threshold drawn from it is wrong.
