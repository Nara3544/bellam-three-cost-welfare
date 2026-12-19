# Review of JOINT_GAIN.md / verify_four_joint.cpp and LIVE_JENSEN.md / verify_four_jensen.cpp

Independent review sub-agent report. No git operations performed.
Reviewed against PREFIX_FLOW.md, CONTACT_MEAN.md, THREE_GAIN.md
(and the inherited chain QUADRATIC.md, DEEP_WEIGHT.md, PREFIX_SPREAD.md,
FINITE_GAIN.md, WEIGHTED_PENALTY.md, INACTIVE_STATIONARY.md where the
two notes under review depend on them).

Conclusion under audit: under the inherited attaining and inactive
assumptions for k>=8, exactly four live ranks are impossible.

## 1. Independent replays (all compiled fresh with the documented flags)

| checker | claimed | replayed | box Q |
|---|---|---|---|
| verify_four_joint.cpp | PASS 6324993 | PASS 6324993 | [.90625, 1] = [29/32, 1] |
| verify_four_jensen.cpp | PASS 7351905 | PASS 7351905 | [.84375, .90625] = [27/32, 29/32] |
| verify_four_weight.cpp (PREFIX_FLOW) | PASS 8095643 | PASS 8095643 | [.75, .84375] = [3/4, 27/32] |
| verify_quad.cpp (QUADRATIC) | PASS 1073411 | PASS 1073411 | [.734375, .75] = [47/64, 3/4] |
| verify_deep.cpp (DEEP_WEIGHT) | PASS 46188865 | PASS 46188865 | [.71875, .734375] = [23/32, 47/64] |

All five replays match the claimed node counts exactly.
Compile lines used: `clang++ -O3 -std=c++17 -ffp-contract=off`.

## 2. Coverage of the Q axis

- Q = q/F <= 1 is inherited (q <= F; BLOCK_REVIEW.md:145), so capping
  the top box at Q = 1 is complete.
- The (p, b, Delta) box is byte-identical across deep/quad/weight/
  jensen/joint: p in [3/64, 1/4], b in [0, 19/64], Delta in [0, 1].
  Inheritance checks out: t in (9/40, 11/10) (lower: LIVE_BLOCK via
  INACTIVE_STATIONARY.md; upper: q > 1/3 gives C < 3 < exp(11/10),
  INACTIVE_GAP.md:18) maps to p = 1-exp(-t/4) in (0.0547, 0.2407),
  inside [3/64, 1/4] (PREFIX_SPREAD.md:51 derivation verified
  numerically); b < 29/100 < 19/64 (SPARSE_FLOW via PREFIX_SPREAD);
  Delta = Aa - z in [0, Aa] subset [0, 1].
- The Q intervals tile contiguously with endpoints that are exact
  binary64 fractions (23/32, 47/64, 3/4, 27/32, 29/32, 1 all verified
  exact), so there is no floating-point gap or overlap at the shared
  boundaries. Below 23/32 is CHARGED_WEIGHT's inherited exclusion.
- K inheritance for k >= 8: weight/jensen/joint use K = 568/125 =
  4.544, quad/deep use the weaker 91/20 = 4.55. The k=8 exact witness
  enclosure is [4.5436146362329341, 4.5436146362329342) < 4.544, and
  breaker/witnesses_k8_9_10.json shows the benchmark K decreasing in k
  (k=3..10: 5.650, 5.170, 4.905, 4.739, 4.626, 4.5436, 4.4815,
  4.4328), so 568/125 upper-bounds kappa for all k >= 8 under the
  inherited decreasing-benchmark claim. Smaller K only strengthens
  rejections (K sits on the RHS of done() and in denominators where
  K.h is used), so the quad -> weight K transition is sound.

## 3. LIVE_JENSEN.md analytics — verified, no objection

- Linear bound sum z_i p_i d_i/(R+p_i+d_i) <= z a Delta/(A a (R+a)+Delta):
  p_i -> a is monotone (d/dp of pd/(R+p+d) = d(R+d)/(R+p+d)^2 > 0);
  phi(d) = d/(R+a+d) is increasing and concave; the z-weighted mean
  d-bar satisfies d-bar = 1 - A sum a_i y_i^2 / z <= 1 - z/(Aa) =
  Delta/(Aa) by Cauchy (sum a_i y_i^2 >= (z/A)^2/a) — algebra
  re-derived exactly; Jensen then gives the claim, including Delta = 0.
- Joint bound z D P/(rP+D) with r = 1+R/a, D = Delta/(Aa),
  P = A(n-1)a^2/(2nz): R+p_i >= r p_i holds since p_i <= a; psi(p,d) =
  pd/(rp+d) is jointly concave (Hessian = -2r/(rp+d)^3 (d,-p)^T(d,-p),
  negative semidefinite) and increasing in both arguments, and is the
  perspective of x/(r+x) as stated; p-bar <= P uses z_i <= A a_i and
  sum a_i p_i = (a^2 - sum a_i^2)/2 <= (n-1)a^2/(2n); joint Jensen
  applies. At n = 4, P = 3Aa^2/(8z) matches the code.
- Code directions (verify_four_jensen.cpp lines 53-57): avgD and avgP
  are interval extensions containing the true D and P (avgP's
  denominator max(z.l, (C/L).l) uses two valid lower bounds of z, the
  latter via the inherited C <= (K+1)z); the expression
  z*avgD*avgP/((1+R/a)*avgP+avgD) is interval-evaluated, so it contains
  the true point and its upper endpoint upper-bounds the true joint
  bound; mn of the three linear bounds (PREFIX_FLOW's a-Delta/(R+a),
  and the two new ones) keeps a valid upper bound; the cubic term
  4Aa^3/(64R+39a) is unchanged from PREFIX_FLOW (c_4 = 4/39,
  D_4 = 1/16 arithmetic re-checked). ratio = a.h/(R.l+a.h) is
  hand-picked but monotone in the right directions (increasing in a,
  decreasing in R).
- Diff vs verify_four_weight.cpp confirms the note's claim that only
  the linear block and the Q box changed.

## 4. JOINT_GAIN.md analytics — verified, no objection

- Pair bound J_m <= h_m p^2 with h_m = (m-2)/(2(m-1)) is Maclaurin
  (e_2 <= C(m-1,2)(p/(m-1))^2); h = 0, 1/4, 1/3 for m = 2, 3, 4
  matches the code.
- The key algebraic identity was re-derived exactly:
  (1-d)(pd+hp^2)/(r+p+d) - lambda d
  = hp^2/(r+p) + [p(1-lambda q - hp(1+1/(r+p)))d - (p+lambda)d^2]/(r+p+d),
  q = 1+r/p. Maximizing the quadratic over d >= 0 and bounding the
  denominator below by r+p (valid after taking the positive part)
  gives the stated alpha_m = sup_{0<p<=a} [h/q +
  (1-lambda q - hp(1+1/(r+p)))_+^2/(4(p+lambda)q)]. Replacing R by a
  lower bound r first is sound (the ratio decreases in R).
- The c_m recurrence is the exact maximum of c_{m-1}x^2 + alpha_m
  x(1-x) on [0,1] (case analysis at alpha_m vs 2c_{m-1} re-done), and
  the induction S_m <= c_m (sum_{i<=m} a_i)^2 with x the preceding
  hazard fraction is correct, giving G <= z + lambda Delta +
  A c_n a^2; sum A a_i d_i = Delta exactly; the first rank contributes
  zero after subtracting lambda d. lambda = 3/8 matches the code.
- Subinterval directions in the alpha_m block (verify_four_joint.cpp
  lines 58-72) all verified conservative: q = 1+r/p is decreasing in p
  so the right endpoint gives min q (used for h/q, for -lambda q in v,
  and in the denominator); p+lambda and s(p) = p+p/(r+p) are increasing
  so the left endpoint gives their minima; r = R.l is used consistently
  in all three places, as the derivation requires; the R.l > 0 guard
  matches the "positive lower bound r" premise; twelve subintervals of
  [0, a.h] cover (0, a_true].
- The coeff update uses upper endpoints for both coefficients, which is
  safe by pointwise domination on [0,1] (x^2, x(1-x) >= 0), exactly as
  the note claims. See O1 for one borderline nit.
- The CONTACT_MEAN block (lines 133-143) directions all verified:
  hu upper-bounds H via (Kz-4hC)/(4hC+KQh) (from QUADRATIC's
  4hC(1+H) <= K(z-QhH); numerator uses z.h, h.l, C.l; denominator uses
  h.l, C.l, Q.l); y lower-bounds bar-y via 4hC(1+1/hu.h)/(KQ) — using
  hu.h >= H_true makes 1/hu.h <= 1/H_true, the conservative direction
  for a lower bound; loss = b.h[1-2 lo(sqrt(rat.l))]_+ upper-bounds
  c - bar-T (c <= b, rat.l <= r_0,true, lo rounds the root down);
  u and the mu update are lower bounds throughout; the exclusion
  (first + u*y).l > b.h is sound against b >= c + u bar-y.
- The use of PREFIX_FLOW's charged E_0 inside rat (via E.h) is valid
  exactly for the reason the note gives: the c - bar-T <= c(1-2 sqrt r)
  chain needs QY <= E_0, which holds because J is a subset of the
  nonroot parents (QY <= Q sum_nonroot w(v-c)_+ <= E_0). I re-derived
  the chain cC(1+H) <= KQY(1-hc/bar-T^2) <= K E_0 (1-hc/bar-T^2) >=
  0 in any feasible configuration, hence r_0 <= (h/c)(1-hc/bar-T^2)
  <= bar-T^2/(4c^2). The note's justification sentence is accurate.
- Diff vs verify_four_jensen.cpp confirms the only changes are the
  alpha_m/coeff block, the CONTACT_MEAN block, and the Q box.

## 5. Cross-checks against the three reference notes

- THREE_GAIN: the root-child excess ratio [p(1-y)+J]/(R+p+1-y) and the
  y-multiplication are used consistently (d = 1-y, denominator r+p+d).
  See O2 on the n=3 -> n=4 generalization citation.
- PREFIX_FLOW: the symmetric gain bound, the charged E_0, and the
  cubic term are inherited unchanged; the new G branch is mn-merged
  with the inherited one, so G remains a valid upper bound on every
  box. R = Qb/A <= (b-mu)/A is the deliberately smaller denominator
  parameter (PREFIX_FLOW_REVIEW F1), so r = R.l is a valid positive
  lower bound of the true parameter.
- CONTACT_MEAN: the stronger upper H (vs verify_contact.cpp's weaker
  Kz/(4hC)-1) is what the code implements; bar-y, c-bar-T, u, and the
  mu rectangle term match the note's formulas with 1/2 (the note's
  (1+1/l)/2 improvement is not used, which is safe).

## 6. Additional replays

- verify_deep.cpp (DEEP_WEIGHT, Q in [23/32, 47/64]): PASS 46188865,
  exact match to DEEP_WEIGHT.md. The full chain below 29/32 now
  replays end to end: CHARGED_WEIGHT (inherited) -> deep -> quad ->
  weight -> jensen -> joint.
- LIVE_JENSEN.md's side remark that extending verify_four_jensen.cpp
  to 15/16 hits the width guard near Q = .937408: reproduced on a
  sed-modified copy in /tmp (repo untouched, box Q in [.84375, .9375]).
  The run exits 1 with "unresolved" at
  (p, Q, b, Delta) = (0.1093347520, 0.9374077320, 0.0599862039,
  0.0175738335) — Q = 0.9374077 matches the note's ".937408" to all
  six printed digits, and the unresolved exit (not a PASS) is indeed
  not a counterexample, as the note states.

## Objections and notes

- O1 (minor theoretical interval-soundness nit, negligible impact):
  the coeff update condition `top.l > 2*old.h` compares padded
  endpoints (lo(alpha.h) vs 2*hi(coeff.h)). In the borderline window
  alpha.h in (2*coeff.h, 2*coeff.h + ~2^-49*coeff.h] the code keeps
  coeff unchanged, while the true c_m can exceed coeff.h by up to
  ~2^-100 relative (max of the upper-coefficient quadratic is
  coeff.h + eta^2/(4(coeff.h+eta)) with eta = alpha.h - 2coeff.h).
  With a raw-endpoint comparison (alpha.h > 2*coeff.h) the no-update
  case would be exactly safe (the max is then exactly coeff.h at
  x = 1). Impact is ~1e-30 relative, fifteen orders below the 2^-51
  per-operation padding, so it cannot flip any exclusion that is not
  already inside padding noise; but strictly it is a soundness gap in
  the borderline window. Suggested fix: compare the raw endpoints.
- O2 (documentation): JOINT_GAIN.md says "In THREE_GAIN's root-child
  excess", but THREE_GAIN is stated for exactly three live ranks (J =
  alpha*beta for the third rank, and its ratio <= 1 step uses
  J <= p^2/4). The n = 4 root-child ratio is inherited via
  PREFIX_SPREAD.md's arbitrary-live-count section ("The numerator
  identity is LAST-SPLIT §2 as in THREE_GAIN") and FINITE_GAIN /
  PREFIX_FLOW. JOINT_GAIN does not need THREE_GAIN's ratio <= 1 step
  (which indeed fails at n = 4 where J <= p^2/3), but a reader of
  THREE_GAIN alone would not see the generalization; recommend one
  citation sentence.
- O3 (clarification, peripheral to the main theorem): the closing k=8
  remark ("WEIGHTED_PENALTY excludes l=1, so in the inactive case l=2
  and the second positive cost strictly beats the first at one") is
  not derivable from the cited note as written. WEIGHTED_PENALTY.md's
  stated consequence is "an inactive first high branch implies
  Y_1 < max_{i>1} Y_i ... leaves first-rank bypass and the fully
  active case", which does not verbatim exclude every l=1
  configuration nor imply Y_2 > Y_1 specifically; the l=1 case split
  lives in INACTIVE_STATIONARY.md ("Then l=1 in LIVE_BLOCK by the
  least-acceptance convention"). The counting itself (m = k-1 = 7
  positive costs at k=8, live >= 5 hence l <= 2) checks out against
  ORDERED_BUYER.md's m = k-1 convention. Recommend citing
  INACTIVE_STATIONARY's case split explicitly. This remark is not
  load-bearing for the four-live-rank exclusion.
- O4 (nit, same class as PREFIX_FLOW_REVIEW O3): LIVE_JENSEN.md's
  "Together with PREFIX_FLOW this implies Q > 29/32" strictly also
  needs QUADRATIC/DEEP_WEIGHT/CHARGED_WEIGHT below 3/4. JOINT_GAIN.md
  words the same step correctly ("LIVE_JENSEN and its dependencies
  exclude Q <= 29/32").

## Verdict

No soundness objection to the conclusion that exactly four live ranks
are impossible under the inherited assumptions for k >= 8. Every
analytic inequality in both notes re-derives, every new interval
direction in both checkers is conservative, the Q-axis coverage is
contiguous with exact binary endpoints from 23/32 to 1 (below 23/32
inherited), the K = 568/125 inheritance for k >= 8 checks against the
exact witness data, and all replays reproduce the claimed node counts
exactly. O1 is a negligible borderline nit in the coeff update
condition; O2-O4 are documentation items.
