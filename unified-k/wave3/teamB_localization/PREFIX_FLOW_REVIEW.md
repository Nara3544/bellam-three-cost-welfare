# Review of PREFIX_FLOW.md and verify_four_weight.cpp vs verify_quad.cpp

Independent review sub-agent report. No git operations performed.

## Scope and versions reviewed

Files were being edited concurrently during this review. The review
applies to these exact versions (md5):

- PREFIX_FLOW.md `5066815c2c985a598095e8fcd2aeaabb` (2026-12-20 05:31:24,
  includes the PASS 8095643 / Q>27/32 conclusion paragraph)
- verify_four_weight.cpp `83a776d5331ecee0e4ddb6ccf14eea3f` (05:31:04,
  main box Q in [.75,.84375])
- verify_four_gain.cpp `a05ae633f47a0a31af2fdd663d1efd50`,
  verify_four_flow.cpp `5163a40b35f16d3c73a8947da30c931b` (05:16:10)
- verify_quad.cpp unchanged (04:04:08); WEIGHTED_PENALTY.md re-read at
  its 05:32:35 version (core bound unchanged; new shared-maximum section
  does not affect PREFIX_FLOW §3).

Method: line-by-line diff of the four checkers, analytical verification
of every new inequality and every interval-arithmetic direction, plus
compile and timed runs (results below). No long run was needed; the
weight checker finishes in seconds.

## Diff inventory (verify_quad.cpp -> verify_four_weight.cpp)

1. K: 91/20 -> 568/125 (L=K+1 follows).
2. G: `z+ratio*(gap+4*A*a*a/39)` -> `z+ratio*gap+4*A*sq(a)*a/(64*R+39*a)`.
3. New first-level block (atanh log bound) inserted after the shift
   loop, before the `W=I(W.l)` freeze.
4. Refinement-loop E gains the prefix charge
   (`roomPrefix`/`fraction`/`liveNeed`, minus `fraction*liveNeed/K`).
5. main box Q: [.734375,.75] -> [.75,.84375].

verify_four_gain.cpp = quad + (1)+(2)+(5 with [.75,.8125]);
verify_four_flow.cpp = gain + (4) (Q [.8125,.828125]);
verify_four_weight.cpp = flow + (3) (Q [.75,.84375]). This matches
PREFIX_FLOW.md's description of the three checkers.

## Findings

### F1. Symmetric gain (PREFIX_FLOW §1) — verified, no objection

- n=4 arithmetic checks out exactly: FINITE_GAIN gives c_4=4/39 and
  D_4=binom(4,3)/4^3=1/16, so A c_4 D_4 a^3/(R c_4+D_4 a)
  = 4Aa^3/(64R+39a), matching both the note and the code.
- Derivation structure is sound: first terms use p_i/(R+p_i) <= a/(R+a)
  (increasing in p) and sum A a_i(1-y_i/A) = Delta, giving a*Delta/(R+a);
  the J terms are bounded by applying FINITE_GAIN (Jensen on x/(R+x),
  U<=c_N S^2, V<=D_N S^3, both partials nonnegative) to the live hazards
  with sum <= a.
- R=Qb/A is deliberately the smaller parameter: the true denominator
  parameter (b-mu)/A >= Qb/A (since mu <= (1-Q)b), so bounding with
  R=Qb/A is conservative. The note states this explicitly and correctly.
- Interval directions in the code are all correct for an UPPER bound on
  G (G is used on the RHS of done() and inside liveNeed): upper z, upper
  a and lower R in ratio=a/(R+a) (increasing in a, decreasing in R),
  upper A, upper a^3, lower 64R+39a in the cubic term.
- The new G is strictly tighter than quad's: 4Aa^3/(64R+39a) <=
  4Aa^3/(39R+39a) = quad's second term, since R >= 0.
- K=568/125=4.544 is a valid upper bound on kappa: UNIFORM_REVIEW.md:71
  and breaker/witnesses_k8_9_10.json give the k=8 witness enclosure
  [45436146362329341/10^16, 45436146362329342/10^16) =
  [4.5436146362329341, 4.5436146362329342) < 4.544 < 4.55=91/20.
  Smaller K strengthens every rejection (K appears on RHS of done()
  and in denominators where K.h is used); all K directions in the new
  code (liveNeed, fraction*liveNeed/K) use K.h where an upper K is
  needed. "Decreasing benchmark" is accurate.

### F2. Prefix charge unfolding (PREFIX_FLOW §2) — verified, no objection

I re-derived the chain independently:

- Per-node inequality Q(min(v,c)-h_0) >= eta(L_v-Qh):
  - v<c: L_v=Qv, so RHS = eta*Q(v-h) <= Q(v-h) <= Q(v-h_0) since
    h_0<=h and eta<=1. OK.
  - v>=c: L_v<=B, so eta(L_v-Qh) <= eta(B-Qh) = eta(B-Qh_0)+eta*Q(h_0-h)
    <= Q(c_0-h_0)_+ + 0 <= Q(c-h_0), using eta <= Q(c_0-h_0)_+/(B-Qh_0)
    and h_0<=h. In the eta=1 branch, Q(c_0-h_0)_+ >= B-Qh_0 forces
    B <= Qc_0 <= Qc (or B <= Qh_0 < Qc), giving B-Qh <= Q(c-h) <=
    Q(c-h_0). OK. Denominator positivity B-Qh_0 >= Q(b-h) > 0 uses
    B>=Qb (mu<=(1-Q)b) and b>h, as the note states.
- Assembly: X := Q*Sum w(v-c)_+ = Q*Sum wv - Q*Sum w*min(v,c)
  <= z - QcW - Q*Sum_prefix w*min(v,c) (using Q*Sum_all wv <= z, from
  INACTIVE_MASS's Sum w(v-h) <= z/Q - hH; live nodes have min(v,c)=c).
  Summing the per-node inequality over prefix nodes gives
  Q*Sum_prefix w*min(v,c) >= Qh_0*W_prefix + eta*U/K (subtree unfolding
  = K*Sum w(L_v-Qh) >= U, nonnegative summands allow restricting to the
  live-parent subtrees). Hence X <= z - QcW - Qh_0*W_prefix - eta*U/K
  <= E_0, the last step since E_0 - derived = QW(c-h_0-(c_0-h_0)_+) >= 0.
- Code directions (the crux) all verified for E.h >= X_true:
  - h_0 = h.l (lower h) and c_0 = first.l (lower c): both make the
    subtracted moment smaller, hence E larger — safe; and the note's
    proof only needs h_0<=h, c_0<=c. "Use of h lower" is correct.
  - fraction.l <= eta_true: numerator Q.l*(c_0-h_0)_+ <= true, denominator
    roomPrefix.h = B.h - Q.l*h.l >= B_true - Q_true*h_0; min with 1
    preserves the order (fraction.l=1 implies eta_true=1).
  - liveNeed.l <= U_true: C.l, (d0+mu).l, W.l are lower bounds and
    K.h*G.h >= K*G_true (G is a valid upper bound per F1).
  - E.h subtracts only fraction.l*liveNeed.l/K.h (the smallest
    possible charge), so E.h >= E_0(true values) >= X_true.
  - roomPrefix.h<=0 rejection is sound: feasible implies
    B-Qh >= Q(b-h) > 0 and roomPrefix.h >= B_true - Q_true*h_true.
- No double counting: E uses only liveNeed (prefix edges out of live
  nodes, CHARGED_WEIGHT's first J bound); J (all prefix edges) is used
  only in the separate H >= W+J/(B*nb) update. The note's warning about
  internal prefix edges is respected by the code.
- The charged E is used only inside the first-price tests (E.h>0,
  rat, rho, and the two root-based `first` updates). Those tests need
  only an upper bound on X in the denominator; I verified rat.l <= r_X
  <= (h/c)(1-h/c) <= 1/4, rho.l <= rho_X < 1, and both root updates
  remain lower bounds on c. Replacing E by the charged E_0 is valid
  exactly because X <= E_0; E_0 <= E is not needed anywhere.

### F3. Scaled WEIGHTED_PENALTY first-level bound (§3) — verified, no objection

- Term-by-term scaling from WEIGHTED_PENALTY under normalization by A
  checks out: I is invariant; (1+M) -> (A+M)/A un-normalizes to
  s^3/[3M^2(A+M)] and s^2/[2M(A+M)] exactly as written; the
  [s^2/2-(S-a)]/M^2 term becomes [s^2/2-A*Delta]/M^2, which is exactly
  why the condition s^2 >= 2A*Delta is imposed (it lets the note drop
  that term); the deeper (G-a)/(R+1+L) term is dropped, valid since
  nonnegative, and DEEP_WEIGHT charges deeper nodes separately.
  2n with n=4 gives the code's /8. Units are consistent (W, W_0, H are
  normalized weights; z, B, M, A, Delta in F units), matching the
  inherited DEEP_WEIGHT product bound in the same code.
- Code block implements the note's formula exactly, and every direction
  was verified for a valid LOWER bound on W_0:
  - s_0 = hi(sqrt((2A*gap).h)) satisfies s_0^2 >= 2A*Delta pointwise;
    shift.h < Z.l plus the inherited necessary condition C <= (K+1)z
    (LIVE_BLOCK.md:24) gives s_0 <= z at every feasible point, so s_0
    is an admissible choice and W_0 >= F(s_0) holds pointwise.
  - F is decreasing in B (all terms decrease in M=B+s; the log is
    log(1+(z-s)/M)), so upper B (base=(b-mu).h) is safe, as the note
    claims; F is increasing in z, so lower z (Z) is safe; A is handled
    by interval inclusion.
  - The log uses log(1+x)=2*atanh(x/(2+x)) truncated after four positive
    terms (v, v^3/3, v^5/5, v^7/7) — a valid lower bound since x>0
    (guaranteed by shift.h<Z.l); v.l>0 so the polynomial lower end is
    ordered correctly.
  - Full chain verified: code lower end <= F(s_0, B_upper, A_true,
    z_lower) <= F(s_0, B_true, A_true, z_true) <= W_0,true.
- Placement is correct: the block runs before `W=I(W.l); I W0=W;`, so
  the new bound is frozen into W0. All bounds merged into W before the
  freeze are first-level bounds (the note says "Only the first level is
  counted"), which is exactly what DEEP_WEIGHT's refinement
  W >= W0 + deficit/(K*deep) requires; a first-level lower bound is
  also valid for total W since total >= first level.

### F4. Inherited conditions re-checked

- Z=max(z.l,(C/L).l) is used as lower z by the new block (in x=(Z-shift)/M
  and the guard shift.h<Z.l). Its validity rests on the necessary
  condition C <= (K+1)z, which is documented at LIVE_BLOCK.md:24
  ("C<=(K+1)z"). The new block adds no new exposure beyond quad's
  existing uses of Z.
- p, b, Delta ranges and interval primitives are identical across all
  four checkers, as the note states.

## Empirical verification (this review ran these)

- All four checkers compile clean with the flags on their first lines
  (clang++ -std=c++17 -O3 -ffp-contract=off).
- verify_four_weight: `PASS 8095643` in 12.7 s — exactly the note's
  claimed count on 3/4<=Q<=27/32 (main box [.75,.84375]). Confirmed.
- Extension to 55/64 (sed-modified copy in /tmp, repo untouched):
  exits 1 with `unresolved` at
  (0.1020138711, 0.8593741655, 0.0686202943, 0.0233750343) after 80 s,
  matching the note's width-guard point (.102014,.859374,.068620,.023375)
  to all printed digits. Confirmed.
- verify_four_gain and verify_four_flow did NOT terminate within
  300 s / 280 s respectively (killed; no PASS, no unresolved exit).
  The note claims no result for them ("optional experiments,
  unnecessary for this conclusion"), so there is no contradiction, but
  see O4.

## Objections and clarification requests

- O1 (documentation gap, not a soundness objection): §2's proof uses
  "For v<c, L_v=Qv, and for v>=c, L_v<=B" on prefix nodes. The first is
  asserted in the note (consistent with FINITE_GAIN's clarification that
  at c=c_1 the only positive contribution to E(c) is qc); the second
  rests on GEOMETRIC_WEIGHT's convexity bound L_{c_j}<=(c_j/b)(b-mu)
  (quoted in QUADRATIC.md) extended to all v in [c,b]. Both are
  inherited rather than derived in this note. Recommend one sentence
  citing the source of each, since the per-node inequality is the
  load-bearing step of the charge.
- O2 (phrasing could invite a wrong justification): §3 says "The
  implementation uses upper B, upper s from the square root, lower z".
  Upper B and lower z are justified by monotonicity of F, but F is NOT
  monotone in s; upper s is valid only because s_0 is an admissible
  choice pointwise (s_0^2>=2A*Delta everywhere, s_0<=z at feasible
  points via the guard plus C<=(K+1)z), and the bound holds for every
  admissible s. The code is correct as written (I verified the full
  chain); the note should say "admissible s" rather than imply a
  monotonicity argument in s.
- O3 (wording nit): "Together with QUADRATIC this forces Q>27/32"
  strictly also needs GEOMETRIC_WEIGHT, CHARGED_WEIGHT and DEEP_WEIGHT
  for the lower bands (11/16 -> 23/32 -> 47/64 -> 3/4). "Under the
  inherited hypotheses" covers this, but the sentence alone could
  mislead.
- O4 (observation): the gain and flow checkers do not terminate in
  reasonable time on their boxes (both still running at ~5 min when
  killed), while the combined weight checker passes in 12.7 s on a
  larger Q range. This is consistent with the note's framing, but if
  those two files are kept, their expected outcome (width guard vs
  pass) should be recorded so future readers do not wait on them.
- O5 (process note): the reviewed files changed during the review
  (PREFIX_FLOW.md, verify_four_weight.cpp, WEIGHTED_PENALTY.md all
  modified between 05:25 and 05:32). The md5s above pin what was
  reviewed; if any of them changed since, the corresponding findings
  should be re-checked.

## Verdict

No soundness objection. The prefix charge unfolding, the use of lower
h (h_0=h.l) and lower c (c_0=first.l), the scaled WEIGHTED_PENALTY
bound, and all gain/interval directions in verify_four_weight.cpp are
correct as analyzed, and the note's empirical claims (PASS 8095643 on
3/4<=Q<=27/32; width guard near (.102014,.859374,.068620,.023375) at
55/64) reproduce exactly. Objections O1-O5 are documentation and
process items only.
