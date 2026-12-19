# Review of PARENT_FLOW.md, PREFIX_BUDGET.md, verify_five_budget.cpp (relative to verify_five_pair.cpp)

Independent audit. Checker: mistral-5-0-flash (review sub-agent). No git operations.

## Scope and versions reviewed

| File | md5 |
|---|---|
| PARENT_FLOW.md | d5a6dc43ce0541b4e3cda83750ac4b30 |
| PREFIX_BUDGET.md | 54a6dfff46abdca615e64c6abc745ccc |
| verify_five_budget.cpp | cf390fe0e6fd80224f17d5bd6ec624c7 |
| verify_five_pair.cpp | 42cd174b67e62d7080e5fb3a69d1432e |
| verify_five_child.cpp (declared live source) | ff79944a44b80b90a832e4a40b16348c |
| verify_five_variance.cpp (lineage) | f8a2947146f95fd9596f02b69f0797a0 |

Method: line-by-line diff, independent re-derivation of every new inequality,
interval-direction check of every new line, denominator inventory, coverage
chain check, and compile+run replay of the final budget checker only (per
scope). The exploratory checkers named in the notes (verify_five_parent.cpp,
verify_five_child.cpp, verify_five_variance.cpp) were not replayed.

## Diff inventory

verify_five_budget.cpp vs verify_five_pair.cpp — exactly five code changes
plus the main box:

1. New `minY`/`cap` H-update (PARENT_FLOW §1: H[b−(1−Q)c] ≥ QbW+(1−Q)Y).
2. New `alpha` block (PARENT_FLOW §2: H ≥ W/(1−d₀/(B−d₀/2))).
3. New `unit` H-update (PREFIX_BUDGET's main bound
   H ≥ W+(C+dW−KG⁺)₊/[K(B/(1+α/2)−Qh)]).
4. `loss` price capped by `ceiling = min(b.h, K·E.h·(1+root)/(2C(1+H)))`
   (pair used `b.h` only).
5. `y` variance correction with `alpha` (SEPARATION between-group term).
6. main box Q: [.75,.765625] → [.765625,.796875], i.e. [3/4,49/64] →
   [49/64,51/64]. p, b, gap boxes unchanged.

Lineage: pair → child adds (1) and (2) (with the α ratio inline); child →
variance adds the α variable, (4), (5); variance → budget adds (3). So
budget = pair + all of PARENT_FLOW + the SEPARATION-style variance terms +
the PREFIX_BUDGET bound. Every change vs pair is documented in
PARENT_FLOW.md or PREFIX_BUDGET.md, and the diff child→budget is pure
additions plus the value-identical α extraction — no inherited condition of
the declared live source is dropped or weakened.

## Findings

### F1. PARENT_FLOW §1 — verified

- D ≥ (1−Q)Y−[μ−(1−Q)c]H: the per-rank step (v−c_i)₊ ≥ (v−c)−(c_i−c)
  summed over positive ranks (total mass (1−Q)F, since every i≥1 has
  F_i > q) gives the per-parent bound; the final step Σ_J w ≤ H requires
  the bracket μ−(1−Q)c ≥ 0, which holds because μ is the F_l-weighted mean
  of costs all ≥ c₁ and F = F_l, so μ ≥ c ≥ (1−Q)c. Verified.
- B(H−W) ≥ D: child weight = w_p·g/L_ch with L_ch ≤ B (CHARGED_WEIGHT:
  "Each retained prefix child has L_v ≤ b−μ"); summing over edges gives
  H−W ≥ D/B. Verified.
- H[b−(1−Q)c] ≥ QbW+(1−Q)Y: algebra re-derived from the two inequalities
  above with B = b−μ and B ≥ Qb (μ ≤ (1−Q)c_l per LIVE_BLOCK). Verified.
- Code (minY/cap block): numerator lower end Q.l·b.l·W.l+(1−Q).l·minY.l
  with minY.l ≤ Y_true (KQY ≥ 4hC(1+H), CONTACT_MEAN); denominator
  cap.h = b.h−(1−Q).l·first.l ≥ b_true−(1−Q_true)·c_true. Division guarded
  by `cap.h<=0`. Directions correct for a lower bound on H. The cap.h ≤ 0
  rejection is sound because b−(1−Q)c ≥ Qb > 0 in feasible configurations.

### F2. Missing bid denominator check — one unjustified step

Denominator inventory of the new code, each checked against its source:

| Code denominator | Source formula | Bid/cost terms |
|---|---|---|
| cap = b−(1−Q)·first | b−(1−Q)c (PARENT_FLOW §1) | b present, c via first.l |
| room = B−gain/2 | B−d₀/l with l=2 (PARENT_FLOW §2) | B = b−μ present |
| unit = B/(1+alpha/2)−Q·h | B/(1+α/2)−Qh (PREFIX_BUDGET) | B present |
| ceiling = min(b.h, K·E.h(1+root)/(2C(1+H))) | min(b, upper root) (QUADRATIC) | b present |
| roomPrefix = B−Q·h (inherited) | B−Qh₀ (PREFIX_FLOW) | B present |

No code denominator is missing its bid term relative to the notes.

The one place a bid-dependent term could be missing is the source of
`room`/`unit` themselves: PARENT_FLOW §2's "the selected child denominator
is at most B−g_i". Re-derivation: the child's denominator is L_T = E(T)/F
at the cutoff T (w_ch = w_p·g/L_ch per GEOMETRIC_WEIGHT's
w_child·L_child·n_child form), so the bound needs E(b)−E(T) ≥ f_i(v−c_i).
The note derives E(c_i)−E(P) ≥ F_r(c_i−P) ≥ (F_i−F_r)(v−c_i) ≥ f_i(v−c_i)
(the middle inequality is equivalent to F_r(v−P) ≥ F_i(v−c_i), an
optimality statement; the last step uses r ≤ i−1). To conclude
E(b)−E(T) ≥ E(c_i)−E(P) one needs T ≤ P (cutoff at most the winning
price) together with c_i ≤ b. "Passing to the cutoff by continuity and
using monotonicity" does not establish T ≤ P. If the reserve is set to the
cutoff and the winning bid must meet it, T ≤ P is automatic — but the note
does not say this. If T ≤ P can fail, the denominator bound B−g_i is
missing a P-dependent correction, and both `room = B−gain/2` and
PREFIX_BUDGET's X ≥ D*/(B−D*/(lH)) inherit the error. See O1.

### F3. Convexity and padding steps — verified, two closable gaps

- φ(g) = g/(B−g) is convex on [0,B) (φ'' = 2B/(B−g)³ > 0). Padding the
  edge list with zeros to mass lH is valid because each parent carries at
  most l prefix edges (one per inactive rank), so Σ_edges w_p ≤
  l·Σ_parents w_p ≤ lH, and φ(0) = 0 leaves the sum unchanged. Neither
  note justifies the mass bound; one sentence would close it.
- The rearrangement X ≥ D*/(B−D*/(lH)) ⟹ D* ≤ XB/(1+X/(lH)) needs
  B−D*/(lH) > 0. This holds since D* ≤ B·X (every prefix node has
  L_v ≤ B) gives B−D*/(lH) ≥ B(1−X/(lH)) ≥ B(1−1/l) > 0 for l ≥ 2 (and
  ≥ B·W/H > 0 for l = 1). Not spelled out in either note; closable.
- B−d₀/l > d₀ (PARENT_FLOW): re-derived from X < H (W > 0) and
  X ≥ D/(B−D/(lH)): D(1+1/l) < HB ⟹ d₀ ≤ D/H < Bl/(l+1) ⟹
  B−d₀/l > d₀. Verified (uses the sign point above).

### F4. d₀ and the α bound — verified

- d₀ = (1−Q)[4hC(1+1/U)/(KQ)−(b−c)]₊ lower-bounds D/H: from
  D/H ≥ (1−Q)m−[μ−(1−Q)c] with m = Y/H ≥ 4hC(1+1/H)/(KQ) ≥
  4hC(1+1/U)/(KQ) (U an upper H) and (1−Q)b−μ ≥ 0. Verified.
- Code `gain = pos((1−Q)(rate−pos(b−first)))`: rate.l ≤
  4hC(1+1/U)/(KQ) (hu.h ≥ H_true via CONTACT_MEAN's
  H ≤ (Kz−4hC)/(4hC+KQh); numerator/denominator directions checked),
  pos(b−first).h ≥ b_true−c_true. So gain.l ≤ d₀_true. "Lower first cost
  and upper b in the subtracted gap" matches the code.
- α := d₀/(B−d₀/2) ≤ X/H: from H ≥ W/(1−d₀/(B−d₀/l)) ⟹ W/H ≤
  1−d₀/(B−d₀/l) ⟹ X/H ≥ d₀/(B−d₀/l). Verified; the note's phrasing is
  terse but the direction is correct (see O5).
- Code `alpha = gain.l/room.h` ≤ d₀_true/(B_true−d₀_true/2) since
  room.h = (b−μ).h−gain.l/2 ≥ B_true−d₀_true/2. The guard
  `room.h<=gain.l → reject` is sound: it implies B_true ≤ 1.5·gain.l ≤
  1.5·d₀_true, contradicting the necessary B−d₀/2 > d₀. It also keeps
  α < 1, so the W/(1−α) division cannot abort. H ≥ W.l/(1−alpha) is a
  valid lower bound (W/(1−x) increasing in x; alpha ≤ β_true).

### F5. PREFIX_BUDGET main inequality — verified structurally

- D* = Σ_{retained prefix edges} w_p·g = Σ_{prefix nodes} w_v·L_v, because
  every prefix node has exactly one incoming retained edge and
  w_ch = w_p·g/L_ch.
- U/K = Σ_{live-rooted prefix subtrees} Σ w_v(L_v−Qh) (PREFIX_FLOW
  unfolding; nonnegative summands). With the high root edge-free
  (INACTIVE_BYPASS discarded case), all prefix nodes lie in live-rooted
  subtrees and U/K = D*−QhX exactly. Even if the high root had a retained
  prefix edge, the inequality U/K ≤ D*−QhX would survive (extra subtrees
  contribute nonnegative score), so the load-bearing step is robust to
  that assumption.
- X ≥ D*/(B−D*/(lH)) by F3; rearranged (sign verified in F3)
  D* ≤ XB/(1+X/(lH)); hence U/K ≤ X[B/(1+X/(lH))−Qh]. Verified.

### F6. α substitution and the unit update — verified

- The bracket is decreasing in X/H and α ≤ X/H, so
  U/K ≤ X[B/(1+α/2)−Qh]. With liveNeed.l ≤ U_true (PREFIX_FLOW:
  U ≥ (C+dW−KG⁺)₊; G a valid upper bound) and unit.h ≥ unit_true
  (B degenerate at (b−μ).h ≥ B_true; alpha degenerate at a lower bound;
  (Q·h).l ≤ Q_true·h_true), the code's
  H ≥ W.l+liveNeed.l/(K·unit.h) is a valid lower bound on H. Using a
  smaller α than the note's is conservative (larger unit, weaker bound).
- No double counting: the E charge (−fraction·liveNeed/K) bounds the
  excess moment QΣw(v−c)₊ (PREFIX_FLOW's X), while the unit update bounds
  the prefix weight H−W (PREFIX_BUDGET's X) — different quantities, both
  valid simultaneously. J (all prefix edges) is used only in
  H ≥ W+J/(B·nb); liveNeed (live-parent edges) only in E and unit —
  matching CHARGED_WEIGHT's and PREFIX_FLOW's separation of the two.
- The new H-updates only raise lower bounds that remain ≤ H_true, so the
  inherited requirement E.h ≥ X_excess,true (verified in
  PREFIX_FLOW_REVIEW.md) is preserved: the subtracted moment
  h.l·H.l+pos(first.l−h.l)·W.l stays ≤ the true moment
  (h₀(H−W)+c₀W ≤ h(H−W)+cW with H ≥ W), and interval arithmetic takes the
  smallest possible charge for E.h.

### F7. Bracket strict positivity — justification incomplete as written

PREFIX_BUDGET.md: "X>0 follows from INACTIVE_BYPASS, so the bracket is
positive." X > 0 alone gives only bracket ≥ 0 (via U ≥ 0 and
D* ≤ XB/(1+X/(lH))); strict positivity needs U > 0, i.e. D* > QhX. The
code rejects unconditionally on `unit.h<=0`, which is sound only if
unit_true > 0 in every feasible configuration. The missing chain is
closable: (i) every retained prefix child sits at a selected value > h
(LIVE_BLOCK minimum-value argument), and L_v = Qv below c with L
increasing and L_c = Qc > Qh, so every prefix node has L_v−Qh > 0
strictly; (ii) the high root has no retained prefix edge, so X > 0 forces
U > 0; (iii) then D* > QhX and bracket > 0, and since the code's
α ≤ X/H, unit_true ≥ bracket > 0. See O2.

### F8. ceiling, loss, and the y correction (new vs pair) — verified

- rat.l ≤ r_X,true where r_X = hC(1+H)/(K·X_excess), because
  E.h ≥ X_excess,true (F6). The lower-root update
  first ≥ 2h/(1+root) is valid with r_X (r_X ≤ (h/c)(1−h/c) from
  cC(1+H) ≤ K(1−h/c)·X_excess, QUADRATIC/CHARGED_WEIGHT).
- ceiling.h ≥ c_true: the second argument's upper end ≥
  K·X_excess(1+√(1−4r_X))/(2C(1+H)) ≥ the QUADRATIC upper root ≥ c_true
  (E.h ≥ X_excess,true; root.h ≥ √(1−4r_X,true); C.l, (1+H).l lower);
  min with b.h ≥ c_true preserves it.
- loss.h ≥ (c−T̄)_true needs the r_X variant of CONTACT_MEAN's
  c−T̄ ≤ c(1−2√r). CONTACT_MEAN states it for r_E = hC(1+H)/(KE); the
  r_X variant follows from the same Jensen step since QY ≤ X_excess
  (J's parents have v > c) and 1−hc/T̄² > 0 is forced by
  cC(1+H) > 0. Closable but undocumented — see O3.
- y correction: SEPARATION's ȳ ≥ m+α(m−b+c)₊²/((1−α)m) re-derived
  (between-group variance = α(m−m₀)²/(1−α) using m₁ = (m−αm₀)/(1−α);
  m₀ ≤ b−c on prefix children). Code directions verified: y.l ≤ m_true
  (y.l ≤ 4hC(1+1/H)/(KQ) ≤ Y/H), alpha ≤ X/H = SEPARATION's α,
  pos(y−b+first).l ≤ (m−b+c)₊, and the expression increases in m and α
  and decreases in s = b−c, so the evaluated lower end is ≤ ȳ_true. The
  corrected y.l ≤ ȳ_true keeps u = [1−Q−Q·loss/y]₊ a valid lower bound
  and the (first+u·y).l > b.h rejection sound. Division by ((1−α)·y) is
  guarded (α < 1 by the room guard; y.l > 0 checked).
- All new divisions (I(cap.h), I(room.h), I(unit.h), I(hu.h), I(y.l),
  (1−alpha)·y) are preceded by positivity guards; no abort path is
  reachable on feasible boxes.

### F9. All prefix gains vs the live source — verified

Every prefix-gain term in verify_five_budget.cpp traces to a note, and
every term of the declared live source verify_five_child.cpp is preserved
verbatim:

| Term | Meaning | Source |
|---|---|---|
| J | all prefix edges, lower bound | CHARGED_WEIGHT |
| liveNeed | live-parent prefix edges (C+dW−KG⁺)₊ | PREFIX_FLOW / CHARGED_WEIGHT |
| minY | KQY ≥ 4hC(1+H) | CONTACT_MEAN |
| gain/rate/room | d₀ lower bound and B−d₀/2 | PARENT_FLOW §2 + CONTACT_MEAN |
| alpha | d₀/(B−d₀/2) ≤ X/H | PARENT_FLOW |
| unit | B/(1+α/2)−Qh | PREFIX_BUDGET (new) |
| ceiling | min(b, QUADRATIC upper root) | QUADRATIC / SEPARATION |
| y correction | SEPARATION between-group term | SEPARATION |

The only strengthened inherited line is `loss` (b.h → ceiling), documented
in PREFIX_BUDGET.md ("the smaller of b and the upper root of the
QUADRATIC test, as in SEPARATION").

## Coverage

| Checker | Q interval | Status |
|---|---|---|
| SEPARATION (verify_separation.py) | Q ≤ 117/200 = 0.585 | documented PASS 22519 + 28023 |
| verify_five_general.cpp | [37/64, 3/4] = [0.578125, 0.75] | PASS 3726085 (reproduced in FIVE_CONTACT_REVIEW.md) |
| verify_five_pair.cpp | [3/4, 49/64] = [0.75, 0.765625] | PASS 9007563 (reproduced in FIVE_CONTACT_REVIEW.md) |
| verify_five_budget.cpp | [49/64, 51/64] = [0.765625, 0.796875] | PASS 4774581 (reproduced here) |

The union is (−∞, 51/64] with no gap: 37/64 < 117/200 (overlap), and
3/4 and 49/64 abut exactly. All four checkers share the p, b, Δ boxes
[.03125,.25] × [0,.296875] × [0,1]; the derived feasible ranges
p ∈ (1/32, 1/5), b < 29/100 < 19/64, Δ ≤ 5p < 1 are contained (the same
containment was verified in FIVE_CONTACT_REVIEW.md). The l=2 hypothesis is
automatic at k=8 with five live ranks (JOINT_GAIN: seven positive costs,
l ≤ 2; WEIGHTED_PENALTY excludes l=1; inactivity gives l ≥ 1). The
conclusion Q > 51/64 for an inactive eight-cost attaining seller with
exactly five live ranks follows, matching PREFIX_BUDGET.md's claim.
PARENT_FLOW.md's "This local test does not certify the full band" (about
verify_five_child.cpp's one-call box) is accurate and correctly scoped.

## Replay (final budget checker only, per scope)

Compiled with the flags on its first line
(clang++ -std=c++17 -O3 -ffp-contract=off, Apple clang 21.0.0), binary
written to /tmp, repo untouched. Output: `PASS 4774581`, exit code 0, no
unresolved boxes, width guard not hit. Matches PREFIX_BUDGET.md exactly.
verify_five_pair.cpp and verify_five_general.cpp were not replayed here
(out of scope; both were reproduced in FIVE_CONTACT_REVIEW.md); the
exploratory checkers named in the notes were not replayed.

## Objections

- **O1 (load-bearing documentation gap; the "missing bid denominator"
  check).** PARENT_FLOW §2's denominator bound B−g_i eliminates the
  winning price P via "passing to the cutoff by continuity and using
  monotonicity" without establishing T ≤ P (cutoff at most winning
  price). This is the one place a bid-dependent denominator term could be
  missing; both `room = B−gain/2` and PREFIX_BUDGET's convexity step
  inherit it. Request: state why T ≤ P (e.g. the reserve is the cutoff
  and the winning bid must meet it), or derive the bound without it.
- **O2 (documentation gap with a soundness consequence if unclosable).**
  The strict positivity of the bracket B/(1+X/(lH))−Qh is asserted from
  X > 0 alone; the needed chain (every prefix node has L_v > Qh strictly;
  the high root is edge-free; hence U > 0 when X > 0) is missing. The
  unconditional `if(unit.h<=0)return true;` is sound only under that
  chain. Request: document the chain (F7), or gate the rejection on
  liveNeed.l > 0 and skip the update otherwise (sound because
  liveNeed.l > 0 ⟹ U > 0 ⟹ unit_true > 0, and vacuous when
  liveNeed.l = 0 since the update then adds 0; the skip also avoids the
  division abort).
- **O3 (documentation).** The cutoff-loss bound c−T̄ ≤ c(1−2√r) is stated
  in CONTACT_MEAN for r_E = hC(1+H)/(KE), but the code's rat lower-bounds
  r_X = hC(1+H)/(K·X_excess) ≥ r_E; the r_X variant is what the code
  needs (for loss, and for the QUADRATIC upper root inside ceiling). It is
  closable (QY ≤ X_excess; 1−hc/T̄² > 0 forced by positivity) but is
  stated nowhere. Request: one sentence naming which r each bound uses.
- **O4 (minor).** The convexity padding mass lH (Σ_edges w_p ≤ lH) and
  the sign B−D*/(lH) > 0 are used in both notes without justification;
  both closable in one sentence each (F3).
- **O5 (minor wording).** PREFIX_BUDGET's "use the bound α≤X/H from
  PARENT_FLOW, namely d₀/(B−d₀/2)" can be misread as an upper bound on
  X/H; it is a lower bound. The formula that follows uses it correctly.
- **O6 (scope note).** The notes' empirical claims about the exploratory
  checkers (width guard near Q=.806640 for verify_five_parent.cpp; the
  one-call rejection box for verify_five_child.cpp; the variance width
  guard at Q≈.808460) were not replayed per the review scope. They are
  consistent with the file lineage and box ranges but remain unverified
  by this review.

## Verdict

No confirmed soundness defect in verify_five_budget.cpp relative to
verify_five_pair.cpp: all five code changes are documented in the notes,
every new interval direction checks out, all prefix-gain terms match the
live source with no double counting, coverage is gap-free through 51/64,
and the final checker replays to the documented PASS 4774581. Two
documentation gaps sit on load-bearing steps — the bid-elimination in the
B−g_i denominator bound (O1) and the strict positivity of the unit
bracket (O2) — and should be closed before the result is treated as fully
certified; both appear closable with the arguments sketched in F2 and F7.
