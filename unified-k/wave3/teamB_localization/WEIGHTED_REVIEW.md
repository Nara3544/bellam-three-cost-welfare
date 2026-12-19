# WEIGHTED_REVIEW.md — independent audit of WEIGHTED_PENALTY.md and verify_weighted.cpp

## Scope and versions

Reviewed, as the review sub-agent for the weighted-penalty upgrade of the
central-interval check at k=8 (N = k−2 = 6 suffix ranks), the analytic
correction, tie term, deep term, interval directions and k=8 conclusion of
[WEIGHTED_PENALTY.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/WEIGHTED_PENALTY.md)
and [verify_weighted.cpp](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_weighted.cpp)
against [FINITE_GAIN.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/FINITE_GAIN.md)
and [SHARED_RECORD.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/SHARED_RECORD.md),
with the predecessor checkers verify_tied.cpp / verify_shared.cpp and the cited
notes STRICT_RECORD, INACTIVE_STATIONARY, INACTIVE_BYPASS, DEEP_WEIGHT,
RECORD_CAP, FIRST_GLOBAL, HAZARD_ROWS, TERMINAL_GLOBAL, UNIFORM_REVIEW and
SHARED_REVIEW as context.

- `WEIGHTED_PENALTY.md` SHA-256 `f0f3005d5d54769686e877239288b1932d92232a3528921cdd652d01e5339a08` (2338 bytes, mtime 05:14).
- `verify_weighted.cpp` SHA-256 `005135d3c9c93d36059f58867bfbb49ae3e579a84e04bfc7e867df92982f7c50` (5024 bytes, mtime 05:12).
- `FINITE_GAIN.md` SHA-256 `62191c7096cacb5e2b0c9c0ea4943888a8ce74a71c91bdfd5d03be8de7d8c78e` (3823 bytes, mtime 05:25; see the mid-review note below).
- `SHARED_RECORD.md` SHA-256 `b69f46c6c7612c975174cc0f3e345e0e7bfb7bb0d2dd6ef9cc1ee937ec4bc902` (2955 bytes, mtime 04:39; unchanged since SHARED_REVIEW).
- `verify_tied.cpp` `89ac3c448f7397ddac91ff7d9cfcb3033b4847abe8104b7596072b5cb8db4a84`; `verify_shared.cpp` `ecbe656556a33d8bc7f30913c8328c3c26e0d75baa80f003efa9daf1e95781f2`; `verify_penalty.py` `dca9275662a1e69c4397d56df6f6814d905196b7f4f5b39aa42a3f9e14cd0dee`.

**Mid-review edit.** FINITE_GAIN.md changed during this review (3186 bytes at
05:09, read at the start, → 3823 bytes at 05:25). The change is a pure append of
a "Clarifications after independent review" section; the mathematical body
audited here is unchanged. The appendix (i) calls the λ cap a_lower/(N−1)
optional, (ii) identifies the cutoff argument with TERMINAL_GLOBAL's first
suffix-record block and states E(c)/(qx)=c/x=R, and (iii) acknowledges that
verify_tied.cpp hit its width guard and that the central interval is covered by
verify_weighted.cpp. WEIGHTED_PENALTY.md and verify_weighted.cpp did not change
during the review; the hashes above are the reviewed versions.

**Verdict: no blocking soundness objection found in the audited files.** Every
new analytic claim was re-derived independently (some symbolically, all
numerically), every new/changed interval direction in the checker was checked
against its one-sided role, and all five checker replays reproduced exactly,
including the two expected width-guard failures. One premise-coverage question
(§8, O1) is referred to the author: an experiment in this review shows the tie
term is load-bearing for the central PASS, so the conclusion's reliance on
FINITE_GAIN's tie premise should be confirmed explicitly.

## Replays (all executed this session, clang++ 21.0.0, flags as indicated on each file's first line)

| Run | Result | Doc claim | Match |
|---|---|---|---|
| `python3 -B verify_penalty.py` | `PASS 16384` | "16384 exact regression checks" | exact |
| `verify_shared.cpp` (outer intervals) | `PASS 1035406` (1.2 s) | SHARED_RECORD: PASS 1035406 | exact |
| `verify_weighted.cpp` (central) | `PASS 162769109` | "The central run returned PASS 162769109" | exact |
| `verify_tied.cpp` (central, predecessor) | exit 1, `0.3781418800 0.0388098452 0.0285337456 1.9221555889 1.2855377197 unresolved` | "hit its width guard at (.3781418800,.0388098452,.0285337456,1.9221555889,1.2855377197)" | exact, coordinate for coordinate |
| no-bonus variant of verify_weighted.cpp (this review's experiment, `bonus:=0`) | exit 1, `0.3777302802 0.0367028397 0.0248981640 1.9727369249 1.2983093262 unresolved` | — (new finding) | see §8 O1 |

Audit scripts were kept outside the project (/tmp/weighted_review_check.py and
inline heredocs); no project file other than this review was written.

## 1. Exact-deficit penalty and the new minorant f (analytic correction)

Claim: with x=R+P_i, d=1−y_i, the identity z_i·d/(1−d)=a_i−z_i holds exactly, so
the first-level weight is at least the left sum with widths z_i of
f(x)=min_{0≤d<1}[1/(x+d)+d/((1−d)M²)] minus (S−a)/M².

Re-derived. The conversion inequality is
z_i/(x+d) ≥ z_i·f(x) − z_i·d/((1−d)M²), because f(x) is the minimum over d and
evaluating the integrand at the actual d gives f(x) ≤ 1/(x+d)+d/((1−d)M²).
With z_i·d/(1−d)=a_i y_i(1−y_i)/y_i=a_i(1−y_i)=a_i−z_i (exact; y_i=0 gives z_i=0
and a zero-width term, harmless), the penalties sum to exactly Σ(a_i−z_i)/M² =
(S−a)/M². This is tighter than SHARED_RECORD's Σz_iδ_i ≤ S−a ≤ L−a in two ways:
the integrand's d/((1−d)M²) ≥ d/M² makes f_new ≥ f_old pointwise, and the
penalty is exact rather than upper-bounded. **Verified.**

Minimizer and closed forms. The integrand is convex in d (second derivative
2/(x+d)³+2/((1−d)³M²)>0); the critical point solves (x+d)²=(1−d)²M², giving
d*=(M−x)₊/(1+M) (always <1; ≥0 iff x≤M). Below M:
f=((1+M)²/(1+x)−1)/M²=(2M−x)/M²+(M−x)²/(M²(1+x)); above M the constrained
optimum is d=0 and f=1/x. All identities verified in exact rational arithmetic
on a 64×64 grid (4096 configurations) with 65-point d-grids plus neighborhoods
of d*; f_new−f_old=(M−x)²/(M²(1+x)) below M and 0 above, so the new minorant
dominates SHARED_RECORD's everywhere. **Verified.**

## 2. Cubic integral gain

Claim: the integral of f gains at least s³/[3M²(1+M)] relative to SHARED_RECORD
(for 0≤s≤a, M=R+s).

Re-derived exactly. The gap integrand is (M−x)²/(M²(1+x)) on [R,M] and 0 above;
with s≤a the range [R,M] lies inside the suffix. Substituting u=M−x, c=1+M:
∫_R^M (M−x)²/(M²(1+x))dx = (1/M²)[c²ln(c/(c−s))−cs−s²/2] = (c²/M²)·Σ_{k≥3}u^k/k
with u=s/c, since −ln(1−u)=Σu^k/k. All terms are positive, so the gap is
≥ (c²/M²)·u³/3 = s³/(3M²c) = s³/(3M²(1+M)), with the excess exactly
(c²/M²)Σ_{k≥4}u^k/k ≥ 0. **Proven symbolically** and confirmed at 60-digit
Decimal precision over 3000 random (R,s) (worst gap−bound = 0, attained at s=0).
The doc's hypothesis 0≤s≤a is exactly what is needed; the checker enforces it
via `shift.h < a.l`. **Verified.**

## 3. The g-function and the rectangle term

Claim: g=√(−f′) equals (1+M)/(M(1+x)) below M and 1/x above; it is nonincreasing
and continuous, so the left-rectangle argument applies; its integral gains at
least s²/[2M(1+M)] since g−1/M=(M−x)/(M(1+x)) below M.

Re-derived. −f′=(1+M)²/(M²(1+x)²) below M gives g=(1+M)/(M(1+x)); above M,
f=1/x gives g=1/x. Both sides equal 1/M at x=M (continuity), each piece is
decreasing, and across the kink g(x)≥1/M≥g(y) for x<M<y, so g is globally
nonincreasing — the hypothesis of SHARED_RECORD's rectangle argument
(per-rectangle error ≥(∫g)²/2, Cauchy aggregation to I²/(2N); vetted in
SHARED_REVIEW §4.3) holds for g_new. The integral gain:
I_new−I_old = ∫_0^s (s−p)/(M(1+R+p))dp = (1/M)[c·ln(c/(1+R))−s], and the claim
reduces to ln(1+v) ≥ (v+3v²/2)/(1+v)² with v=s/(1+R), which holds because both
sides vanish at v=0 with equal derivative and the derivative difference is
v²/(1+v)³ ≥ 0. **Proven symbolically**, 60-digit confirmed. The checker's
`length = integral + sq(shift)/(2*M*(1+M))` lower-bounds I_new (M.h in the
denominator, integral.l ≤ I_old — directions in §6). **Verified.**

## 4. Tie term

Claim: at a shared maximum, 1/R−f(R)=s²/[R(1+R)M²], the unused penalty for the
first rectangle is still (a₂−z₂)/M², λ≤min(1,s²/[R(1+R)]), and for N=6 on the
central interval the same completed square as FINITE_GAIN applies.

Identity. 1/x−f_new(x) = (M−x)²/(x(1+x)M²) exactly (numerator M²(1+x)−x((1+M)²−(1+x))
= (M−x)²); at x=R this is s²/(R(1+R)M²). **Verified** (also asserted by
verify_penalty.py). Note the cap tightens from FINITE_GAIN's s²/R precisely
because f_new(R) > f_old(R): the exact-rectangle gain 1/R−f(R) is smaller.

Improvement algebra. Replacing the first rectangle's z₂f_new(R) by the exact
z₂/R and adding back its unused penalty (a₂−z₂)/M² gives improvement·M² =
z₂s²/(R(1+R)) + (a₂−z₂) ≥ λa₂ for any 0≤λ≤min(1,s²/(R(1+R))), since
z₂λ+(a₂−z₂) = a₂−z₂(1−λ) ≥ a₂−a₂(1−λ) = λa₂ (z₂≤a₂, λ≤1). **Re-derived.**

Completed square (inherited from FINITE_GAIN, re-derived in full since that note
had no prior independent review). t ≥ −Σlog(1−a_i) ≥ −N·log(1−S/N)+D/2 by strong
convexity of −log(1−x) (second derivative ≥1), D=Σ(a_i−S/N)². Hence
S ≤ F(t−D/2) with F(τ)=N(1−e^{−τ/N}) concave; L−S ≥ [L−F(t)] + F′(t)·D/2 ≥
(9/10)(D/2) on the central interval (t/N ≤ (13/32)/6 = 13/192 < 1/10, so
exp(−t/N) ≥ 1−t/N > 9/10 and exp(t/N) < 10/9). Cauchy on the remaining N−1
deviations (which sum to −(a₂−S/N)) gives D ≥ (a₂−S/N)²·N/(N−1), so
L−S ≥ (9/20)(N/(N−1))(a₂−S/N)². Completing the square in w=a₂−S/N with
A=9N/(20(N−1)): L−S+λa₂ ≥ Aw²+λw+λS/N ≥ λS/N − λ²/(4A) =
λS/N − 5λ²(N−1)/(9N) ≥ λa/N − 5λ²(N−1)/(9N) (S≥a). Numerically confirmed over
40000 random feasible hazard configurations on the central interval (worst
margins +5.7e−3 and +7.6e−3). **Verified.**

Accounting interaction (important). The checker's `bonus` is NOT additive on top
of the note's displayed bound. The displayed bound keeps the bracket
[s²/2−(S−a)]/M²; the checker has no separate bracket term, and bonus is justified
by the chain bonus·M² = λa/N−5λ²(N−1)/(9N) ≤ L−S+λa₂ ≤ [s²/2−(S−a)]+λa₂, where
the last step uses the checker's shift choice s₀²=2(L.h−a.l) ≥ 2(L−a) ≥ 2(S−a),
so s²/2−(S−a) ≥ L−S. In other words the bonus REPLACES the bracket via L−S; a
reader who added bonus on top of the displayed bound with the bracket kept would
overcount (bonus·M² ≤ λa₂ alone is not established). The checker implements the
correct accounting; the note's presentation could mislead (§8 O2). The λ cap
a.l/(N−1) in the checker is optional (FINITE_GAIN's 05:25 appendix says so; it
keeps bonus ≥ 0); the note's tie paragraph omits it (§8 O3). Interval directions
of bonus: positive term uses λ.l·a.l, negative term λ.h², denominator M.h² — all
conservative; the chain runs with λ=λ.l ≤ min(1, s₀²/(R.h(1+R.h))) ≤
min(1, s₀²/(R(1+R))). **Verified.**

End-to-end numerics on random feasible suffix configurations (N=6, central t,
checker's s₀=√(2(L−a))): tie configuration with the checker-style bound
I+rect+bonus+extra — 14960 trials, worst margin +8.9e−4; tie with arbitrary
s∈(0,a] and the full tie bracket displayed — 40000 trials, worst +1.0e−4;
no-tie with the doc's displayed bound, arbitrary s — 40000 trials, worst
+4.9e−4; no-tie with checker's s and the bracket dropped — 14819 trials, worst
+6.6e−4. All pass. **Verified.**

## 5. Deep term

Claim: the final term (G−a)/(R+1+L) counts only deeper suffix weight; the first
level contributes a to G and every denominator is at most R+1+a≤R+1+L. The
checker uses G=(B+δT−uy)/K and a=B−1−R−δ, flooring its lower bound at zero.

Model reconstruction. The notes' consistent reading (confirmed by DEEP_WEIGHT's
own derivation "G ≤ z+D(W−W₀)", which requires G−z=Σ_deeper w_v·L_v and
W−W₀=Σ_deeper w_v) is: node weight w_v = gain_v/den_v; H=Σw_v; G=Σw_v·den_v =
Σgain_v; the first level contributes exactly a=Σz_i to G (DEEP_WEIGHT: "The
first level contributes exactly z"). Then deeper weight = Σ_deeper gain_v/den_v
≥ (G−a)/max_den, and with den_v = R+ℓ_v+Σ_{i>1}g_i(v) (RECORD_CAP), ℓ_v≤1, and
per-rank gains g_i(v) ≤ a_i y_i = z_i (FIRST_GLOBAL's gain formula) over distinct
ranks at a node, Σg_i(v) ≤ a, so den_v ≤ R+1+a ≤ R+1+L (a≤S≤L). The checker's
interval directions were each verified: the numerator's lower end is G.l − a.h
(interval subtraction uses (B−1−R−d).h = B.h−1−R.l−d.l ≥ a_true because δ≥d.l);
G.l ≤ (B+δT−uy)/K_true because K_code=568/125=4.544 exceeds the k=8 witness
upper odds 45436146362329342/10^16 = 4.5436146362329342 (UNIFORM_REVIEW
enclosure, re-checked arithmetically) and B+δT−uy=KG≥0; the denominator's upper
end R.h+1+L.h ≥ R+1+a; pos() floors at zero, consistent with G≥a. **Directions
verified.**

Reservation: the per-node bound Σ_{i>1}g_i(v) ≤ a at DEEPER nodes is not stated
explicitly in any note read for this review (DEEP_WEIGHT bounds deeper
denominators by the looser L_v ≤ D=E(1)/F). The claim is consistent with
RECORD_CAP's denominator formula and FIRST_GLOBAL's gain formula, but I accepted
it without a full tree-model re-derivation (§8 O6). The deep term sits inside
the `if(shift.h<a.l)` block although it does not depend on shift — conservative
only, not unsound.

## 6. Interval directions — element-by-element over the checker diff

The full diff chain verify_shared.cpp → verify_tied.cpp → verify_weighted.cpp
was enumerated; every new or changed element was checked one-sided:

- K: 91/20 → 568/125. Valid upper bound on the k=8 odds (witness enclosure
  above); used only where an upper bound suffices (G=(B+δT−uy)/K lower end,
  kr, Y=mn(Y,K·e), etc., as vetted in SHARED_REVIEW §5 for the shared version).
- G bound: two-bound mn form → FINITE_GAIN's single bound
  L + c_N·D_N·L³/(c_N·R+D_N·L). The chain was re-derived: FIRST_GLOBAL's
  G ≤ S+Σa_iJ_i/(R+p_i); Jensen on the concave x/(R+x) with weights
  a_iJ_i/p_i gives Σ ≤ UV/(RU+V) with U=Σa_iJ_i/p_i, V=Σa_iJ_i; both partial
  derivatives of UV/(RU+V) are nonnegative (V²/(RU+V)², RU²/(RU+V)²), so
  U≤c_NS², V≤D_NS³, S≤L give the code form. V=e₃ (third elementary symmetric
  sum) ≤ binom(N,3)S³/N³ by Maclaurin (D₆=20/216 ✓). The c-recurrence
  h_n=(n−2)/(2(n−1)), c_n=h_n²/[4(h_n−c_{n−1})] was re-computed exactly:
  c₃=1/16, c₄=4/39, c₅=351/2720, c₆=544/3685 ≤ 148/1000 ✓ (denominators
  positive since c_n≤h_n/2 and h increases). The induction
  U ≤ c_{n−1}p²+h_N(S−p)p maximized over p gives the recurrence ✓.
- λ cap: sq(shift)/R → sq(shift)/(R*(1+R)). Smaller λ, still ≤ the true cap
  min(1, s₀²/(R(1+R))) since R.h(1+R.h) ≥ R(1+R). Matches the note's
  1/R−f(R)=s²/[R(1+R)M²] (§4). Correct direction.
- `extra = sq(shift)*shift/(3*sq(M)*(1+M))`: lower end s₀³/(3M.h²(1+M.h)) ≤ the
  true cubic gain (§2). Correct.
- `length = integral + sq(shift)/(2*M*(1+M))` and `sq(length)/(2*N)`: length.l ≤
  I_new (§3); u↦u² increasing on u≥0 (length.l ≥ 0). Correct.
- `integral = lg + shift/(R+shift)`: lg is four positive atanh terms
  ≤ log(1+x); x.l=(a.l−s₀)/(R.h+s₀) ≤ x_true (a.l≤a, R.h≥R, numerator positive
  since shift.h<a.l); shift/(R+shift) lower end s₀/(R.h+s₀) ≤ s₀/(R+s₀). So
  integral.l ≤ I(s₀)=s₀/M+log((R+a)/M). Correct (inherited, re-checked).
- `bonus`: directions in §4. Correct.
- `deep`: directions in §5. Correct.
- Test `H.h < (…).l`: excludes a box only when H's upper end is below the
  bound's lower end. Correct.
- Unchanged inherited tests were spot-checked where they interact with the new
  quantities (d, total, Y, G, a); their one-sided roles are as vetted in
  SHARED_REVIEW §5 and STRICT_REVIEW.
- main(): central box {.3515625,.40625} = [45/128,13/32] closed, other
  coordinates identical to verify_shared/verify_tied
  ([1/256,1/8], [0,17/64], [1,128], [0,3]). Correct.

## 7. Coverage and the k=8 conclusion

Coverage. The inherited t-range is [9/40,14/25]=[0.225,0.56] ⊂
[7/32,9/16]=[0.21875,0.5625]. verify_shared.cpp (reproduced PASS 1035406) runs
the two closed outer intervals [7/32,45/128] and [13/32,9/16]; verify_weighted.cpp
(reproduced PASS 162769109) runs the closed central [45/128,13/32]. The union
covers [9/40,14/25] with endpoint overlap at 45/128 and 13/32 — no gap, no
double-counting issue (overlapping exclusions are both valid). The doc's
statements "SHARED_RECORD covers its complement" (FINITE_GAIN) and "SHARED_RECORD
restricts a shared maximum to the central interval" (WEIGHTED_PENALTY) match the
code exactly.

Conclusion logic. Under INACTIVE_STATIONARY's attaining hypotheses with k=8 and
an inactive first high branch: (i) Y₁>max_{i>1}Y_i is excluded by STRICT_RECORD
(k≥8, INACTIVE_BYPASS hypotheses — INACTIVE_STATIONARY's hypotheses are those
plus the ordering, so it applies); (ii) Y₁=max (shared maximum) forces t into
the open central interval by verify_shared's outer exclusions, and the closed
central interval is excluded by verify_weighted — provided the tie premise
applies (§8 O1). Hence Y₁<max_{i>1}Y_i. The scoping to k=8 exactly is correct
and necessary: N=6 is hardcoded throughout (L, α, (N−1)/(2N), I²/(2N), the
completed square) and κ=568/125 comes from the k=8 witness. "This leaves
first-rank bypass and the fully active case" is accurate scoping — the note
claims nothing about shared maxima under full activation. The verify_tied replay
reproduced the doc's cited width-guard coordinates exactly, confirming the
motivation claim (and FINITE_GAIN's 05:25 appendix acknowledgement).

## 8. Objections

**O1 — Tie-premise coverage (question referred to the author; potentially
blocking for the k=8 conclusion as stated).** This review's no-bonus experiment
(zeroing `bonus` in verify_weighted.cpp, everything else unchanged) hits the
width guard at (0.3777302802, 0.0367028397, 0.0248981640, 1.9727369249,
1.2983093262) — the same stubborn region (t≈0.378) where verify_tied.cpp fails.
So the tie term is load-bearing for the central PASS: without it the central
interval is not excluded. The bonus requires FINITE_GAIN's first-rectangle
correction (first suffix child selected at c with denominator exactly R), whose
section is titled "when the first positive bid shares the maximum" while its
body argues from "some later bid ties rank one". Reading "first positive bid" as
rank 1's bid (cf. STRICT_RECORD's "first positive record"), the premise is the
shared-maximum hypothesis Y₁=max_{i>1}Y_i itself, which is exactly what
verify_shared restricts to the central interval — in which case coverage is
complete. Mitigating evidence: TERMINAL_GLOBAL's suffix-record blocks assign
equal high cutoffs to all ranks up to the first max-attaining rank, and
FINITE_GAIN's 05:25 appendix identifies the cutoff argument with that block and
states E(c)/(qx)=c/x=R. But if a shared maximum can occur with the first
max-attaining suffix rank later than the first positive suffix bid (Y₂<Y₁=Y₃,
a₂>0), it must be confirmed that rank 2's child is still selected at c with
denominator exactly R; otherwise those configurations would be restricted to the
central interval by verify_shared yet not excluded by verify_weighted. The author
should state the premise coverage explicitly (or run the central check without
the bonus for non-premise configurations). I did not independently re-prove
FINITE_GAIN's cutoff argument itself.

**O2 — Presentation: bonus vs bracket (non-blocking).** Per §4, the completed-
square bonus replaces the bracket [s²/2−(S−a)]/M² via the L−S chain; it is not
additive on top of the note's displayed bound, which keeps the bracket. One
clarifying sentence in WEIGHTED_PENALTY.md would prevent a misreading.

**O3 — λ cap omission (non-blocking).** The note's tie paragraph states
λ≤min(1,s²/[R(1+R)]) but the checker also caps λ≤a.l/(N−1) (inherited from
FINITE_GAIN; now called optional in its appendix). Harmless, but the note should
match the code.

**O4 — Inherited ranges and unreviewed predecessor (non-blocking).** The weak-
record box ranges (c,u,H,yy,t) are inherited from STRICT_RECORD's conventions;
SHARED_REVIEW §7.7 already accepted these without full re-derivation and the same
reservation applies here. FINITE_GAIN.md had no prior independent review; its
G-bound chain and completed square were re-derived in this review (§4, §6) and
check out.

**O5 — Cosmetic.** verify_tied.cpp's first-line comment names verify_shared.cpp
(copy-paste artifact); FINITE_GAIN.md's command line is correct and
verify_weighted.cpp's comment is correct.

**O6 — Deep-term reservation (non-blocking).** The per-node denominator bound
Σg_i(v)≤a at deeper nodes (§5) was accepted with reservation, not fully
re-derived from the tree model.

**O7 — Mid-review edit (informational).** FINITE_GAIN.md gained an appendix at
05:25 during this review; the audited mathematical body is unchanged and the
appendix is reflected above (O1, O3). If any audited file changes again, this
review must be re-run.

## 9. Conclusion

The weighted-penalty upgrade is mathematically sound in everything this review
could check: the exact-deficit identity and the new minorant f with its closed
forms (§1), the cubic integral gain — proven symbolically as a positive-series
excess (§2), the g-function properties and the improved rectangle term (§3), the
tie identity, λ cap, improvement algebra and completed square, including the
subtle bonus-replaces-bracket accounting the checker implements correctly (§4),
the deep term's interval directions (§5), every new/changed one-sided direction
in the checker (§6), and the interval coverage and k=8 case split (§7). All five
replays reproduced exactly, including both expected width-guard failures. The
single open item is O1: because the no-bonus experiment shows the tie term is
load-bearing, the conclusion's reliance on FINITE_GAIN's tie premise should be
confirmed explicitly by the author; the notes' current text supports the broad
reading under which coverage is complete.
