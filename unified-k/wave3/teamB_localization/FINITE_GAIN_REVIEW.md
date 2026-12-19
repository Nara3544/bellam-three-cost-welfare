# FINITE_GAIN_REVIEW.md — independent audit of FINITE_GAIN.md and verify_tied.cpp

## Scope and versions

Reviewed as review sub-agent, relative to SHARED_RECORD.md and verify_shared.cpp,ocusing on the analytic proof of gain, the shifted variance correction, the tie
cutoff, constants, and interval directions.

- `FINITE_GAIN.md` SHA-256 `d13669b7e11b5fc8cdc4fa84acbb7075b328ed8e6949400ba14c7157a52942f5`
  (3186 bytes, mtime 05:09). **Mid-review edit:** the file changed 05:06→05:09 while
  this review was in progress (2871→3186 bytes). The body is byte-identical; the update
  only appends a closing paragraph (run command, a disclaimer that the analytics are
  "independent of whether the central subdivision succeeds", and a witness-script
  citation). This review covers the 05:09 version; the 05:06 body was fully analyzed
  and is unchanged.
- `verify_tied.cpp` SHA-256 `b3e268e8d29cc2c54b60324b6e614bfa705ba0eded568a128969ed1193f525db`
  (4841 bytes, mtime 05:06, unchanged during review).
- References unchanged since SHARED_REVIEW: `SHARED_RECORD.md` `b69f46c6…`,
  `verify_shared.cpp` `ecbe6565…` (hashes match that review's header).

`diff verify_shared.cpp verify_tied.cpp` shows exactly four hunks: (1) `K=I(568)/125`
was `I(91)/20`; (2) the two-bound `G=mn(...)` replaced by
`G=L+coeff*triple*sq(L)*L/(coeff*R+triple*L)` with `coeff=I(544)/3685`,
`triple=I(20)/216`; (3) inside the shift block, `lambda`/`bonus` added to the H test;
(4) `main()` tests only `t∈[.3515625,.40625]` instead of the two outer intervals.

## Verdict

**No mathematical error found.** The gain proof, the recurrence and its constants, the
shifted-variance chain, the improvement algebra, the tie-cutoff conclusion, and every
changed interval direction in verify_tied.cpp all verify independently — symbolically
and numerically (details below). Two objections rise above documentation level:

1. **No PASS is recorded, and the note now explicitly disclaims the subdivision
   result.** The central interval [45/128, 13/32] is therefore *not* recorded as
   excluded. This review compiled verify_tied.cpp cleanly but a full run did not
   finish within ~25 minutes (stopped, no output). SHARED_RECORD records
   `PASS 1035406` for both builds; FINITE_GAIN records nothing.
2. **The tie-cutoff paragraph is an uncheckable sketch.** Its conclusion is true —
   verified here via TERMINAL_GLOBAL's suffix-record block decomposition plus a
   direct `E(c₁)=q·c₁` computation — but the note cites nothing that proves it.

All other objections are minor (§6).

## 1. Analytic proof of gain (FINITE_GAIN §1) — verified

- **Per-node algebra.** For y∈[0,1], p,J,R ≥ 0:
  `y(1+[p(1−y)+J]/[R+p+1−y]) ≤ 1+J/(R+p)`. Re-derived: the inequality reduces to
  `0 ≤ (R+p)[R+(1−y)(1+p)] + J(R+p+1)`, all terms nonnegative. The note's compressed
  justification is exact: the linear part after multiplication satisfies
  `y·p(1−y)/D ≤ 1−y ⟺ yp ≤ D = R+p+1−y`, and the J part satisfies
  `yJ/D ≤ J/(R+p) ⟺ y(R+p+1) ≤ R+p+1`. Summing with weights a_i gives
  `G ≤ S + Σ a_i J_i/(R+p_i)`. (The J_i-numerator structure itself is inherited from
  SHARED_RECORD/LAST-SPLIT §2; the one-line assertion flagged in SHARED_REVIEW
  objection 2 persists — see §6.5.)
- **V bound.** `V = Σ a_i J_i = e_3(a)`, so Maclaurin gives
  `V ≤ binom(N,3)S³/N³`; D₆ = 20/216 = 5/54 ✓ (code `triple=I(20)/216` ✓).
- **U bound.** The induction re-derives in full: Cauchy on the N−1 preceding entries
  gives `J_N ≤ h_N p²` with `h_N=(N−2)/(2(N−1))`; conditioning on the last prefix sum
  p gives `U ≤ c_{N−1}p² + h_N(S−p)p`; the concave quadratic peaks at
  `p* = h_N S/(2(h_N−c_{N−1})) ∈ [0,S]` (since `c_{N−1} ≤ h_{N−1}/2 ≤ h_N/2`), value
  `c_N S²` with `c_N = h_N²/[4(h_N−c_{N−1})]`. Denominator positivity:
  `c_n ≤ h_n/2` by induction (uses h increasing) and `h_n − c_{n−1} > 0` ✓.
  Exact values reproduced in exact rational arithmetic:
  c₃ = 1/16, c₄ = 4/39, c₅ = 351/2720, **c₆ = 544/3685** (all match the note; c₆ is
  the exact recurrence value, 0.1476255… ≤ 148/1000 ✓, and is what the code uses).
- **Jensen step.** φ(x)=x/(R+x) is concave (φ''=−2R/(R+x)³ ≤ 0); with weights
  `w_i = a_iJ_i/p_i ≥ 0` and `Σ w_i p_i = V`, Jensen gives
  `Σ a_iJ_i/(R+p_i) ≤ UV/(RU+V)`. Partial derivatives `V²/(RU+V)² ≥ 0` and
  `RU²/(RU+V)² ≥ 0` ✓, so substituting `U ≤ c_NL²`, `V ≤ D_NL³` (S ≤ L) yields
  `G ≤ L + c_ND_NL³/(Rc_N+D_NL)` ✓ — exactly the code's new G line.
- **Numerics.** 200 000 random hazard configurations (n = 3..6, R random):
  max(U − c_N S²) = −1.3e−5, max(V − D_N S³) = −5.2e−6,
  max(Σa_iJ_i/(R+p_i) − UV/(RU+V)) = +5.6e−17 (float noise). No violations.

## 2. Constants — all verified

| Constant | Claim | Check |
|---|---|---|
| c₆ | 544/3685 (code), ≤ 148/1000 (note) | exact recurrence value; 544000 ≤ 545380 ✓ |
| D₆ | 20/216 | binom(6,3)/6³ ✓ |
| κ | 568/125 = 4.544 | witness hi 45436146362329342/10¹⁶ = 4.5436146… < 4.544; exact integer check 45436146362329342·125 = 5679518295291167750 < 5680000000000000000 = 568·10¹⁶ ✓ |
| witness enclosure | [45436146362329341/10¹⁶, 45436146362329342/10¹⁶) | confirmed in `breaker/witnesses_k8_9_10.json` (`K_upper_lo_str`/`K_upper_hi_str` exact match); script not re-run here |
| central interval | [45/128, 13/32] | = [.3515625, .40625] = code `main()` x[0] ✓; verify_shared covers [7/32,45/128]∪[13/32,9/16] ✓ complement consistent |
| exp(−t/N) > 9/10 | central interval, N=6 | min 1−t/N = 1−13/192 = 179/192 ≈ 0.9323 ✓ |
| derivative ≤ 10/9 | ψ'(x)=1/(1−x/N) up to N(1−e^{−t/N}) | ψ' ≤ e^{t/N} ≤ e^{13/192} ≈ 1.0701 < 10/9 ✓ (holds even at t=9/16: 1.0983) |
| variance factor | (9/20)·N/(N−1) | = 27/50 at N=6 ✓ |
| completion | λ²/(4α) = 5λ²(N−1)/(9N), α=9N/(20(N−1)) | exact identity ✓ |
| other coordinates | c∈[1/256,1/8], u∈[0,17/64], H∈[1,128], yy∈[0,3] | byte-identical in both checkers ✓ |

The κ chain (K ≤ K_D⁽⁸⁾ ≤ witness hi, via PREFIX_REDUCTION Thm 1(2) and
UNIFORM_REVIEW §7) is the same reliance as the previous κ=91/20; not re-proved here.

## 3. Shifted variance correction (FINITE_GAIN §2) — verified

Re-derived end to end:

1. **First rectangle.** `z₂/R − z₂f(R) = z₂s²/(RM²)` exactly (f(R)=(2M−R)/M² for
   R ≤ M; numerator M²−R(2M−R) = (M−R)² = s²). Numeric: 100 000 samples, worst
   |diff| 4.5e−13 (float noise).
2. **Penalty.** Excluding rank two, `Σ_{i≥3} z_iδ_i ≤ Σ_{i≥3} a_i(1−y_i) =
   (S−a)−(a₂−z₂)`; tightening the total penalty from L−a to S−a contributes L−S.
   Hence improvement·M² ≥ L−S + (a₂−z₂) + z₂s²/R ✓. (The modified sum still dominates
   the all-f sum since z₂/R ≥ z₂f(R), so SHARED_RECORD's `I + I²/(2N) + s²/(2M²)`
   structure is preserved and the improvement adds on top.)
3. **λ step.** `(a₂−z₂)+z₂s²/R ≥ λa₂` for λ∈[0,min(1,s²/R)]: case split on s²/R ≷ 1,
   using y₂≤1. Numeric: 100 000 samples, worst λa₂−LHS = −1.3e−5 ✓.
4. **Variance.** φ=−log(1−x) has φ''=1/(1−x)² ≥ 1, so with the product constraint
   Π(1−a_i) = F₁/F_{k−1} ≥ e^{−t}: `t ≥ −Nlog(1−S/N) + Σ(a_i−S/N)²/2` ✓.
5. **MVT step.** With u := N(1−e^{−t/N}) ≥ S and ψ(x)=−Nlog(1−x/N): L ≥ u
   (alternating series), and `u−S = (t−ψ(S))/ψ'(ξ) ≥ (9/10)(t−ψ(S))` since
   ψ'(ξ) ≤ ψ'(u) = e^{t/N} < 10/9 on the central interval ✓.
6. **Cauchy.** `Σ_{i≠2}(a_i−S/N) = −(a₂−S/N)`, so
   `Σ(a_i−S/N)² ≥ (1+1/(N−1))(a₂−S/N)² = (N/(N−1))(a₂−S/N)²` ✓.
   Combining: `L−S ≥ (9N/(20(N−1)))(a₂−S/N)²` ✓.
7. **Completing the square.** The global minimum over ℝ of
   `α(a₂−S/N)²+λa₂` (α = 9N/(20(N−1))) is `λS/N − λ²/(4α)`, a valid lower bound for
   every a₂; then S ≥ a gives `≥ λa/N − 5λ²(N−1)/(9N)` ✓ — exactly the note's and
   the code's bonus formula.
- **End-to-end numerics.** 258 845 valid random configurations under the tie premise
  (den₂ = R exactly; den_i = R+P_i+(1−y_i) for i≥3 — the generic upper bounds, i.e.
  the worst case; L = S+slack; s = √(2(L−a)); λ = min(1,s²/R,a/(N−1))): the improved
  bound `I + I²/(2N) + bonus` never exceeded H (worst margin −0.023); the base bound
  also held (−0.026). The bonus strictly tightens, as intended.

## 4. Tie cutoff — conclusion verified; the note's justification is not checkable as written

The claim chain and its verification:

1. **Tie.** STRICT_RECORD rules out Y₁ > max_{i>1}Y_i; INACTIVE_STATIONARY hypothesizes
   Y₁ ≥ max_{i>1}Y_i. Hence Y₁ = max_{i≥2}Y_i: some later bid ties rank one ✓.
2. **Rank-2 cutoff exactly c.** The setting is *unordered* (INACTIVE_BYPASS: "There is
   no ordering hypothesis"; EXPOSURE: "this unordered seller"; Y_i = (1−c_i)/P_i is a
   definition, not an ordering). The load-bearing fact is TERMINAL_GLOBAL's suffix-record
   block decomposition ("Root mass lower bound, including holes"): partitioning positive
   ranks by successive suffix records of Y, the block starting at j=2 ends at the first
   l ≥ 2 maximizing Y over ranks ≥ 2, and **all high cutoffs of that block equal
   `1−qY_l/F₁ = 1−P₁Y_l`**, lying in [c₁,c₂). The tie forces Y_l = Y₁, so the cutoff is
   `1−P₁Y₁ = c₁ = c` exactly (left endpoint attained). Rank 2 belongs to the block, so
   its cutoff is exactly c ✓. Numeric confirmation on 7877 random unordered tied
   sellers: block cutoff − c₁ = 0 exactly.
3. **Denominator exactly R.** A child selected at v = c₁ has normalized denominator
   `E(c₁)/(qx)`; directly, E(c₁) = q·c₁ (only the zero-cost rank contributes at
   v = c₁), so the denominator is `c₁/x = R` using x = (1−c)/Q and R = cQ/(1−c)
   (INACTIVE_STATIONARY/RECORD_CAP identities). Numeric: worst |L−R| = 8.9e−16 over
   the same 7877 sellers. Equivalently: ℓ = (v−c)/(1−c) = 0 and every suffix gain
   `a_i(y_i−(1−ℓ)F_i/F₁)₊` vanishes because `y_i/(F_i/F₁) = (1−c_i)/(1−c) ≤ 1`.
   This is what makes the first rectangle exact (z₂/R, no δ₂ penalty) ✓.

**Objection (medium):** FINITE_GAIN cites none of this. Its inline sketch ("at c the
adverse bid is c, and at any higher reserve below c₂ the acceptance F₁ cannot match
the tied later profit") could not be mapped to any cited document by this reviewer;
FIRST_GLOBAL/INACTIVE_BYPASS/LIVE_BLOCK establish cutoffs *≥* c, not *=* c. The
conclusion is true, but the note must cite TERMINAL_GLOBAL's block paragraph (and
ideally the E(c₁)=q·c₁ computation). It should also state explicitly that the
unordered block argument — not ordered-cone reasoning (where max_{i>1}Y_i = Y₂ would
make the tie land at rank 2 trivially) — is what is being used.

## 5. Interval directions in verify_tied.cpp — all four hunks verified

- **Hunk 1 (K = 568/125).** Enumerated every use of K (~15 sites). All are
  conservative for K_code ≥ K_true: K sits in denominators of lower bounds
  (`b=d/(KR)`, `cost`, `s`, `total`, `y.l/K`, `cap2`'s `A·excess.h/K`) and numerators
  of upper bounds (`(K+1)t`, `Y=mn(K·e,yy)`, `dh` numerator, `K*(G−R*b*total)+u*Y`,
  `K*G+u*Y*phi`, `B−1−R(1+K·bh)` subtracted). The delicate inherited site is
  `cap2 = mn(e,Y*R/kr.l) + A*excess.h/K` with excess.h < 0: smaller K_code makes
  cap2.h smaller, and the requirement cap2.h ≥ U_true survives because the true cap
  bound `e + A·bracket/K_true` is increasing in the denominator constant and
  K_code = 4.544 ≥ K_true = 4.5436… (negative-numerator division corners checked:
  `.l` takes den.l, `.h` takes den.h appropriately). Since 568/125 exceeds the
  witness upper odds, every direction holds; the change only tightens bounds.
- **Hunk 2 (new G).** G.h ≥ G_true verified: g(L,R) = L+cDL³/(cR+DL) is increasing in
  L and decreasing in R; the code's numerator takes L.h and the denominator's .l takes
  R.l and L.l — all conservative; L.h ≥ L(t.h) ≥ L(t_true) ≥ S per SHARED_REVIEW §1.
  Only G.h is ever used (enumerated: the B-tests, dh.h, kr's denominator,
  `(K*G+…).h`), so no lower-end requirement exists. The derivation is parameter-free,
  so the bound is valid on the whole box, not only the central interval.
- **Hunk 3 (lambda/bonus).** λ.l = min(1, s₀²/R.h, a.l/5) ∈ [0, min(1, s₀²/R_true)],
  so the analytic bound of §3 applies at λ = λ.l. num.l = λ.l·a.l/6 − 25λ.h²/54 ≤
  λ.l·a_true/6 − 25λ.l²/54 (both correction terms nonpositive). bonus.l ≤
  num.l/M_true² by sign case analysis of the four-corner division (num.l ≥ 0: divide
  by den.h ≥ M_true²; num.l < 0: divide by den.l ≤ M_true²). integral.l ≤ I_true and
  the sq direction are as vetted in SHARED_REVIEW §4. The test
  `H.h < (integral+integral²/(2N)+bonus).l` therefore cannot fire at a feasible point.
  The extra cap `a.l/(N−1)` is not derived in the note; it keeps the bonus positive
  (λ ≤ a/(N−1) < 9a/(5(N−1))) — harmless, but should be stated (§6.4).
- **Hunk 4 (main).** Single box t ∈ [45/128, 13/32] ✓ matches the note; all other
  coordinate ranges byte-identical to verify_shared.cpp ✓.

## 6. Objections

1. **(High) No recorded PASS; explicit disclaimer of the subdivision.** The 05:09
   update adds a run command but states the analytic inequalities are "independent of
   whether the central subdivision succeeds" — the note does not claim the central
   interval is excluded. This review compiled verify_tied.cpp cleanly
   (`clang++ -std=c++17 -O3 -ffp-contract=off`) but a full run produced no output
   within ~25 minutes and was stopped. Until a PASS (or a documented unresolved box)
   exists, [45/128, 13/32] remains open and the combined coverage
   [7/32, 9/16] = outer (verify_shared) ∪ central (verify_tied) is incomplete. If the
   run hits the width guard, that must be reported, not disclaimed — the analytic
   bounds alone exclude nothing.
2. **(Medium) Tie-cutoff justification uncitable as written** — see §4. Conclusion
   true; proof requires TERMINAL_GLOBAL's block decomposition and E(c₁)=q·c₁; cite them.
3. **(Low) Stale header comment.** verify_tied.cpp line 1 still reads
   `// clang++ … verify_shared.cpp && ./a.out` (copy-paste from verify_shared.cpp).
4. **(Low) λ cap underived.** `a_lower/(N−1)` in the checker's λ appears nowhere in
   the note's analytic range λ ≤ min(1, s²/R); its purpose (bonus positivity) should
   be stated.
5. **(Low, inherited) Compressions persist.** The J_i-numerator one-liner
   (SHARED_REVIEW objection 2) and the shift condition stated in terms of true values
   rather than the bounds actually used (SHARED_REVIEW objection 1) carry over.
   Relatedly, "Using S−a instead of L−a" is symbolic — the checker never has S; the
   note should state that S is eliminated via steps 4–7 of §3 above.
6. **(Low) N = k−2 = 6 specificity.** c₆, D₆, N−1 = 5, I²/(2N), the AM-GM count and
   the 9/10, 10/9 interval bounds are all k=8-specific; reuse for k ≥ 9 requires
   redoing all of them (same as SHARED_REVIEW objection 5).
7. **(Info) Mid-review edit.** FINITE_GAIN.md changed during this review (05:06→05:09,
   closing paragraph only). The new witness citation checks out at the JSON level
   (K_upper_hi_str = 45436146362329342/10¹⁶ exactly; "134 reserve probes" consistent
   with primal_cuts = 67 breakpoints plus midpoints; the script itself was not re-run
   here). Any further change requires re-review; hashes are in the header.
8. **(Info) κ provenance.** The tighter κ = 568/125 rests on the same external chain
   as the old κ = 91/20 (PREFIX_REDUCTION Thm 1(2) benchmark decrease + witness
   enclosure); that chain was not re-proved in this review.

## Reproduction

- Build: `clang++ -std=c++17 -O3 -ffp-contract=off verify_tied.cpp -o /tmp/btied`
  (succeeds, no warnings). Full run: not completed within ~25 minutes at review time
  (process stopped, no output) — see objection 1.
- All numeric checks (recurrence values, Maclaurin/Jensen/Cauchy spot checks, the
  rectangle-gain identity, the λ inequality, the tie-cutoff block identity, the
  E(c₁)=q·c₁ denominator identity, and the end-to-end improved-H-bound simulation)
  were run in-session against the hashes above; no scripts were written to the repo.
