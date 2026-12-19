# SHARED_REVIEW.md — independent audit of SHARED_RECORD.md and verify_shared.cpp

## Scope and versions

Reviewed, as the review sub-agent for the inactive weak/shared first maximum at
k=8 (N = k−2 = 6 suffix ranks), the finite G and H corrections in
[verify_shared.cpp](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_shared.cpp)
against [SHARED_RECORD.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/SHARED_RECORD.md)
and [STRICT_RECORD.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/STRICT_RECORD.md),
with the cited notes FIRST_GLOBAL, RECORD_CAP, RECORD_PRICE, RECORD_REINSERT,
ADAPTIVE_REINSERT, DEEP_WEIGHT, GEOMETRIC_WEIGHT, INACTIVE_BYPASS,
INACTIVE_STATIONARY, LAST-SPLIT §2, QUADRATIC, REENTRY_MARGIN.

- `verify_shared.cpp` SHA-256 `ecbe656556a33d8bc7f30913c8328c3c26e0d75baa80f003efa9daf1e95781f2` (4742 bytes, mtime 04:38).
- `SHARED_RECORD.md` SHA-256 `b69f46c6c7612c975174cc0f3e345e0e7bfb7bb0d2dd6ef9cc1ee937ec4bc902` (2955 bytes, mtime 04:39).

**Version note.** The files changed during this review. An earlier
`verify_shared.cpp` (5363 bytes, mtime 04:36, read at the start of this review)
additionally contained (i) a DEEP_WEIGHT shift loop over
`{0,.01,.02,.04,.06,.08,.10,.12,.16}` with the finite product correction
`lg = lg + lg²/(2N) + lg³/(6N²)` and penalty `(L−a)/M²`, (ii) a
`tm/required` reinsertion block, and (iii) 12 refinement passes instead of 6.
All three were removed by 04:38; `SHARED_RECORD.md` (04:39) documents only the
current version. This review covers the 04:38/04:39 versions hashed above;
§7 discusses the removed material. Removals only weaken a checker (fewer
exclusions, weaker bounds), never invalidate one.

**Verdict: no blocking soundness objection found.** Every finite correction was
re-derived independently, every new/changed interval direction in the checker
was checked against its one-sided role, the left-rectangle error inequality was
proved and verified numerically end-to-end, and both builds were reproduced
exactly.

Reproduced:

```text
clang++ -std=c++17 -O3 -ffp-contract=off verify_shared.cpp -o /tmp/bshared && /tmp/bshared
-> PASS 1035406   (1.2 s, matches the note)

nextafter replay (lo = nextafter(x,-inf), hi = nextafter(x,+inf))
-> PASS 1035406   (3.8 s, matches the note's replay claim, same node count)

verify_strict.cpp (predecessor, for reference)
-> PASS 3152895   (matches STRICT_RECORD.md)
```

Scripts preserved in the session scratchpad as `shared_review/verify_corrections.py`,
`shared_review/verify_h_block.py`, `shared_review/stronger.py`.

## 1. The L bound (upper sum of the six hazards)

Claim: with suffix hazards a_i = f_i/F_i (i = 2..k−1, at most N = k−2 = 6 of
them), Π(1−a_i) = F₁/F_{k−1} ≥ F₁ = e^{−t}, so by AM-GM over the N factors

    S = Σ a_i ≤ N(1−e^{−t/N}) ≤ L = t − t²/(2N) + t³/(6N²),

and a = Σ a_i y_i ≤ S. Re-derived: AM-GM gives
e^{−t/N} ≤ (Π(1−a_i))^{1/N} ≤ 1 − S/N. The second inequality is the
alternating series N(1−e^{−t/N}) = Σ_{m≥1} (−1)^{m+1} t^m/(m!N^{m−1}) with
term ratio t/((m+1)N) ≤ (9/16)/12 < 1, so truncation after the positive m = 3
term overestimates. Interval direction: the code's `L.h = hi(t.h − t.l²/12 +
t.l³/216)` exceeds the pointwise bound at t.h (the cross terms are positive for
t < 12), so `L.h ≥ N(1−e^{−t.h/N}) ≥ S` at every feasible point.
Numerically: max S over the product constraint equals N(1−e^{−t/N}) exactly
(equal hazards optimal, concavity of 1−e^{−s}), and L_code − N(1−e^{−t/N})
∈ [4e−7, 1.9e−5] over the box — valid with tiny slack. Uses of L in the code
(`d` gets +(t−L), `e = L−R·H`, `a.l > L.h` test, `den`, the H-block shift) were
each checked; all need only `L.h ≥ S` and `L.l ≤ S`-free roles, and hold.

## 2. Finite G correction

Structure (from FIRST_GLOBAL's gain proof + LAST-SPLIT §2): the quadratic
numerator at a root child of rank i is the pair-product sum over preceding
hazards, Σ_{l<j<i} a_l a_j = (p² − Σ_{l<i} a_l²)/2 with p = Σ_{l<i} a_l
(LAST-SPLIT §2's identity Σ g_j(1+p_{j−1}) = p_i t + Σ a_j p_{j−1}; FIRST_GLOBAL
sums intensities "for l < i"). With at most N−1 preceding entries, Cauchy gives
Σ_{l<i} a_l² ≥ p²/(N−1), hence

    pair sum ≤ p²(N−2)/(2(N−1)) = α p²/2,  α = (N−2)/(N−1) = 4/5.

The per-node step is linear in the quadratic term: for any c ≥ 0,
y(1 + [p(1−y)+c]/[R+p+1−y]) ≤ 1 + c/(R+p) whenever y ≤ 1 (re-derived
algebraically; the strict case c = p²/2 is FIRST_GLOBAL's). Hence

    G ≤ S + α Σ a_i p_i²/(2(R+p_i)).

Bound 1: the sum is a left-rectangle sum of the increasing h(p) = p²/(2(R+p))
over the hazard partition, so ≤ ∫₀^L h ≤ L³/(2(3R+2L)) (Jensen, density 2p/L²,
E[p] = 2L/3) — giving G ≤ L + αL³/(2(3R+2L)) = code bound 1
(`L + (N−2)/(N−1)·(L²/4 − 3RL²/(4(3R+2L)))`; the bracket equals L³/(2(3R+2L))).
Bound 2: p/(R+p) ≤ L/(R+L) and Σ a_i p_i = (S²−Σa_i²)/2 ≤ (N−1)L²/(2N)
(Cauchy on all N entries), so αΣa_i h(p_i) ≤ α·[L/(2(R+L))]·(N−1)L²/(2N)
= (N−2)L³/(4N(R+L)) since α(N−1) = N−2 — exactly code bound 2. The code takes
`mn` of the two. Numerically (max of S + αΣa_i h(p_i) over product-constrained
hazards, m ≤ 6, Nelder-Mead with restarts): max ≤ min(bound1, bound2) at every
grid point (t ∈ {0.219…0.5625}, R ∈ {0.003…1}); bound 2 is usually the tighter
at small R. The pair-product inequality itself: worst violation −4e−16 over
2·10⁵ random draws. **Valid.**

## 3. Finite RECORD_CAP denominator (H lower bound)

RECORD_CAP's H ≥ a/(R+1+a/2−a/t) comes from Titu's lemma on
Σ z_i/L_i with L_i ≤ R+1+p_i−y_i: the denominator is
a(R+1) + Σ_{j<i} z_i z_j − Σ a_i y_i². Finite corrections: the z pair products
on at most N entries give ≤ (N−1)a²/(2N) (Cauchy; worst violation −5e−12 over
2·10⁵ draws), and Σ a_i y_i² ≥ a²/Σa_i ≥ a²/L. Hence
H ≥ a/(R+1+(N−1)a/(2N)−a/L) — exactly the code's
`den = R+1+a.l*(N−1)/(2N) − a.l/L`. Direction: ψ(a,R,L) = a/(R+1+5a/12−a/L) is
increasing in a, decreasing in R and in L (denominator positive), and the code
evaluates ψ(a.l, R.h, L.h) ≤ ψ(a_true, R_true, L_true) ≤ H — all three
monotonicities point the right way; outward rounding only shrinks the test
value. **Valid.**

## 4. The H left-rectangle block (focus area) — full chain verified

Code: `shift = hi(sqrt(2·pos(L−a.l).h))` (a point s₀), skipped unless
`shift.h < a.l`; then `x = (a.l−s₀)/(R+s₀)`, `lg` = 4 positive atanh terms,
`integral = lg + s₀/(R+s₀)`, test `H.h < (integral + integral²/(2N)).l`.

Derivation, re-derived step by step:

1. f(x) = min_{d≥0}[1/(x+d)+d/M²] = (2M−x)/M² for x ≤ M, 1/x for x ≥ M
   (DEEP_WEIGHT's min; verified: critical point d* = M−x, value (2M−x)/M²).
   For the actual δ_i = 1−y_i ≥ 0: 1/(x+δ_i) ≥ f(x) − δ_i/M², so with
   z_i = a_i y_i, P_i = preceding sums of z,
   H ≥ Σ z_i/(R+P_i+δ_i) ≥ Σ z_i f(R+P_i) − Σz_iδ_i/M² ≥ Σ z_i f(R+P_i) − (L−a)/M²,
   using Σ z_iδ_i ≤ Σ a_i(1−y_i) = S−a ≤ L−a.
2. Σ z_i f(R+P_i) is the left-rectangle sum of p ↦ f(R+p) over the z-partition
   of [0,a] (widths z_i, left endpoints P_i), at most N rectangles. f is
   decreasing and convex, so g = √(−f′) is nonincreasing (1/M below M, 1/x
   above; continuous at M).
3. Per-rectangle error (the note's proof, verified): for a rectangle [l,r],
   e = ∫_l^r (r−x)g(x)²dx = ∫∫_{l≤x≤y≤r} g(x)² dxdy
     ≥ ∫∫_{l≤x≤y≤r} g(x)g(y) dxdy   (g nonincreasing, g ≥ 0: g(x)² ≥ g(x)g(y) for x ≤ y)
     = (∫_l^r g)²/2   (the diagonal has 2-D measure zero; symmetry).
   Summing over m ≤ N rectangles and Cauchy–Schwarz:
   total error ≥ (ΣG_i)²/(2m) ≥ I²/(2N), I = ∫₀^a g(R+p)dp.
   (My earlier integration-by-parts route via concavity of ∫g gives the same
   bound; the note's double-integral route is simpler and correct. Numerically:
   worst e − G²/2 = −3e−16 over 2·10⁵ random rectangles with the kink inside.)
4. Integral identity: ∫_R^{R+a} f = I + s²/(2M²) for M = R+s ≤ R+a (the
   1/x parts of f and g cancel; on [R,M], f−g = (M−x)/M² integrates to
   s²/(2M²)). Verified exactly (worst |diff| = 0 over 10⁵ draws) and
   I = s/M + log((R+a)/M) — matching the code's `integral`.
5. Therefore H ≥ I + I²/(2N) + [s²/2 − (S−a)]/M² for **any** s ∈ [0,a].
   The code picks s₀² = 2(L.h−a.l) ≥ 2(S−a), making the bracket ≥ 0, and needs
   s₀ ≤ a (ensured by `shift.h < a.l ≤ a`).

Interval directions (all checked): s₀ is a point interval with
s₀ ≥ sqrt(2(L.h−a.l)) ≥ sqrt(2(S−a)); x.l = (a.l−s₀)/(R.h+s₀) ≤ x_true
(increasing in a, decreasing in R, a.l > s₀); lg.l ≤ log(1+x.l) ≤ log(1+x_true)
(atanh series has positive terms); s₀/(R.h+s₀) ≤ s₀/(R_true+s₀); so
`integral.l ≤ I_true` and, u ↦ u+u²/(2N) being increasing on u ≥ 0,
`(integral+integral²/(2N)).l ≤ I_true + I_true²/(2N) ≤ H`. The test cannot
fire at a feasible point. **Sound.**

End-to-end numerics (random feasible configurations: product constraint,
S ≤ L, m ≤ 6, random y_i, s ∈ [s_min, a] and s = sqrt(2(L−a)) exactly):
0 failures in 374 valid trials; worst margin H_sum − bound = +1.6e−3;
worst left-rectangle error − I²/(2N) = +2.1e−3.

## 5. New/changed checker elements vs verify_strict.cpp — directions

All inherited tests were spot-checked where they interact with the new
quantities (G, L, e, Y, d, yy); the purely inherited ones are covered by
STRICT_REVIEW.md. New or changed elements, each verified one-sided:

- Fifth coordinate `yy` brackets y = Kj: `Y = mn(K·e, yy)` needs yy.h ≥ Kj and
  `y = mx(yy, …)` needs yy.l ≤ Kj — i.e. yy is a genuine two-sided bracket,
  refined by bisection; initial [0,3] covers Kj ≤ κt ≤ 4.55·0.5625 < 3.
  This is needed because at ties the strict-record equality that pinned y from
  above is dropped (note: "Drop the upper price test").
- `dh = (K·G+u·Y−B)/total.l` upper-bounds δ = (KG+uy−B)/T (numerator outward,
  denominator lower end; positive at feasible points since δ > 0), used in
  `dh.h < d.l` (consistency) and `a ≥ B−1−R−dh.h`. Sound.
- `e = mn(e, B−1−R−d−R·H)` then `Y = mn(Y, K·e)`: the new e upper bound uses
  d.l ≤ δ and outward ends; Y.h ≥ K·e_true ≥ Kj. Sound. (Order: kr and d are
  updated before e, and the new d.l = max(old, (kr·b).l) still lower-bounds δ
  since kr.l ≤ KR and b.l ≤ b.)
- `(B+d·H).l > (K·G+u·Y·phi).h` with `phi = 1−b/w`: from B+δH = KG+uy−δ(T−H)
  and T−H ≥ uj/(Rw₀) (Jensen), δ(T−H) ≥ b·uy/w₀, so B+δH ≤ KG+uy(1−b/w₀);
  the code's w = 1−s.l ≥ w₀ makes phi ≥ phi_true (conservative), and all
  interval ends point outward. Sound.
- `cap2 = mn(e, Y·R/kr.l) + A·excess.h/K`: retains j ≤ min(e, Y/K) (note:
  "retain j ≤ min(e,Y/K) from ADAPTIVE_REINSERT"); Y.h·R.h/kr.l ≥ j since
  kr.l ≤ KR; the negative-excess product takes the A.l corner (operator*
  four-corner rule), which is the conservative direction for a negative
  factor; division by κ matches the note's cap2 formula. Sound.
- Final Y update `Y = mn(Y, K·R·H/u·(1−lo(sqrt(b/upper.h))))`: from
  uj/(RH) ≤ 1−√(b/[1−A(1+T)/y]) (STRICT_RECORD's Jensen bound on 〈ℓ〉);
  upper.h ≥ upper_true and b.l ≤ b_true make the sqrt factor conservative;
  κ, R.h, H.h, u.l all point outward. Sound.
- `a.l > L.h` test, `den` test, `e.h ≤ 0` test: consistent with L.h ≥ S ≥ a.
- Removed vs the 04:36 version: the DEEP_WEIGHT shift loop, the tm/required
  block, the strict-only `Y = mn(Y,(2A(1+ymax)+R·K·(1−b)·H)/(1+u))` update,
  and 6 of the 12 refinement passes. Removals weaken only.

## 6. Stronger inequalities found (non-blocking; checker already PASSes)

1. **The H block leaves strength on the table.** The bound
   Φ(s) = I(s) + I(s)²/(2N) + [s²/2−(L−a)]/M(s)² is valid for *every*
   s ∈ [0,a] (step 5 of §4 does not require the bracket to be nonnegative).
   The code evaluates only s₀ = sqrt(2(L−a)), where the bracket vanishes.
   Analytically Φ′(s₀) = −(s₀/M²)(I/N) < 0, and numerically the maximizer
   satisfies s_opt < s₀ in 3000/3000 samples, with mean relative gain 0.16%
   and max 1.25% (max absolute 3.8e−2). A grid of s values below s₀ (with
   careful one-sided handling of the now-signed bracket: penalty upper end
   L.h−a.l, s² lower end) would strengthen the test.
2. **G bound 1 can use the exact integral.** ∫₀^L h = ½(L²/2 − RL +
   R²log(1+L/R)) instead of the Jensen bound L³/(2(3R+2L)); the Jensen gap
   reaches 4.0% relative (max abs 1.9e−3) over the box. An upper bound on
   log(1+x) (e.g. the alternating truncation x − x²/2 + x³/3) keeps it
   outward-rounded.
3. **L can be tightened** from the 3-term truncation to the exact
   N(1−e^{−t/N}) computed with outward rounding (gap ≤ 1.9e−5, rel ≤ 0.004%)
   — negligible but free.
4. The removed DEEP_WEIGHT loop is pointwise dominated by the new block at the
   same M (new wins 20000/20000 random samples), supporting its removal.

## 7. Objections

**Blocking: none.**

Non-blocking:

1. **Note phrasing of the shift condition.** "For any s ≥ 0 with s² ≥ 2(L−a)
   and s ≤ a" does not say which L, a (true values vs bounds). What the
   derivation needs is s² ≥ 2(S−a_true) with S the true hazard sum; the code's
   s₀² = 2(L.h−a.l) implies it. Sound as coded, but the note should state the
   condition in terms of the bounds actually used.
2. **Pair-product numerator asserted in one sentence.** "The quadratic
   numerator at a root child is the sum of pair products of preceding hazards
   (LAST-SPLIT §2)" compresses a real mapping: LAST-SPLIT §2's identity
   Σ g_j(1+p_{j−1}) = p_i t + Σ a_j p_{j−1} plus FIRST_GLOBAL's restriction of
   the intensity sum to l < i at a first-level child. I verified the structure
   and the Cauchy bound αp²/2, but the note should spell out why the own-rank
   cross term a_i·p_{i−1} is absent from the numerator at a root child.
3. **Inherited box ranges not restated.** The c, u, H ranges and the outer t
   box [7/32, 9/16] are inherited from STRICT_RECORD ("Use the conventions of
   STRICT_RECORD"); the yy range [0,3] is justified only inline (Kj ≤ κt < 3).
   Fine, but a one-line citation list would help.
4. **Opening sentence reads as an input, is an output.** "An attaining seller
   must satisfy 45/128 < log(1/F₁) < 13/32" is the checker's *result* (the
   uncovered gap between the two runs in `main()`), not a hypothesis; the
   wording could mislead a reader into thinking it was assumed.
5. **Scope dependency on k = 8 exactly.** Every finite correction (L, α,
   (N−1)/(2N), I²/(2N), the AM-GM count) uses N = k−2 = 6 suffix ranks. The
   note states k = 8; anything re-using this checker for k ≥ 9 must redo all
   five with N = k−2. STRICT_RECORD.md's k ≥ 8 claims do not carry over.
6. **Mid-review edits.** The 04:36 → 04:38 changes (removal of the DEEP_WEIGHT
   shift loop with the lg+lg²/(2N)+lg³/(6N²) correction, the tm/required
   block, and half the refinement passes) happened while this review was in
   progress. I analyzed the removed product correction and found it valid in
   principle for k = 8 (AM-GM over exactly the six suffix ranks, zeros
   contributing factor 1; N[(1+x)^{1/N}−1] = L + L²/(2N) + L³/(6N²) + … with
   positive remainder; g(n) = n[(1+x)^{1/n}−1] decreasing in n so a count
   ≤ 6 only strengthens). I found no soundness defect in it; the removal appears
   to be simplification (the new block dominates it pointwise, §6.4). The
   reviewed hashes are in the header; if the files change again this review
   must be re-run.
7. **Accepted without full re-derivation (outside focus):** the note's claim
   that RECORD_PRICE (1) retains (1+u)y ≥ (2+R)A(1+T) at ties ("additional
   parents at c have nonnegative scores"), and the inherited weak-record box
   ranges. Both are plausible and consistent with the cited notes but were not
   independently re-proved here.

## 8. Conclusion

The finite G and H corrections in the reviewed version are mathematically
sound: the L bound, the α = (N−2)/(N−1) pair-product gain correction with both
code bounds, the (N−1)/(2N) denominator correction, and the left-rectangle H
bound H ≥ I + I²/(2N) with M = R+sqrt(2(L−a)) all re-derive cleanly, the
left-rectangle error inequality e ≥ (∫g)²/2 per rectangle (g nonincreasing) and
its Cauchy aggregation to I²/(2N) are proved and numerically confirmed, all new
interval directions are one-sided correct, and both the padded build and the
nextafter replay reproduce PASS 1035406 exactly as the note claims. The
strongest available improvements (§6) are worth perhaps 0.2–4% on individual
bounds and are not needed for the current PASS.
