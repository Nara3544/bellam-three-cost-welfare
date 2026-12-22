# Second independent audit of `nine-lab/composition/README.md`

**Auditor role.** Review sub-agent. Second independent audit, after repairs.
Task: test the author's rebuttal of the first audit (`../composition-audit/README.md`).
Do not trust the rebuttal; verify each claim against the cited sources.

**What I did not check.** I did not run any C++ cover, did not re-derive any
interval arithmetic, did not verify the eight-cost cubes, and did not
independently prove any inherited lemma. I read the cited sources and checked
the logical links between them. All verdicts are about the *composition*
(hypotheses → conclusion), not about the truth of the sources themselves.

**What I did.** Read all cited files end-to-end. Re-derived the six bullets of
order-dual-cover §1.1 from the cited sources. Wrote an exact-rational test
(`test_task1_inequalities.py`, stdlib `Fraction` only) for the general-seller
inequalities; 5000 random sellers, all pass.

---

## Task 1: order-dual-cover §1.1 — the six bullets

**Verdict: PROVED.** All six bullets re-derive from the cited sources.
Notation clashes are real but handled explicitly in the cover.

### Bullet-by-bullet derivation

**Bullet 1: `b≤s` and `m<T(s−w)=Ts(1−ω)`.**
- `b≤s`: general-inactive-transfer README §1 states "inactivity ends at a block
  boundary and c_j ≤ s < c_{j+1}" (line 27). With b=c_j, this gives b≤s.
- `m<T(s−w)`: general-inactive-transfer §1 states "live activation implies
  E(s)=q(s−w)>M/K" (line 28). So M/q < K(s−w). The aligned mean satisfies
  M'≤M (line 30: "The aligned mean is M'≤M"), so m'=M'/q ≤ M/q < K(s−w) <
  T(s−w) since K<T. The cover's m is this m'.

**Bullet 2: `q(1−ω)>69/200`.**
- w = Σ_{ℓ=1}^{j} (f_ℓ/q)·c_ℓ ≤ b·Σ(f_ℓ/q) = b·(q−f₀)/q = b·(1−Q) where
  Q=f₀/q. So w/b ≤ 1−Q, hence Q ≤ 1−w/b, hence f₀ = qQ ≤ q(1−w/b).
- Since b≤s, w/b ≥ w/s, so 1−w/b ≤ 1−w/s = 1−ω. Thus f₀ ≤ q(1−ω).
- BLOCK_TRANSFER.md line 46: "In fact q>69/200" where its q is f₀ (zero-cost
  mass). The cover acknowledges this: "(its zero-cost mass q is f₀ here)"
  (order-dual-cover README line 46). So q(1−ω) ≥ f₀ > 69/200.

**Bullet 3: `1/q≤(T+1)R`.**
- Score at each live cutoff ≤ K+1 (since γ_9<γ_8, the canonical test caps
  n_K at K+1). High equality: 1 = S_high ≤ (K+1)·Σ_live f_{j+i}(1−c_{j+i}).
- general-inactive-transfer §1 line 33: "Each original high weight satisfies
  f_{j+i}(1−c_{j+i}) ≤ qW_i" where W_i=a_iY_i. So 1 ≤ (K+1)q·Σa_iY_i =
  (K+1)qR. Hence 1/q ≤ (K+1)R < (T+1)R.

**Bullet 4: `1/q≥(T+1)/T`.**
- PREFIX_REDUCTION.md §0 gives the telescoping identity 1/q−1 = Σa_i/P_i.
  Since Y_i = (1−c_i)/P_i ≤ 1/P_i, we have R = Σa_iY_i ≤ Σa_i/P_i = 1/q−1.
- From bullet 3: R ≥ 1/(q(K+1)). So 1/q−1 ≥ 1/(q(K+1)), which rearranges to
  1/q ≥ (K+1)/K. Since K<T, (K+1)/K > (T+1)/T.

**Bullet 5: `1≤t≤T(s−w)/m`.**
- t = T·A·c_ℓ/m for inactive c_ℓ ≤ b ≤ s, with A=1−w/s. So t ≤ T·A·s/m =
  T(s−w)/m. And T(s−w)/m > 1 from bullet 1.
- t<1 gives zero charge (the positive part (1−t^{−1/j})_+ vanishes), so the
  worst case is t≥1. Correct.

**Bullet 6: `μ≥0`.**
- AM-GM on the N live hazards: Π(1−a_i)=q, so Σa_i ≤ N(1−q^{1/N}).
- Y_i ≤ Y_1 = 1−s, so R = Σa_iY_i ≤ (1−s)Σa_i ≤ (1−s)N(1−q^{1/N}).
- m = 1/q−1−R+w ≥ 1/q−1+w−(1−s)N(1−q^{1/N}) = m_low. So μ=m−m_low ≥ 0.

### Notation clashes

| Symbol | Cover meaning | Wave3 meaning | Handled? |
|---|---|---|---|
| q | F(c_j) | f₀ (zero-cost mass) in BLOCK_TRANSFER | Yes, cover line 46 |
| j | number of inactive ranks (=2) | rank index in BLOCK_TRANSFER | Yes, distinct scopes |
| l | (not used in cover) | last inactive rank in LIVE_BLOCK | N/A |
| m | m'=M'/q (aligned) | M/q (original) | Yes, cover uses aligned |
| b | c_j (largest inactive cost) | a_j (hazard) in ORDER_ROWS | Different files, no clash |

### BLOCK_TRANSFER hypotheses for j=2, k=9

- **Attaining seller**: composition §2 establishes existence. ✓
- **k≥8**: k=9. ✓
- **At least one inactive rank**: j=2 means ranks 1,2 inactive, so l≥2>0. ✓
- **Odds cap**: BLOCK_TRANSFER uses L=111/20=5.55. K<448146/100000≈4.48<5.55. ✓
- **Does not assume j=1**: The general transfer (1) is stated "For any 1≤j≤l"
  (BLOCK_TRANSFER line 3). The absolute mass consequence q>69/200 uses j=1
  (line 46: "Use j=1 so b=c₁"), but this only requires rank 1 to be inactive
  (l≥1), which holds when j=2. So BLOCK_TRANSFER does not exclusively assume
  j=1. ✓

### Exact-rational test

`test_task1_inequalities.py` tests on 5000 random sellers (not necessarily
attaining) the inequalities that hold for general sellers:
- w ≤ (1−Q)·b
- f₀ ≤ q·(1−w/b) and f₀ ≤ q·(1−w/s) when b≤s
- 1/q−1 = Σa_i/P_i (telescoping)
- R ≤ 1/q−1 (since Y_i ≤ 1/P_i)
- AM-GM: Π(1−a_i) ≤ (1−Σa_i/N)^N
- R ≤ (1−s)·Σa_i when all Y_i ≤ 1−s

All pass. These confirm the algebraic inequalities are valid for arbitrary
sellers, independent of the attaining property.

---

## Task 2: The stationarity argument (Z_b=C_b)

**Verdict: PROVED.** The frozen-certificate argument is sound.

The composition §3 states:
> "Freeze the maximising tree of the attaining pair and move one hazard both
> ways. The frozen score is at most the canonical score, which is at most 1 at
> the odds K for every admissible seller, and it equals 1 at the start. It is
> differentiable along the motion, because zero gaps stay zero. So its
> derivative is zero."

### (a) Is the motion admissible for small steps of both signs?

**Yes.** The motion varies hazard b=a_j holding all Y_i fixed (ORDER_ROWS.md
line 18: "vary b holding all Y_i fixed, a two-sided motion even at ties").
Since a_j∈(0,1), small steps of either sign keep a_j∈(0,1). Costs c_i for i≥j
change because P_i includes factor (1−b), but the split-base-audit §1 states:
"At a common parent, v−c_j=xP_j l. This difference scales by 1−b, so a zero gap
remains zero throughout the hazard motion. Profit ties therefore do not require
a strict-gap limiting argument." Strict positive gaps remain positive for
sufficiently small steps by continuity.

### (b) Can a gain (v−c)_+ change sign to first order?

**No.** For i≥j, v−c_i scales by (1−b), so zero gaps stay zero and positive
gaps stay positive for small steps. For i<j, c_i does not depend on b (P_i for
i<j excludes the factor (1−b)), so v−c_i is unchanged. The split-base-audit
confirms: "zero gaps stay zero" (§1, "Ties, zero-gain edges").

### (c) Does the frozen score stay a lower bound of the canonical score?

**Yes.** TERMINAL_GLOBAL.md lines 30-33: "At every positive maximum in the
canonical recursion fix a maximizing argument... This finite tree yields a lower
bound on the high score whenever its chosen arguments remain allowed: take each
fixed argument instead of maximizing, and use nonnegativity at discarded
children. At the attaining seller the bound equals one. All nearby sellers have
high test ≤1 at this same K by the definition of γ_k."

The canonical score maximizes over arguments at each node; the frozen score
fixes them. So frozen ≤ canonical ≤ 1 (since any k-cost seller has high test
≤1 at K=γ_k/(1−γ_k)). At the base point, frozen = canonical = 1 (the frozen
tree is the maximizing tree). So the frozen score has a local maximum at the
base, hence derivative zero. This is the standard envelope argument.

### Caveat

The split-base-audit README open point 2 (line 384-386) states:
> "If the attaining two-sided stationarity hypothesis is removed, the first
> unsupported inference is the step from (A) to the displayed ORDER_ROWS LHS.
> The minimal repair is to add Z_b=C_b."

The composition now provides the Z_b=C_b argument. The argument is correct but
terse; it relies on the frozen-certificate framework of TERMINAL_GLOBAL which
is itself an inherited input (§4 item 7).

---

## Task 3: The existence argument

**Verdict: PROVED.** Valid and not circular.

The composition §3 states:
> "A minimizing staircase exists. The attaining seller is itself a staircase
> with hazards in (0,1) and x∈(0,1), and no staircase has a value below γ_9.
> FAMILY-INTERIOR proves existence separately."

### Derivation

1. Composition §2 establishes an attaining adverse pair exists (from γ_9<γ_8
   and the exact witness).
2. The case table (§3) excludes j=1,...,8. So j=0: all positive profits equal.
3. With equal profits, the seller is a staircase: a_i=f_i/F_i∈(0,1) and
   c_i=1−(q/F_i)(1−s) with s=1−Y_1∈(0,1). This is ACTIVE_REDUCTION step 4.
4. Every staircase is an admissible instance, so γ_9 ≤ (value of any
   staircase). Hence no staircase has value below γ_9.
5. The attaining seller (a staircase) achieves value γ_9. So γ_9 = min over
   staircases = τ_D^(9), and the minimum is attained.

### Circularity check

The argument uses "the attaining seller is a staircase" which depends on j=0
being resolved. The j=0 resolution chain is: order-bridge → drop-uniform cover
→ ACTIVE_REDUCTION step 4. None of these assume the existence of a minimizing
staircase. ACTIVE_REDUCTION step 4 concludes K≥K_D^(k) (i.e., γ_9≥τ_D^(9))
without assuming attainment of the diagonal minimum. So there is no circularity.

FAMILY-INTERIOR provides an independent existence proof (its Theorem item 2:
"the family infimum is attained in the open domain"). This is a secondary
backup, not the primary argument.

---

## Task 4: O3, O4, O5

### O3 — arithmetic certification

**Verdict: RESOLVED for the programs actually used.**

O3 targets `wave3/teamB_localization/verify_order_split.cpp` (fixed-margin
lo/hi, no runtime IEEE checks). The composition §3 j=0 row uses
`general-lab/drop-uniform/verify_order_split_drop_uniform.cpp` and
`all-finite-active-replay/verify_order_split_all_finite.cpp` instead.

Both programs have:
- **Outward one-ulp rounding**: `lo()`/`hi()` use bit manipulation equivalent
  to `nextafter` (drop-uniform.cpp lines 21-30; all-finite.cpp lines 21-30),
  not fixed margins.
- **Start-up checks**: `main()` checks `is_iec559`, `FLT_RADIX==2`,
  `DBL_MANT_DIG==53`, `DBL_MIN_EXP==-1021`, `DBL_MAX_EXP==1024`,
  `FLT_EVAL_METHOD==0`, `fegetround()==FE_TONEAREST`, gradual underflow
  (`smallest_normal*half>0`), and `bit_layout()` (drop-uniform.cpp lines
  255-262; all-finite.cpp lines 252-259).

So O3 does not apply to the programs the composition actually relies on.

### O4 — run-evidence hygiene

**Verdict: RESOLVED.**

- drop-uniform TRANSCRIPT.md records all 30 PASS lines (PASS 0 through PASS 29)
  with node counts, total 9,473,002 outer nodes.
- all-finite-active-replay ORDER_SPLIT_ALL_FINITE_TRANSCRIPT.md records all 30
  PASS lines, total 12,413,588 outer nodes.

Both transcripts include provenance notes (source SHA-256, compiler flags,
machine class). The first audit's complaint ("24 of 30 slices lack archived
logs") was about the *original* wave3 program, not these two.

### O5 — which ORDER_ROWS/ORDER_SPLIT statements still lack derivation

After reading rows-audit, split-base-audit, sharpenings, and uniform-bounds:

| Statement | Status |
|---|---|
| ORDER_ROWS (1) row identity | Re-derived in split-base-audit §1, conditional on Z_b=C_b (now argued in composition §3) |
| ORDER_ROWS flow e=t−UW | Re-derived in rows-audit §2 |
| ORDER_ROWS root rectangles W≥log(1+t/(U+y−y_m)) | Re-derived in rows-audit §3 |
| ORDER_ROWS n_j≥N, p_j≤p | Re-derived in rows-audit §5 |
| ORDER_ROWS J_j expression | Derived in split-base-audit §1 |
| ORDER_ROWS "Uniform positivity" (line 58) | **STILL OPEN** — stated as open in the source; handled computationally by the drop-uniform cover instead |
| ORDER_SPLIT lines 3-47 (setting, base eq) | Re-derived in split-base-audit §2-3, conditionally |
| ORDER_SPLIT lines 49-85 (nmax, W≤w, e≤m, bracket) | Re-derived in uniform-bounds §3-7 |
| ORDER_SPLIT lines 86-101 (gain corrections) | Re-derived in split-base-audit §4 |
| ORDER_SPLIT lines 102-158 (sharpenings) | Re-derived in sharpenings §3-6; OB-1 (maxsum) resolved in OBJECTIONS.md |

**The one statement of ORDER_ROWS.md/ORDER_SPLIT.md that still has no written
analytic derivation is "Uniform positivity" (ORDER_ROWS.md line 58).** The
source itself says "Uniform positivity is open." The composition handles this
by using the computer cover (drop-uniform) to exclude the first strict drop,
rather than proving uniform positivity analytically. This is a valid
replacement strategy but should be acknowledged.

Additionally, the following *inputs* to ORDER_ROWS/ORDER_SPLIT are cited but
not re-derived (listed in sharpenings §8 and OB-2): TAIL_MOTION (1), TOP_FLOOR
multiplier estimate, DIAGONAL_TELESCOPING (14), PREFIX_INTEGRAL F/add,
HYBRID_BOX §6 covariance loss, ADJACENT_MARGIN B_i structure, FULL_ORDER
chamber premises. These are inherited inputs, not gaps in ORDER_ROWS/ORDER_SPLIT
themselves.

---

## Task 5: Is anything still missing from §4?

**Verdict: One omission.**

The first audit listed 9 missing inherited inputs. Checking each against the
current §4:

| # | Input | In §4? |
|---|---|---|
| 1 | f₀>69/200, C<200/69 (BLOCK_TRANSFER) | Yes, item 4 |
| 2 | b<29/100 (SPARSE_FLOW) | Yes, item 5 |
| 3 | Q>3/4 (FIVE_CONTACT) | Yes, item 5 |
| 4 | INACTIVE_STATIONARY, INACTIVE_BYPASS, FINITE_GAIN, RECORD lemmas, etc. | Yes, items 5-6 |
| 5 | FULL_ORDER dependency chain | Yes, item 7 |
| 6 | DIAGONAL_TELESCOPING | Yes, item 7 |
| 7 | **FAMILY-INTERIOR** | **No** — only referenced indirectly via k9-middle I1 |
| 8 | TRUE-RADIAL | Yes, item 8 |
| 9 | Eight-cost r≤4 cubes | Yes, item 5 |

**FAMILY-INTERIOR is not explicitly listed in §4.** The composition §3 mentions
it ("FAMILY-INTERIOR proves existence separately") and k9-middle I1 cites it,
but §4 item 8 only says "statements I1–I5 of k9-middle, with TRUE-RADIAL for
the value formula." Since the existence argument in §3 now primarily relies on
the attaining-seller-is-a-staircase argument (not FAMILY-INTERIOR), this is a
minor omission — but if FAMILY-INTERIOR is cited anywhere in the proof chain,
it should be listed.

---

## Summary verdict table

| Task | Verdict | Notes |
|---|---|---|
| 1. order-dual-cover §1.1 six bullets | **PROVED** | All re-derive; notation clashes handled; BLOCK_TRANSFER hypotheses hold for j=2,k=9 |
| 2. Stationarity (Z_b=C_b) | **PROVED** | Frozen-certificate argument sound; motion admissible both signs; no sign change to first order |
| 3. Existence of minimizing staircase | **PROVED** | Valid, not circular; depends on j=0 resolution |
| 4. O3/O4/O5 | **RESOLVED** (O3,O4); **one open item** (O5: "Uniform positivity") | O3,O4 don't apply to the new programs; O5's "Uniform positivity" remains analytically open but is handled computationally |
| 5. §4 missing inputs | **One omission** | FAMILY-INTERIOR not explicitly listed |

## Most serious remaining problem

The **j=0 chain** still rests on the largest number of inherited,
not-fully-re-derived inputs: FULL_ORDER chamber premises, TAIL_MOTION (1),
TOP_FLOOR, DIAGONAL_TELESCOPING (14), PREFIX_INTEGRAL, HYBRID_BOX covariance
loss, and ADJACENT_MARGIN. These are listed as inherited in §4 item 7 but their
analytic proofs have not been independently re-derived by any audit. The
"Uniform positivity" statement in ORDER_ROWS.md remains analytically open and
is handled only by the computer cover. If any of these inherited inputs has a
subtle flaw, the entire j=0 row (and hence the existence argument and the
final equality γ_9=τ_D^(9)) falls with it.

A secondary concern: the stationarity argument (Z_b=C_b) is correct but very
terse in the composition. It relies on the frozen-certificate framework of
TERMINAL_GLOBAL, which is itself inherited. A reader cannot verify the
argument without reading TERMINAL_GLOBAL.md's unfolding convention.

---

## Coordinator follow-up, 2026-12-22

- "Not independently re-derived by any audit" is too strong. EXPOSURE,
  TERMINAL_GLOBAL, TAIL_MOTION, FIRST_GLOBAL, TOP_FLOOR, SPLIT_JOINT, UNIFORM,
  FULL_ORDER, HYBRID_BOX, LIVE_BLOCK, BLOCK_TRANSFER and INACTIVE_TRANSFER each
  have a `*_REVIEW.md` in `wave3/teamB_localization/`. Those are AI reviews of
  the versions of that time. For TOP_CONTACT, PREFIX_INTEGRAL, ADJACENT_MARGIN
  and DIAGONAL_TELESCOPING no separate review file was found.
- Task 1, bullet 4 writes the original profit (1−c_i)/P_i. The aligned Y_i is
  used in the cover. It is at most 1−s<1≤1/P_i, so the conclusion is the same.
- BLOCK_TRANSFER's L=111/20 is K+1 at the odds cap 91/20, not a cap on K.
- The computer cover for j=0 replaces uniform positivity. It is not a remaining
  assumption.
- FAMILY-INTERIOR is now listed in §4.
