# Audit of LOW_PAIR.md: paying for the second low cost from the seven-cost slack

**Reviewed file.** `unified-k/eight-lab/LOW_PAIR.md` (2,282 bytes, 45 lines).
**Reference documents.** `seven-cost/INACTIVE-ONE.md`, `finite-support/THEOREM.md`,
`six-cost/INACTIVE.md`, `unified-k/wave3/teamB_localization/LIVE_BLOCK.md`,
`unified-k/wave3/teamB_localization/PREFIX_BUDGET.md`, `unified-k/eight-lab/README.md`.
**Method.** Independent re-derivation of every displayed formula; exact rational
arithmetic for all numeric claims; numerical grid search for the condition-(1)
analysis. No git, no delegation, single core.

---

## Verdict

The local algebra of LOW_PAIR — the shading majorant on [c,b], its monotonicity,
the denominator identity, the coefficient bounds under (1), the Jensen weight
identities, the concavity claim, and every numeric inequality — **re-derives
correctly**. I verified each one independently (details in §2).

Two **load-bearing gaps** prevent the note from being a complete proof:

- **O1.** The per-cost re-derivation of the INACTIVE-ONE §2 shading bound for each
  d ∈ {c,b} is asserted ("use t_d as in INACTIVE-ONE §2 with d replacing c") but
  never carried out. There is a structural reason this is nontrivial: in
  INACTIVE-ONE the denominator E(Ū_i) at each aligned cutoff contains exactly one
  low positive cost; in LOW_PAIR it contains two. The one-cost algebraic
  manipulation does not obviously survive this change, and the mass factor qw/d
  does not equal the actual atom mass f_d when j=2 (the weight correction fixes
  the mass but not the interlocked algebra).
- **O2.** The strict-equality sharpening of INACTIVE-ONE §4 (J ≤ (K+1)/(K_*+1))
  is derived for the one-cost raw comparison. LOW_PAIR invokes it ("Apply §§3
  onward unchanged… hence J<1") after a Jensen step that modifies the t-dependence
  of the comparison. The propagation of the T−K slack through the two-cost
  Jensen-averaged comparison is not shown.

Six further objections (O3–O8) cover a notational collision on h, an untreated
endpoint, a misattributed logical dependency, two widenings of condition (1), and
the thin numeric margin. Condition (1) is **not automatic** under the existing
constraints (§4) and **can be widened** (§5).

---

## 1. Setup and normalization check

LOW_PAIR sets q = F(c₂) = f₀+f₁+f₂, Q = f₀/q, u = f₁/q, v = f₂/q (so Q+u+v = 1),
w = uc+vb = (f₁c+f₂b)/q, the conditional mean of {0, c, b} given cost ≤ b.
This matches the j=2 specialization of `six-cost/INACTIVE.md` §1 (q = F(c_j),
w = Σ_{i≤j} f_ic_i/q). ✓

h = H/(KqQ) = H/(Kf₀) since qQ = f₀. This matches LIVE_BLOCK's h = M/(qK) with
LIVE_BLOCK's q = f₀ and M = H. ✓

n(c) = K(1−h/c): from LIVE_BLOCK, n(v) = max(0, K−M/(f₀v)) for v ≤ c₁, so
n(c₁) = K−H/(f₀c) = K(1−h/c). Since h < c (LIVE_BLOCK via INACTIVE_TRANSFER),
n(c) > 0 and the positive part is inactive. ✓

**Normalization objection (part of O3).** LOW_PAIR writes "Use seven-cost/
INACTIVE-ONE notation" but defines h = H/(KqQ), whereas INACTIVE-ONE §3 defines
h = ξ/(M+ξ) as the cone parameter. These are different quantities. LOW_PAIR's h
appears in n(c) = K(1−h/c) and in condition (1); INACTIVE-ONE's h appears in the
§3 cone test that LOW_PAIR invokes by "Apply §§3 onward unchanged." The same
letter denotes two unrelated quantities in the same proof chain. This is a
collision that could mask an error and should be fixed (e.g., rename the LIVE_BLOCK
h or the cone parameter).

---

## 2. Verified correct: shading majorant and monotonicity

**Shading majorant on [c,b].** For buyer value z ∈ (c, b], the costs strictly
below z are {0, c}. E(z) = f₀z + f₁(z−c) = q[Qz + u(z−c)]. The only nonzero
shading term is from c, with coefficient n(T_c(z)) ≤ n(c) (THEOREM.md gives
T_i(v) ≤ d_i; n is nondecreasing). Hence

    n(z) ≤ K + [u(z−c)n(c) − H/q] / [Qz + u(z−c)].

**Derivative numerator.** Writing g(z) for the fraction, g = N/D with
N = u·n(c)·z − uc·n(c) − H/q, D = (Q+u)z − uc. Then
N′D − ND′ = u·n(c)·(−uc) − (−uc·n(c) − H/q)(Q+u) = uQc·n(c) + (Q+u)H/q.
Matches LOW_PAIR exactly; verified by finite differences at 200 random points. ✓
All terms positive, so g is strictly increasing on [c,b]. ✓

**Value at c.** g(c) = −H/(qQc) = −H/(f₀c), so K+g(c) = n(c). For z < c the only
gain is from cost zero (coefficient vanishes), n(z) = K−H/(f₀z) increasing, so
n(c) bounds all earlier scores. ✓

**Denominator identity at b.** Qb + u(b−c) = (Q+u)b − uc = b(1−v) − uc = b − w.
Verified exactly. Therefore

    n(b) ≤ K − H/(q(b−w)) + u(b−c)n(c)/(b−w),

matching LOW_PAIR's displayed inequality. ✓

**Chain Q < 1−w/b ≤ a.** 1−w/b = Q + u(1−c/b) > Q strictly (u > 0, c < b).
a = 1−w/s̄ ≥ 1−w/b since s̄ ≥ b (LIVE_BLOCK: b = c_l ≤ first live cutoff).
Verified at 200 random points. ✓ (LOW_PAIR states Q ≤ 1−w/b; the strictness
Q < 1−w/b is load-bearing for the strict n(c) bound below and should be noted.)

---

## 3. Verified correct: coefficient bounds under (1)

**n(c) < T − H/(qac) is automatic — it does not need (1).** (See O5.)
n(c) = K − H/(qQc). Then

    [T − H/(qac)] − n(c) = (T−K) + (H/(qc))(1/Q − 1/a) > 0,

since T > K (T − K ≥ T − k = 8173/100000 > 0) and a > Q (so 1/Q − 1/a > 0).
Verified at 200 random points. ✓

**n(b) < T − H/(qab) follows from (1).** Since a ≥ (b−w)/b we have ab ≥ b−w, so
−H/(q(b−w)) ≤ −H/(qab), and

    n(b) ≤ K + u(b−c)n(c)/(b−w) − H/(qab).

It suffices that K + u(b−c)n(c)/(b−w) < T. Now
u(b−c)n(c)/(b−w) = K·u(b−c)(1−h/c)/(b−w) ≤ k·u(b−c)(1−h/c)/(b−w) < T−k
by (1), so K + u(b−c)n(c)/(b−w) < K + T − k ≤ T. ✓

**Aligned-mean replacement.** The aligned mean Ĥ ≤ H (alignment lowers active
costs). Since −Ĥ/(qad) ≥ −H/(qad), the bounds n(d) < T−H/(qad) imply
n(d) < T−Ĥ/(qad). ✓ Correct as stated.

**Coefficient ordering.** t_d = min{1, Ĥ/(Tqad)} is decreasing in d, so
t_c ≥ t_b and T(1−t_c) ≤ T(1−t_b). The sequence 0, T(1−t_c), T(1−t_b), T+1, …,
T+1 is nondecreasing. Verified exactly. ✓

---

## 4. Condition (1) is NOT automatic

(1) is k·u(b−c)(1−h/c)/(b−w) < T−k, with T−k = 8173/100000 ≈ 0.08173.

Numerical grid search over Q > 51/64, u, v > 0, c/b ∈ (0,1), h/c ∈ (0,1) found
**thousands of parameter combinations satisfying all stated upstream constraints
(Q > 51/64, h < c, b ≤ s̄, K ≤ k) where (1) fails**. The LHS can reach ≈ 0.90,
over 10× the available slack T−k ≈ 0.082. Example: Q = 0.80, u = 0.13, v = 0.07,
c/b = 0.05, h/c = 0.5 gives LHS ≈ 0.30.

The reason: u(b−c)/(b−w) = u(b−c)/(Qb + u(b−c)) can approach 1 when u(b−c) ≫ Qb,
which happens for small c/b and large u. The constraint Q > 51/64 bounds u < 13/64
but does not prevent this.

LOW_PAIR acknowledges this ("It leaves smaller c/b when (1) fails. No new
subdivision is claimed."), but the **scope of the exclusion** — only the subregion
where (1) holds, not the full l=2 branch — should be stated in the opening, not
only in the closing paragraph. As written, the title and framing ("Sufficient
exclusion") are accurate but easy to overread.

---

## 5. Condition (1) can be widened

**(a) K-version.** What the n(b) bound actually needs is
K·u(b−c)(1−h/c)/(b−w) < T−K, not the k-version. For any fixed K < k this is
strictly weaker (K·X ≤ k·X and T−K ≥ T−k). The k-version is the tightest
*uniform* condition over K ≤ k, but for a specific K the K-version excludes
strictly more configurations. LOW_PAIR does not mention this.

**(b) Exact H-term condition.** LOW_PAIR bounds −H/(q(b−w)) ≤ −H/(qab) (using
ab ≥ b−w) and then requires K + u(b−c)n(c)/(b−w) < T. The necessary-and-sufficient
condition for n(b) < T−H/(qab) is strictly weaker:

    K + u(b−c)n(c)/(b−w) − T < (H/q)·(1/(b−w) − 1/(ab)).

The RHS is positive whenever s̄ > b strictly (so a > (b−w)/b and ab > b−w).
Numerical exploration (grid over c/b, b, Q, u, s̄, H, q) found that this exact
condition holds in ≈ 72% of grid points where (1) fails (4,826 of 6,734), with
the H-term gap reaching ≈ 3.5 — far larger than T−k. The physical domain
(attaining-seller constraints from LIVE_BLOCK and siblings) may restrict how much
of this widening is realizable; that requires further analysis. But the note
should at least record that (1) is a convenience, not a necessity.

---

## 6. Objections

### O1 (load-bearing): the per-cost §2 re-derivation is asserted, not shown

The Jensen step requires that for each d ∈ {c,b}, the INACTIVE-ONE §2 shading
bound holds with d replacing c. LOW_PAIR compresses this into two sentences:
"For each low cost d in {c,b} use t_d as in INACTIVE-ONE §2 with d replacing c"
and "At each aligned cutoff the §2 shading bound is thus the sum of the two
one-cost expressions with weights uc/w and vb/w."

The algebra of the weight decomposition **does** check out (verified exactly):
(qw/c)·(uc/w) = qu = f₁ and (qw/b)·(vb/w) = qv = f₂; the weights sum to 1; and
E(t) = T(1−t)(αt−1) with α = TqU_i/(M+ξ) satisfies E″(t) = −2Tα < 0 when
U_i > 0, so Jensen gives the combined bound ξE(t̄) with
t̄ = (uc·t_c + vb·t_b)/w — exactly the INACTIVE-ONE §2 form with T for K_* and
t̄ for t. The cone test of §3 is uniform over t ∈ (0,1), so t̄ is covered. ✓

**However**, the per-cost §2 bound itself is never re-derived, and there is a
structural obstruction to taking it on faith:

1. **The denominator E(Ū_i) contains two low positive costs in LOW_PAIR, one in
   INACTIVE-ONE.** The §2 manipulation divides by q/(1+ξ) and uses alignment
   identities that relate E(Ū_i) to q. With both c and b below Ū_i, E(Ū_i) has an
   extra term f₂(Ū_i−b) (or f₁(Ū_i−c)) that is absent in the one-cost case. The
   substitution "replace c by d" does not address this.
2. **The mass factor qw/d ≠ f_d when j=2.** In INACTIVE-ONE, w = f₁c/q so
   qw/c = f₁ exactly — the mass factor *is* the atom mass, and the §2 derivation
   may use this identity beyond the explicit mass placement. In LOW_PAIR,
   qw/c = f₁ + f₂b/c > f₁. The weight uc/w corrects the mass factor, but if the
   §2 algebra uses w = f₁c/q (equivalently qw/c = f₁) anywhere else — e.g., in
   the relation between w, c, and the shading-term structure — the one-cost
   expression with d replacing c is not directly valid and the weight correction
   is insufficient.
3. **Below b there is a positive-cost gain from c.** INACTIVE-ONE §2 opens with
   "Below c the only positive gain comes from zero." For d = b this is false:
   below b there is also c. The n(b) majorant LOW_PAIR derives correctly includes
   the extra term u(b−c)n(c)/(b−w); but the §2 *per-unit shading expression* at
   Ū_i for cost b may likewise differ from the one-cost form, and this is not
   analyzed.

**Required to close O1:** an explicit re-derivation of the §2 shading bound for
each d ∈ {c,b} in the two-low-cost aligned picture, showing where E(Ū_i) enters,
why the per-unit bound d·T(1−t_d)[Tqt_dU_i/(M+ξ)−1] is valid despite the second
low cost in E, and why the mass-factor mismatch qw/d ≠ f_d is fully corrected by
the weights. Alternatively, a direct two-cost shading bound that bypasses the
one-cost decomposition.

### O2 (load-bearing): the §4 strictness sharpening is not re-derived for the Jensen-modified comparison

LOW_PAIR concludes: "The raw comparison has strict slack T−K from its constant
term, hence J<1, contradicting attaining high equality." This invokes INACTIVE-ONE
§4's sharpening J ≤ (K+1)/(K_*+1), which is proved there for the **one-cost** raw
comparison with fixed coefficients 0, K_*(1−t), K_*+1, …, K_*+1.

In LOW_PAIR the comparison has **two** low-cost coefficients T(1−t_c), T(1−t_b)
combined through the Jensen-averaged t̄. The §4 argument ("every dominated active
prefix has extra slack at least K_*−K in the raw comparison") may depend on the
specific t-dependence of the one-cost comparison; after Jensen, the t-dependence
is through t̄ = (uc·t_c+vb·t_b)/w, a different function of the low-cost
parameters. The numeric conclusion J ≤ (k+1)/(T+1) = 554400/562573 ≈ 0.9855 < 1
is correct *if* the sharpening propagates, but the propagation is not shown.

**Required to close O2:** verify that the T−K slack at each active prefix
(coefficient T+1 vs true ≤ K+1) survives the Jensen combination unchanged, or
re-derive the sharpened bound directly for the two-cost comparison.

### O3 (moderate): h denotes two different quantities

See §1. LOW_PAIR's h = H/(KqQ) (LIVE_BLOCK) collides with INACTIVE-ONE §3's
cone parameter h = ξ/(M+ξ), which LOW_PAIR invokes via "Apply §§3 onward
unchanged." Rename one of them.

### O4 (moderate): the t_d = 1 endpoint is not treated, and the mechanism differs from INACTIVE-ONE

If t_d = 1 then T(1−t_d) = 0 < n(d) (the actual coefficients are positive, as
LOW_PAIR itself notes), and the fixed-coefficient domination **fails**. In
INACTIVE-ONE the endpoint t = 1 is handled explicitly ("If t=1 the low coefficient
is zero") because n(c) ≤ K_*(1−t) = 0 forces n(c) = 0 there. In LOW_PAIR the
situation is different: t_d = 1 means Ĥ/(Tqad) ≥ 1, so T − Ĥ/(qad) ≤ 0,
contradicting n(d) < T − Ĥ/(qad) together with n(d) > 0. So t_d < 1 is *forced*
by the strict bounds — but by a different mechanism than in INACTIVE-ONE, and the
note does not say this. The endpoint should be addressed explicitly because the
one-cost endpoint argument does not transfer verbatim.

### O5 (minor): n(c) < T−H/(qac) is automatic, not "by (1)"

LOW_PAIR writes "the two coefficients n(c), n(b) are strictly below T−H/(qa c),
T−H/(qa b), respectively, by (1)." As shown in §3, the n(c) bound follows from
K < T and Q < a alone, without (1). Only n(b) needs (1). The current phrasing
misattributes the logical dependency and obscures which half of the argument
actually consumes the slack condition.

### O6 (minor): Q ≤ 1−w/b is strict

Q < 1−w/b strictly (since u(1−c/b) > 0). This strictness is what makes the
automatic n(c) bound strict (§3). LOW_PAIR states "Q≤1−w/b≤a" with a non-strict
first inequality; the strictness should be recorded since it is used.

### O7 (minor): the numeric margin at c/b ≥ 93/100 is thin

The final claim — Q > 51/64 and c/b ≥ 93/100 imply (1) — **verified exactly**:
(568/125)(13/51)(7/100) = 51688/637500 and T−k = 8173/100000, and
51688·100000 = 5,168,800,000 < 5,210,287,500 = 8173·637,500. ✓

However, direct numerical maximization of the LHS of (1) over Q > 51/64,
c/b ≥ 93/100, h/c → 0 gives a worst case ≈ 0.07925 against T−k ≈ 0.08173 — a
margin of ≈ 0.0025, about **3% of the available slack**. The bound chain has two
layers of slack (b−w > Qb strictly, and u/Q < 13/51 strictly), but the total
margin is small. Any future weakening of the upstream Q bound (PREFIX_BUDGET)
or of the c/b threshold would erode it; the note should record the margin.

### O8 (minor): relationship to sibling notes B1/C1 is not situate

B1.md targets the same (j,r) = (2,5) branch from the breaker side; C1.md proves
flat-subregion INACTIVE-MULTIPLE certificates for it. LOW_PAIR takes a third
route (reusing the INACTIVE-ONE cone via the T−k slack). The note does not state
whether its conditional exclusion (under (1)) supersedes, complements, or
conflicts with those siblings' coverage of the same branch. A reader cannot tell
what remains open after all three notes are combined.

---

## 7. Summary table

| # | Severity | Objection | Status |
|---|----------|-----------|--------|
| O1 | Load-bearing | Per-cost §2 shading re-derivation asserted, not shown; E(Ū_i) contains two low costs; qw/d ≠ f_d | Open |
| O2 | Load-bearing | §4 strictness sharpening not re-derived for Jensen-modified comparison | Open |
| O3 | Moderate | h denotes two different quantities (LIVE_BLOCK vs cone parameter) | Open |
| O4 | Moderate | t_d = 1 endpoint untreated; mechanism differs from INACTIVE-ONE | Open |
| O5 | Minor | n(c) bound is automatic, misattributed to (1) | Open |
| O6 | Minor | Q < 1−w/b is strict; stated as ≤ | Open |
| O7 | Minor | Numeric margin at c/b ≥ 93/100 is ≈ 3% of T−k | Open |
| O8 | Minor | Relationship to B1/C1 coverage of the same branch unstated | Open |

**What is solid:** every displayed formula in LOW_PAIR re-derives correctly —
the shading majorant and its derivative numerator, the denominator identity
Qb+u(b−c) = b−w, the chain Q < 1−w/b ≤ a, both coefficient bounds under (1),
the aligned-mean replacement, the coefficient ordering, the Jensen weight
identities and concavity, the cone-range uniformity in t, and every numeric
inequality including (568/125)(13/51)(7/100) < T−k. Condition (1) is not
automatic (§4) and can be widened in at least two ways (§5).

**What is not yet proved:** that the INACTIVE-ONE §2 per-cost shading bound
transfers to each of the two low costs in the two-cost aligned picture (O1), and
that the §4 strict-equality sharpening survives the Jensen combination (O2).
Until O1 is closed, the note's central claim — that the seven-cost cone
certificate applies to the l=2 eight-cost branch whenever (1) holds — rests on an
unverified transfer step.
