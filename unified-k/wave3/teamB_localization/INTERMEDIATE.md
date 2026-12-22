# Sign proof for intermediate switches at a stationary minimizing diagonal

Work on the diagonal of `../../prover/DIAGONAL_TELESCOPING.md` §0: m = k−1
hazards a₁,…,a_m, x = 1−s, Yᵢ = x, costs cᵢ = 1−Pᵢx, K = K_D^(k) = B_k/L_k at a
minimizing diagonal, so S_raw = 1. Let Jᵢ = Jᵢ^(k) be the exact adjoint of
`../../prover/PROJECTION_AND_VARIATION.md` (5) (ordered one-sided derivatives at
ties, as in SWITCH_IDENTITY.md), and define the weighted adjoint sequence and its
suffix sums

    uᵢ := aᵢ Jᵢ  (1 ≤ i ≤ m),      S_j := Σ_{i=j}^m uᵢ  (1 ≤ j ≤ m+1, S_{m+1} = 0).

The switch j ∈ {2,…,m} of SWITCH_IDENTITY.md is the cost-fixed prefix scaling
F₀,…,F_{j−1} ↦ (1−t)F₀,…,(1−t)F_{j−1}; its t-derivative T_j is what
verify_switch.py `sources` computes. By PROJECTION_AND_VARIATION.md (7), on the
diagonal ∂S_raw/∂R_{j−1} = qx·S_j and ∂S_raw/∂s = −q·S₁.

## Results (proved here; exact rational checks in intermediate.py)

**R1 (identities).** For every active diagonal, writing diff_j := (1−aⱼ)∂S_raw/∂aⱼ:

    T_j = ∂S_raw/∂R_{j−1} + diff_j = qx·S_j + diff_j                    (j = 2,…,m)
    T_j − T_{j+1} = qx·uⱼ + diff_j − diff_{j+1}   (j = 2,…,m−1),   T_m = qx·u_m + diff_m

(with the convention T_{m+1} := 0). Hence **under hazard stationarity** (diff_j = 0
for all j) the switch equals its suffix sum, T_j = qx·S_j, and the **adjacent
source differences are exactly** T_j − T_{j+1} = qx·uⱼ. Verified exactly at all
six witness configurations (k = 8,9,10 × both stored K bracket ends):
intermediate.py part A asserts these identities plus ∂S/∂s = −q·S₁.

**R2 (variation-diminishing reduction lemma).** Let u₁,…,u_m be any rationals
with S₁ = Σuᵢ = 0, at most one strict sign change, and u_m > 0. Then:

1. the single change is necessarily from − to +: under at most one change, a
   strict + before a strict − would make the strict signs end in −, forcing
   u_m ≤ 0, and if no strict − exists at all then Σuᵢ > 0; both contradict the
   hypotheses. So there is i* ∈ {2,…,m} with uᵢ ≤ 0 for i < i* and uᵢ ≥ 0 for
   i ≥ i*;
2. every suffix sum satisfies S_j ≥ 0 for j = 2,…,m;
3. S_j > 0 **iff** j > p, where p ≤ m−1 is the first strict negative index
   (for j ≥ i*: S_j ≥ u_m > 0; for j < i*: S_j = −Σ_{i<j}uᵢ by telescoping
   against S₁ = 0);
4. if u₁ < 0 then p = 1 and **all** S_j > 0 (j = 2,…,m).

Consequently, at a stationary minimizing diagonal, hypothesis (U) below together
with s-stationarity (S₁ = 0) and last-switch positivity (u_m > 0) makes every
switch T_j ≥ 0, strictly positive for all j beyond the first strict negative of
u; with u₁ < 0 additionally, **every switch j = 2,…,m is strictly positive**,
which is exactly the suffix-derivative hypothesis of the finite local
certificate in ENDPOINT.md. Note LAST_SIGN.md "only controls the last switch,
not a sum over multiple switches"; R2 controls all switches at once through the
suffix sums, at the price of (U).

**R2′ (discrete concavity variant).** Extend the switch sequence by
T₁ := qx·S₁ (= 0 under s-stationarity) and T_{m+1} := 0. Under hazard
stationarity, (T₁,…,T_{m+1}) is discrete concave iff u is nondecreasing, since
T_j − T_{j+1} = qx·uⱼ. A concave sequence with zero endpoints and one positive
entry is strictly positive at every interior index, and u nondecreasing with
Σuᵢ = 0, u_m > 0 forces u₁ < 0 automatically. So the stronger hypothesis
"u nondecreasing" also closes all switches, including the first, without a
separate first-switch ingredient. It implies (U).

**R3 (witness evidence, exact).** At the k = 8, 9, 10 rational witnesses (both K
bracket ends), intermediate.py part A verifies exactly: u has sign pattern
`--+++++`, `--++++++`, `---++++++` (one change, − to +), u is nondecreasing
(R2′ holds), u₁ < 0 < u_m, every S_j > 0 (j = 2..m) and every switch T_j > 0
(j = 2..m); the minimum switch values (199576, 182157, 167122 millionths)
reproduce the suffix floors of verify_endpoint.py. The witnesses are
near-stationary (max |diff_j| ≈ 5.8·10⁻⁶, |Σuᵢ| ≈ 1.6·10⁻⁵ over the six
configurations) but not exactly stationary.

**R4 (the hypothesis cannot hold off stationarity).** At the exact rational
diagonal point k = 8, a = (6, 62, 8, 59, 63, 4, 25)/1000, s = 1/20, K = B₈/L₈
(so S_raw = 1 exactly, raw monotone), u has sign pattern `+−+++++`: a strict +
before a strict −, violating (U). There Σuᵢ = 0.646 ≠ 0 (not s-stationary) and
all switches happened to stay positive in our samples, but the fuzz in
intermediate.py part B (3000 random sum-zero sequences with u_m > 0) finds 2160
(U)-violations, of which 1444 (67%) produce a negative suffix sum. So (U) is a
genuine restriction, essentially confined to (near-)stationary points; this
matches the known refutations of single-crossing off the local box
(NEGATIVE_RESULTS.md) and the open hazard localization (Link 2).

## Assumptions (NOT proved here; separated from the results above)

- **A1 (existence/stationarity).** An interior minimizing diagonal of B_k/L_k
  exists and is stationary in the ordered one-sided sense: ∂S_raw/∂aⱼ = 0
  (hazard stationarity) and ∂S_raw/∂s = 0 (s-stationarity, i.e. S₁ = Σuᵢ = 0).
  Both follow from interior minimality at K = K_D^(k) since S_raw(·;K_D) ≤ 1 on
  the whole diagonal with equality at minimizers; attainment itself is not
  proved (the infimum may be approached only along a sequence).
- **A2 (raw monotonicity).** n_raw nondecreasing on [s, U_m], so S = S_raw and
  the adjoint formulas (5)–(7) apply. Available for k ≥ 8 through the chain
  strict activation (PREFIX_REDUCTION.md §1) + K_D^(k) ≤ K_D^(8) < 4.55 = 91/20
  (benchmark decrease + k=8 witness) + UNIFORM.md (verify_uniform.py passes:
  3565 and 5877 boxes) + the ENDPOINT.md lemma. Not re-derived here.
- **A3 (last switch).** u_m = a_m J_m > 0 strictly at any minimizing diagonal
  with k ≥ 8: LAST_SIGN.md, resting on UNIFORM.md. Ingredient, not re-proved.
- **A4 (first switch strictness).** u₁ = a₁J₁ < 0. verify_first.py proves an
  exact identity for J₁ and the witnesses give J₁ ≈ −23, −26, −29 < 0, but no
  proof at minimizers exists in the current notes. Needed only for strictness
  of switch j = 2 (and of switches before the first strict negative); under
  R2′ (u nondecreasing) it is automatic.

## The precise unresolved inequality

**(U)** At every interior stationary minimizing diagonal with k ≥ 8 (K = K_D^(k),
S_raw = 1, raw monotone, ordered one-sided adjoints), the weighted adjoint
sequence uᵢ = aᵢJᵢ^(k), i = 1,…,m, has **at most one strict sign change**.
Equivalent forms:

    (i)   the strict signs of (uᵢ) change at most once (variation-diminishing);
    (ii)  there are no i₁ < i₂ with u_{i₁} > 0 > u_{i₂}   (no + before −);
    (iii) ∃i* ∈ {1,…,m+1}: uᵢ ≤ 0 for i < i* and uᵢ ≥ 0 for i ≥ i*.

Under A1–A3 these forms are equivalent, the change is from − to + with
i* ∈ {2,…,m}, and R2 turns (U) into the sign proof of all intermediate switches
j = 3,…,m−1 (and of j = 2 given A4, of j = m given A3). (U) is sufficient but
not necessary (intermediate.py part B documents a two-change sequence with all
suffix sums positive), and it fails at non-stationary S_raw = 1 diagonals (R4),
so any proof must use hazard stationarity / localization essentially. No
derivation of (U) from hazard stationarity is given here; that is the open step
returned to Astra.

## Reproduction

    PY=/Users/narakensei/.local/share/uv/python/cpython-3.12.13-macos-aarch64-none/bin/python3.12
    "$PY" -B intermediate.py        # part A: witness identities + evidence; part B: lemma tests
    "$PY" -B verify_switch.py       # switch identity vs forward differentiation (unchanged)
