# Activation-bridge: does wave3 activation from 110 supply FULL_ORDER's premise for every k≥110?

**Post-audit update.** [Tail substitution](TAIL.md) supplies the missing argument at 6001. The original findings below record the pre-update state.

**Question (from thread 7e60c247).** In the shared bellam-three-cost-welfare audit:
does the `wave3/teamB_localization` activation chain from 110 costs
(JOINT_RECIPROCAL and dependencies) genuinely supply the FULL_ORDER premise —
full activation `n(θ₁(1))>0` — for **every** k≥110, with the actual odds,
attainment and tie hypotheses matching? Check tracked dependencies, historical
objections and corrections, missing replays. No giant runs.

**Answer.** Yes for every k in **[110, 6000]**, window by window, with the odds
sandwich verified exactly and all 30 chord certificates replayed (0.6 s, exact
rationals; every replayed excess matches the value documented in the window
notes). For **k≥6001** the chain rests on a one-line extension claim in
`CHORD_WITNESS.md` that `BANDED_STARTUP` — whose own title claims only
**k≥11601** — applies "for all k≥6001 by monotonicity, without needing its buyer
rounding step". That seam is the **first gap** in the note-level evidence: the
count-freedom of BANDED_STARTUP's remainder given only δ≤.0006 is asserted, not
argued, in the tracked sources. Everything else in the composition checks out.

## 1. Composition theorem (conditional)

**Theorem (composition, conditional).** Assume:

1. **Unrestricted theorem** (`continuous/global`): every independent pair's
   adverse-tie best-reserve welfare ratio is ≥ Γ, with Γ bracketed by
   [FAMILY](../../continuous/global/FAMILY.md)
   `0.80150373513418632624438539988338877096144671240647 < Γ < …048`.
2. **Attainment at every finite k** ([ADJACENT](../../continuous/ADJACENT.md) §1:
   the compactness argument attains γ_k for at-most-k costs; the strict step
   γ_{k+1}<γ_k forces exactly k costs), under the **adverse tie rule**
   (smallest acceptance probability; ADJACENT does not assert attainment for
   favorable ties).
3. **Strict monotonicity** γ_{k+1}<γ_k (ADJACENT), hence K_k=γ_k/(1−γ_k)
   strictly decreasing.
4. **Chord-witness semantics** ([CHORD_WITNESS.md](../../wave3/teamB_localization/CHORD_WITNESS.md)
   + [DIAGONAL_TELESCOPING](../../prover/DIAGONAL_TELESCOPING.md)): a passing
   `witness(m,K)` certifies K_D^{(m+1)}<K for the diagonal family, hence
   K_{m+1}<K for the true guarantee (staircase feasibility), hence K_k<K for
   all k≥m+1 by (3).
5. **Each window's box-test certificate** (the million-box C++/Python integral
   runs inside each `verify_*.py`; **not replayed here** — see §6).
6. **FULL_ORDER at k≥9 for fully active attaining sellers**
   ([order-bridge](../order-bridge/README.md)), whose transitive count regimes
   are satisfied at k≥110 because every window cap ≤ 4.071 < 4.36 (SPLIT_JOINT
   regime `(4.36,∞)` for k≥13) < 91/20 (TERMINAL_GLOBAL/UNIFORM cap).

Then for every k≥110 covered by a window (§3): the window certificate excludes
inactive extremizers among attaining adverse pairs, supplying full activation
`n(θ₁(1))>0` — exactly the hypothesis FULL_ORDER and TERMINAL_GLOBAL require
("Assume n(θ₁(1))>0"; TERMINAL_GLOBAL leaves "the case of an inactive first
high branch open"). FULL_ORDER then orders the positive profits, and
[ACTIVE_REDUCTION](../../wave3/teamB_localization/ACTIVE_REDUCTION.md) steps 1–4
(TOP_CONTACT, TOP_FLOOR, SPLIT_JOINT, FIRST_GLOBAL, ORDER_ROWS, ORDER_SPLIT)
conclude γ_k=τ_D^{(k)}.

## 2. Odds matching (verified exactly)

Every window assumes a lower odds bound A₀=4.037 and a cap κ_w. The actual odds
satisfy, for k in window w with chord witness at m_w=k_lo−1 and margin δ_w:

```
4.037 = A₀  <  A_lo = g0/(1−g0) = 4.037878172045…  ≤  A ≤ K_k  <  A_lo+δ_w  ≤  κ_w
```

- Lower end: K_k ≥ A (finite infimum ≥ unrestricted infimum, stated in
  [MIXED_TRIALS.md](../../wave3/teamB_localization/MIXED_TRIALS.md)) and
  A > A_lo > 4.037 by exact rational comparison (checker §B; margin 8.78e-4).
  The scripts' g0 = 8015037351341863/10¹⁶ is verified below the FAMILY lower
  bound; their upper base g=0.801504 above the FAMILY upper bound (checker §A).
- Upper end: `witness(m_w, A_lo+δ_w)` passes (replayed, §3), certifying
  K_{k_lo} < A_lo+δ_w, propagated up through the window by monotonicity.
  **Direction check: every witness sits exactly at m_w = k_lo−1** (checker §C.1),
  so no window relies on a certificate from above its start.
- Cap fit: A_lo+δ_w ≤ κ_w and A_hi+δ_w < κ_w (the scripts' own
  `assert g/(1-g)+delta < cap`, re-verified). Margins are positive everywhere;
  tightest is 1501–2400: cap−(A_hi+δ) = 3.77e-5 against cap 501/124.
- Component caps also fit: UPPER408 (cap 4.08) for 110–112, UPPER407 (4.07) for
  113–116, UPPER406 (4.06) for 259–328 — all ≥ the certified K bounds.
- JOINT_RECIPROCAL's own hypothesis `4.037≤K≤B−1≤4.1` holds at 110–116 since
  K_k < 4.071 ≤ 4.1; its per-rank α floor and Z≥.22 guards are box-level
  (inside the giant runs, not replayed).

## 3. Coverage map and chord-certificate replay

29 windows tile [110, 6000] contiguously; the last row claims k≥6001.
`verify_activation_bridge.py` replays every chord witness (linear work) and
checks direction, cap fit, contiguity. **All 30 replayed excesses match the
values documented in the window notes exactly**:

| k range | script | m | δ_w | cap κ_w | replayed excess (trillionths) | documented in |
|---|---|---:|---:|---:|---:|---|
| 110–112 | verify_110.py | 109 | .033 | 4.071 | 60067189 | FINITE_MASS.md:33 |
| 113–116 | verify_113.py | 112 | .032 | 4.070 | 21579420 | PROJECTED_MASS.md table |
| 117–120 | verify_117.py | 116 | .031 | 4.069 | 57295648 | PROJECTED_MASS.md table |
| 121–124 | verify_121.py | 120 | .030 | 4.068 | 68209640 | ROOT_REFRESH.md table |
| 125–128 | verify_125.py | 124 | .029 | 4.067 | 56735668 | ROOT_REFRESH.md table |
| 129–133 | verify_129.py | 128 | .028 | 4.066 | 24984504 | ROOT_REFRESH.md:55 |
| 134–143 | verify_134.py | 133 | .027 | 4.065 | 42845030 | PREFIX_MEAN.md:71 |
| 144–149 | verify_144.py | 143 | .025 | 4.063 | 4357780 | SHORTER_FLOOR.md:21 |
| 150–156 | verify_150.py | 149 | .024 | 4.062 | 7130150 | ADAPTIVE_BINS.md:74 |
| 157–163 | verify_157.py | 156 | .023 | 4.061 | 32996122 | LOCAL_DENOMINATOR.md:17 |
| 164–165 | verify_cubic_chord.py | 163 | .022 | 4.060 | 27808883 | CUBIC_CHORD.md:16 |
| 166–172 | verify_166.py | 165 | .022 | 4.060 | 39729671 | INTERIOR_TANGENT.md:43 |
| 173–181 | verify_above.py | 172 | .021 | 4.059 | 5187502 | ABOVE_COST.md:52 |
| 182–190 | verify_182.py | 181 | .020 | 4.058 | 22041217 | INITIAL_RATIO.md:48 |
| 191–201 | verify_191.py | 190 | .019 | 4.057 | 5387025 | QUARTER_PROJECTED.md:7 |
| 202–213 | verify_202.py | 201 | .018 | 4.056 | 20495068 | REFINED_PROJECTED.md:4 |
| 214–226 | verify_mean_gap.py | 213 | .017 | 4.055 | 25967453 | DUAL_GAP.md:87 |
| 227–241 | verify_overlap.py | 226 | .016 | 4.054 | 18803965 | OVERLAP.md:56 |
| 242–258 | verify_second.py | 241 | .015 | 4.053 | 17903906 | SECOND_LAYER.md:71 |
| 259–300 | verify_window.py | 258 | .014 | 4.052 | 14369031 | WINDOW.md:71 |
| 301–328 | verify_tangent_price.py | 300 | .012 | 4.050 | 1584431 | TANGENT_PRICE.md:51 |
| 329–360 | verify_local_price.py | 328 | .011 | 4.049 | 10875594 | FINITE_PRICE.md table |
| 361–400 | verify_finite_price.py | 360 | .010 | 4.048 | 3555288 | FINITE_PRICE.md table |
| 401–600 | verify_coupled_price.py | 400 | .009 | 4.047 | 4205049 | COUPLED_PRICE.md:104 |
| 601–900 | verify_shift_price.py | 600 | .006 | 4.044 | 4812777 | SHIFT_PRICE.md:6 |
| 901–1500 | verify_wider_price.py | 900 | .004 | 4.042 | 4100907 | WIDER_PRICE.md:73 |
| 1501–2400 | verify_moment_price.py | 1500 | .0024 | 501/124 | 2888600 | MOMENT_PRICE.md:5 |
| 2401–3600 | verify_step_price.py | 2400 | .0015 | 501/124 | 1955738 | STEP_LENGTH.md:53 |
| 3601–6000 | verify_finite_gap.py | 3600 | .001 | 501/124 | 1359445 | FINITE_GAP.md:7 |
| ≥6001 | verify_bands.py | 6000 | .0006 | 501/124 | 842286 | CHORD_WITNESS.md:44 |

Windows 110–165 use the cubic hazard profile (x=.93565, `verify_cubic_chord.py`);
166+ use the default linear profile (x=.93644) — both variants replayed as
their scripts invoke them. Note `verify_139.py` is marked **historical**
("Use verify_134.py for the current certificate"); the current 134–143
certificate is verify_134.py (m=133), which this table uses.

**First gap (k≥6001 seam).** `FINITE_GAP.md` covers 3601–6000 and defers upward
"by CHORD_WITNESS". `CHORD_WITNESS.md:44-47` replays the m=6000 witness
(excess 842286, reproduced above) and concludes "BANDED_STARTUP applies for all
k≥6001 by monotonicity, without needing its buyer rounding step". But
`BANDED_STARTUP.md` is titled "Full activation for **k≥11601**" and its own odds
check ("δ<.0006 for this seller budget and all larger ones", via BUYER_GRID with
N=11600) is what its title reflects. The extension to 6001–11600 therefore rests
entirely on the one-line claim that BANDED_STARTUP's remainder is count-free
given δ≤.0006 once the chord witness replaces the buyer-rounding odds check.
That count-freedom is plausible (the remainder is stated in S-bands; the nine
band counts 4561 7467 17199 21987 2847x recur unchanged across MOMENT_PRICE,
FINITE_GAP and BANDED_STARTUP) but is **not argued in any tracked note**.
This is the first k whose coverage lacks note-level argument: **k=6001**.

## 4. Attainment and tie hypotheses

- **Attainment**: ACTIVE_REDUCTION and TERMINAL_GLOBAL take "an attaining
  adverse pair with k≥8 from continuous/ADJACENT". ADJACENT §1 proves the
  limiting pair attains γ_k at **every** finite k (at-most-k class closed under
  weak limits), and the strict step forces exactly k costs. So the attaining
  pair exists at every k≥110. ✔ matches.
- **Ties**: γ_k is defined under the adverse rule (smallest acceptance
  probability, ADJACENT header); TERMINAL_GLOBAL uses "the finite one-high buyer
  of continuous/ADJACENT §2" — same convention. The lower odds bound K_k ≥ A
  uses Γ as an **infimum**, which [TIES.md](../../continuous/global/TIES.md)
  proves is tie-independent (best-welfare ties are non-attaining but give the
  same infimum). No tie mismatch anywhere in the composition. ✔ matches.
- FULL_ORDER's premise is exactly `n(θ₁(1))>0` (FULL_ORDER.md header;
  TERMINAL_GLOBAL.md header), which is what the activation windows exclude the
  negation of. ✔ premise supplied, not assumed away.

## 5. Historical objections and corrections (status against current sources)

| Objection | Source | Status |
|---|---|---|
| FULL_ORDER "A>.27" numerically false (crossover 0.26962) | FULL_ORDER_REVIEW.md Obj. 1 | **Resolved**: current `verify_wide.py:23` uses `Q(26,100)` (verified directly; order-bridge cites line 27); FULL_ORDER.md §2 proves A>.26 with f(0.26)=6781/200000; "Review clarification" (FULL_ORDER.md:147) retracts .27. order-bridge §1.1 re-verified. |
| SPLIT_JOINT use (a) unargued (holes below tail max) | FULL_ORDER_REVIEW.md Obj. 2 | **Resolved**: suffix-maximum argument now at FULL_ORDER.md §2 (block algorithm ends each block at the first suffix maximum; first nonsingleton block ⇒ ordered completion). |
| §3 transfer sketch unverified | FULL_ORDER_REVIEW.md Obj. 3 | **Addressed**: "Review clarification" (FULL_ORDER.md:147) + "Endpoint needed by the block repair and active reduction" (FULL_ORDER.md:170) sections added. |
| drop-nine Findings 6.1–6.2 (above block k=9) | general-lab/drop-nine/AUDIT.md | **Stale** per order-bridge §§1–4 (checked against current sources). The upstream "fully active" premise at k=9 remains open in nine-lab — outside this audit's k≥110 scope. |
| JOINT_RECIPROCAL O1: V_i definition line uses raw z_j where the proof needs weighted w_j | JOINT_RECIPROCAL_REVIEW.md §6 | **Open (documentation)**: current JOINT_RECIPROCAL.md still reads `V_i=1−Σz_j+Σ_{j<i}z_j`. Review verdict: typo, proof text correct; no mathematical error found. |
| JOINT_RECIPROCAL O2: α≤1 load-bearing, uncited and unguarded | JOINT_RECIPROCAL_REVIEW.md §6 | **Open (documentation)**: no citation of n_v≤K+1 / B≥1+K in the current note; no code guard. |
| JOINT_RECIPROCAL O3–O5 (j₀ one-liner, "a" terminology clash, int64 robustness) | JOINT_RECIPROCAL_REVIEW.md §6 | **Open (minor/documentation)**. |
| ORDER_SPLIT review outstanding | ACTIVE_REDUCTION.md header | **Open (tracked)**: "The ORDER_SPLIT computation is complete. Its analytic and implementation review remains outstanding." This is the final step of the composition theorem in §1. |
| k=8..109 inactive extremizers | ACTIVE_REDUCTION.md | **Open by design** (outside k≥110 scope); verify_87/91/98 are preliminary (HIGH_TRIALS.md: "The integral is still open"; MIXED_TRIALS.md: depth-68 subdivision failure at 98–109). |

## 6. Missing replays (giant runs NOT replayed here)

- **Chord witnesses (linear work): all 30 replayed** by
  `verify_activation_bridge.py` — every excess matches the notes (§3).
- **Paired integral replays** (`replay_activation.py`, C++ vs Python): CASES
  cover windows **110–300**; notes record matches for 110/113 (JOINT_RECIPROCAL.md,
  MIXED_TRIALS.md), 125, 129, 134, 144, 150, 166, 173 (MATCH claims in the
  respective notes).
- **Windows 301–900** (TANGENT_PRICE, FINITE_PRICE, COUPLED_PRICE, SHIFT_PRICE):
  notes list the `--python` reproduction commands and C++ box counts but record
  **no paired-implementation match result** (SHIFT_PRICE has an independent
  review replay: SHIFT_REVIEW.md "verify_shift_price.py exited 0"). Windows
  901+ record explicit Python matches (WIDER_PRICE, MOMENT_PRICE, STEP_LENGTH,
  FINITE_GAP, BANDED_STARTUP).
- **Independent reviews explicitly did not replay the giant runs**
  (JOINT_RECIPROCAL_REVIEW "band results remain unverified by me";
  PREFIX_MEAN_REVIEW, INITIAL_RATIO_REVIEW, INTERIOR_TANGENT_REVIEW,
  DUAL_GAP_REVIEW, LOCAL_DENOMINATOR_REVIEW "not independently executed").
  The box-level certificates therefore rest on author-run replays plus the
  static/review checks cited in each `*_REVIEW.md`.
- The million-box C++ integral runs themselves were **not** replayed in this
  audit (no giant runs), per the brief.

## 7. Reproduction

```sh
cd unified-k/general-lab/activation-bridge
python3.11 -B verify_activation_bridge.py    # ~0.6 s, exact rationals, no giant runs
```

The checker verifies: FAMILY bracket consistency for the scripts' g0/g bases;
A_lo > 4.037; per window — witness direction (m+1 = k_lo), cap fits
(A_lo+δ ≤ κ and A_hi+δ < κ), contiguity, and a full chord-witness replay with
excess matching; and the FULL_ORDER regime fit (max cap 4.071 ≤ 4.36 ≤ 91/20).
It reads the window table embedded in the file; the table was extracted from the
scripts' own replacement literals (witness m, delta, cap) and cross-validated
against the notes' documented excesses (§3).
