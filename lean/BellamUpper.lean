import BellamCert

/-!
# The upper bound: the paper's three-point family in the trade model

For a family instance `(A, B, c)` with buyer value `H = h B c` and
`w = g A B c H > 0`, we build the three-type buyer with atoms at `H`, `w`, `c`
(weights `1`, `U₁/(A w)`, `U₂/(A c)` normalized) and show that for every reserve
`R ≥ 0` some best-response selection gets at most `1 - loss A B c H` of
first-best welfare. All arithmetic is exact.
-/

open MeasureTheory Set
open scoped ENNReal

namespace Bellam3

lemma welfare_le_firstBest (S : Seller3) (v : ℝ) (a : Option ℝ) :
    S.welfare v a ≤ S.firstBest v := by
  unfold Seller3.firstBest
  cases a with
  | none =>
    simp only [Seller3.welfare, Seller3.meanCost]
    exact S.E_mono (fun i => le_max_right _ _)
  | some p =>
    simp only [Seller3.welfare]
    exact S.E_mono (fun i => by
      show (if S.c i ≤ p then v else S.c i) ≤ max v (S.c i)
      split
      · exact le_max_left _ _
      · exact le_max_right _ _)

lemma none_best (S : Seller3) {R v : ℝ} (hvR : v ≤ R) : BestResponse S R v none := by
  refine ⟨trivial, fun a' ha' => ?_⟩
  cases a' with
  | none => exact le_rfl
  | some p =>
    have hp : R ≤ p := ha'
    simp only [Seller3.profit]
    nlinarith [S.acc_nonneg p]

lemma ofReal_combo {z r1 r2 a b d : ℝ} (hz : 0 ≤ z) (h1 : 0 ≤ r1) (h2 : 0 ≤ r2) (ha : 0 ≤ a)
    (hb : 0 ≤ b) (hd : 0 ≤ d) :
    ENNReal.ofReal z * (ENNReal.ofReal a + ENNReal.ofReal r1 * ENNReal.ofReal b +
      ENNReal.ofReal r2 * ENNReal.ofReal d) = ENNReal.ofReal (z * (a + r1 * b + r2 * d)) := by
  rw [← ENNReal.ofReal_mul h1, ← ENNReal.ofReal_mul h2, ← ENNReal.ofReal_add ha (by positivity),
    ← ENNReal.ofReal_add (by positivity) (by positivity), ← ENNReal.ofReal_mul hz]

/-- The adversarial three-type buyer of the family instance. -/
noncomputable def famBuyer (A B c : ℝ) : Measure ℝ :=
  let H := h B c
  let w := g A B c H
  let r1 := (B - A) * (H - c) / (A * w)
  let r2 := (1 - B) * (H - 1) / (A * c)
  ENNReal.ofReal (1 / (1 + r1 + r2)) •
    (Measure.dirac H + ENNReal.ofReal r1 • Measure.dirac w + ENNReal.ofReal r2 • Measure.dirac c)

lemma famBuyer_lint (A B c : ℝ) (F : ℝ → ℝ≥0∞) :
    ∫⁻ x, F x ∂(famBuyer A B c) =
      ENNReal.ofReal (1 / (1 + (B - A) * (h B c - c) / (A * g A B c (h B c)) +
        (1 - B) * (h B c - 1) / (A * c))) *
      (F (h B c) + ENNReal.ofReal ((B - A) * (h B c - c) / (A * g A B c (h B c))) *
        F (g A B c (h B c)) + ENNReal.ofReal ((1 - B) * (h B c - 1) / (A * c)) * F c) := by
  unfold famBuyer
  simp only [lintegral_smul_measure, lintegral_add_measure, lintegral_dirac, smul_eq_mul]

section family
variable {A B c : ℝ} (p : Seller A B c) (hg : 0 < g A B c (h B c))
include p hg

/-- Basic facts on the instance. -/
lemma fam_facts :
    1 < h B c ∧ 0 < g A B c (h B c) ∧ g A B c (h B c) < c ∧
      h B c - 1 = B * (h B c - c) ∧ (h B c - g A B c (h B c)) * A = (h B c - c) * B := by
  have hA := p.a; have hAB := p.ab; have hB1 := p.b; have hc0 := p.c0; have hc1 := p.c1
  have hH := one_lt_h p
  have e1 : h B c - 1 = B * (h B c - c) := by
    unfold h; field_simp [show (1 - B) ≠ 0 by linarith]; ring
  have e2 : (h B c - g A B c (h B c)) * A = (h B c - c) * B := by
    unfold g; field_simp; ring
  refine ⟨hH, hg, ?_, e1, e2⟩
  -- g H < c ⟺ (H - c) * (B - A) > 0
  have : (c - g A B c (h B c)) * A = (h B c - c) * (B - A) := by linarith
  have hpos : 0 < (h B c - c) * (B - A) := mul_pos (by linarith) (by linarith)
  nlinarith

omit hg in
lemma mk3_profit_cases {v q : ℝ} (hq : 0 ≤ q) :
    (q < c ∧ (mk3 A B c p).profit v (some q) = (v - q) * A) ∨
    (c ≤ q ∧ q < 1 ∧ (mk3 A B c p).profit v (some q) = (v - q) * B) ∨
    (1 ≤ q ∧ (mk3 A B c p).profit v (some q) = v - q) := by
  simp only [Seller3.profit]
  rcases lt_or_ge q c with h1 | h1
  · exact Or.inl ⟨h1, by rw [mk3_acc_low p hq h1]⟩
  rcases lt_or_ge q 1 with h2 | h2
  · exact Or.inr (Or.inl ⟨h1, h2, by rw [mk3_acc_mid p h1 h2]⟩)
  · exact Or.inr (Or.inr ⟨h2, by rw [mk3_acc_high p h2, mul_one]⟩)

omit hg in
lemma mk3_welfare_none (v : ℝ) : (mk3 A B c p).welfare v none = (B - A) * c + (1 - B) := by
  simp only [Seller3.welfare, Seller3.meanCost, mk3_E, id]; ring

set_option maxHeartbeats 1000000 in
/-- For every reserve some best-response selection loses `U₁ + U₂` (normalized). -/
theorem fam_upper (R : ℝ) (hR : 0 ≤ R) :
    ∃ σ : ℝ → Option ℝ, (∀ x, BestResponse (mk3 A B c p) R x (σ x)) ∧
      Wel (mk3 A B c p) (famBuyer A B c) σ ≤
        ENNReal.ofReal (1 - loss A B c (h B c)) * Wfb (mk3 A B c p) (famBuyer A B c) := by
  obtain ⟨hH1, hw0, hwc, e1, e2⟩ := fam_facts p hg
  have hA := p.a; have hAB := p.ab; have hB1 := p.b; have hc0 := p.c0; have hc1 := p.c1
  have hlossle : loss A B c (h B c) ≤ 1 / 2 := (Lstar_le p rfl hg).trans Lstar_half
  set S := mk3 A B c p with hS
  set H := h B c with hHdef
  set w := g A B c H with hwdef
  choose dflt hdflt using fun x => exists_best_response S R x
  -- the action of the top type
  let aH : Option ℝ := if R ≤ w then some R else if R < c then some c else dflt H
  have hbH : BestResponse S R H aH := by
    by_cases h1 : R ≤ w
    · simp only [aH, if_pos h1]
      refine ⟨le_refl R, fun a' ha' => ?_⟩
      have hR' : S.profit H (some R) = (H - R) * A := by
        simp only [Seller3.profit]; rw [mk3_acc_low p hR (by linarith)]
      rw [hR']
      cases a' with
      | none => simp only [Seller3.profit]; nlinarith
      | some q =>
        have hq : R ≤ q := ha'
        rcases mk3_profit_cases p (v := H) (hR.trans hq) with ⟨-, e⟩ | ⟨hq1, -, e⟩ | ⟨hq1, e⟩ <;>
          rw [e] <;> nlinarith
    by_cases h2 : R < c
    · simp only [aH, if_neg h1, if_pos h2]
      refine ⟨h2.le, fun a' ha' => ?_⟩
      have hc' : S.profit H (some c) = (H - c) * B := by
        simp only [Seller3.profit]; rw [mk3_acc_mid p le_rfl hc1]
      rw [hc']
      cases a' with
      | none => simp only [Seller3.profit]; nlinarith
      | some q =>
        have hq : R ≤ q := ha'
        rcases mk3_profit_cases p (v := H) (hR.trans hq) with ⟨-, e⟩ | ⟨hq1, -, e⟩ | ⟨hq1, e⟩ <;>
          rw [e] <;> nlinarith
    · simp only [aH, if_neg h1, if_neg h2]; exact hdflt H
  let σ : ℝ → Option ℝ := fun x =>
    if x = H then aH else if x = w ∧ w < R then none else if x = c ∧ c ≤ R then none else dflt x
  have hwH : w ≠ H := by intro h; linarith
  have hcH : c ≠ H := by intro h; linarith
  have hcw : c ≠ w := by intro h; linarith
  have σH : σ H = aH := by simp only [σ, if_pos rfl]
  have σw : σ w = if w < R then none else dflt w := by
    simp only [σ, if_neg hwH, true_and]
    split
    · rfl
    · simp only [hcw.symm, false_and, if_false]
  have σc : σ c = if c ≤ R then none else dflt c := by
    simp only [σ, if_neg hcH, hcw, false_and, if_false, true_and]
  have hσ : ∀ x, BestResponse S R x (σ x) := by
    intro x
    by_cases hx : x = H
    · subst hx; rw [σH]; exact hbH
    by_cases hx2 : x = w ∧ w < R
    · simp only [σ, if_neg hx, if_pos hx2]; exact none_best S (hx2.1 ▸ hx2.2.le)
    by_cases hx3 : x = c ∧ c ≤ R
    · simp only [σ, if_neg hx, if_neg hx2, if_pos hx3]; exact none_best S (hx3.1 ▸ hx3.2)
    simp only [σ, if_neg hx, if_neg hx2, if_neg hx3]; exact hdflt x
  refine ⟨σ, hσ, ?_⟩
  -- first-best values
  have fbH : S.firstBest H = H := by
    rw [hS, mk3_firstBest p (by linarith), max_eq_left (by linarith), max_eq_left hH1.le]; ring
  have fbw : S.firstBest w = A * w + (B - A) * c + (1 - B) := by
    rw [hS, mk3_firstBest p hw0.le, max_eq_right hwc.le, max_eq_right (by linarith)]; ring
  have fbc : S.firstBest c = A * c + (B - A) * c + (1 - B) := by
    rw [hS, mk3_firstBest p hc0.le, max_self, max_eq_right hc1.le]; ring
  -- welfare bounds
  have WH : S.welfare H aH ≤
      H - (if R ≤ w then (B - A) * (H - c) + (1 - B) * (H - 1)
        else if R < c then (1 - B) * (H - 1) else 0) := by
    by_cases h1 : R ≤ w
    · simp only [aH, if_pos h1]
      simp only [hS, Seller3.welfare, mk3_E, if_pos hR, if_neg (show ¬ c ≤ R by intro h; linarith),
        if_neg (show ¬ (1:ℝ) ≤ R by intro h; linarith)]
      linarith
    by_cases h2 : R < c
    · simp only [aH, if_neg h1, if_pos h2]
      simp only [hS, Seller3.welfare, mk3_E, if_pos hc0.le, if_pos (le_refl c),
        if_neg (show ¬ (1:ℝ) ≤ c by intro h; linarith)]
      linarith
    · simp only [aH, if_neg h1, if_neg h2, sub_zero]
      exact (welfare_le_firstBest S H _).trans fbH.le
  have Ww : S.welfare w (σ w) ≤ S.firstBest w - (if w < R then A * w else 0) := by
    rw [σw]
    split
    · rw [hS, mk3_welfare_none, fbw]; linarith
    · rw [sub_zero]; exact welfare_le_firstBest S w _
  have Wc : S.welfare c (σ c) ≤ S.firstBest c - (if c ≤ R then A * c else 0) := by
    rw [σc]
    split
    · rw [hS, mk3_welfare_none, fbc]; linarith
    · rw [sub_zero]; exact welfare_le_firstBest S c _
  -- evaluate both integrals
  have hU1 : 0 ≤ (B - A) * (H - c) := mul_nonneg (by linarith) (by linarith)
  have hU2 : 0 ≤ (1 - B) * (H - 1) := mul_nonneg (by linarith) (by linarith)
  have hr1 : 0 ≤ (B - A) * (H - c) / (A * w) := div_nonneg hU1 (by positivity)
  have hr2 : 0 ≤ (1 - B) * (H - 1) / (A * c) := div_nonneg hU2 (by positivity)
  have hZ : 0 ≤ 1 / (1 + (B - A) * (H - c) / (A * w) + (1 - B) * (H - 1) / (A * c)) := by
    positivity
  have hWel : Wel S (famBuyer A B c) σ = ENNReal.ofReal
      (1 / (1 + (B - A) * (H - c) / (A * w) + (1 - B) * (H - 1) / (A * c)) *
        (S.welfare H (σ H) + (B - A) * (H - c) / (A * w) * S.welfare w (σ w) +
          (1 - B) * (H - 1) / (A * c) * S.welfare c (σ c))) := by
    unfold Wel; rw [famBuyer_lint]
    exact ofReal_combo hZ hr1 hr2 (S.welfare_nonneg (by linarith) _)
      (S.welfare_nonneg hw0.le _) (S.welfare_nonneg hc0.le _)
  have hWfb : Wfb S (famBuyer A B c) = ENNReal.ofReal
      (1 / (1 + (B - A) * (H - c) / (A * w) + (1 - B) * (H - 1) / (A * c)) *
        (S.firstBest H + (B - A) * (H - c) / (A * w) * S.firstBest w +
          (1 - B) * (H - 1) / (A * c) * S.firstBest c)) := by
    unfold Wfb; rw [famBuyer_lint]
    exact ofReal_combo hZ hr1 hr2 (S.firstBest_nonneg (by linarith))
      (S.firstBest_nonneg hw0.le) (S.firstBest_nonneg hc0.le)
  rw [hWel, hWfb, ← ENNReal.ofReal_mul (by linarith)]
  apply ENNReal.ofReal_le_ofReal
  rw [σH]
  set r1 := (B - A) * (H - c) / (A * w) with hr1def
  set r2 := (1 - B) * (H - 1) / (A * c) with hr2def
  set z := 1 / (1 + r1 + r2)
  have k1 : r1 * (A * w) = (B - A) * (H - c) := by rw [hr1def]; field_simp
  have k2 : r2 * (A * c) = (1 - B) * (H - 1) := by rw [hr2def]; field_simp
  -- the first-best total equals the family denominator
  have hden : S.firstBest H + r1 * S.firstBest w + r2 * S.firstBest c =
      H + (B - A) * (H - c) * (1 + mean A B c / (A * w)) +
        (1 - B) * (H - 1) * (1 + mean A B c / (A * c)) := by
    rw [fbH, fbw, fbc, hr1def, hr2def]; unfold mean; field_simp; ring
  have hD := family_den p hH1 hg
  have hloss : (1 - loss A B c H) * (S.firstBest H + r1 * S.firstBest w + r2 * S.firstBest c) =
      S.firstBest H + r1 * S.firstBest w + r2 * S.firstBest c -
        ((B - A) * (H - c) + (1 - B) * (H - 1)) := by
    rw [← hwdef] at hD
    rw [hden]; unfold loss; rw [← hwdef, sub_mul, one_mul, div_mul_cancel₀ _ hD.ne']
  have key : S.welfare H aH + r1 * S.welfare w (σ w) + r2 * S.welfare c (σ c) ≤
      S.firstBest H + r1 * S.firstBest w + r2 * S.firstBest c -
        ((B - A) * (H - c) + (1 - B) * (H - 1)) := by
    have m1 := mul_le_mul_of_nonneg_left Ww hr1
    have m2 := mul_le_mul_of_nonneg_left Wc hr2
    by_cases h1 : R ≤ w
    · rw [if_pos h1] at WH
      rw [if_neg (not_lt.mpr h1)] at m1
      rw [if_neg (show ¬ c ≤ R by intro h; linarith)] at m2
      rw [fbH]; linarith
    by_cases h2 : R < c
    · rw [if_neg h1, if_pos h2] at WH
      rw [if_pos (not_le.mp h1)] at m1
      rw [if_neg (not_le.mpr h2)] at m2
      rw [fbH]; linarith [k1, k2]
    · rw [if_neg h1, if_neg h2] at WH
      rw [if_pos (not_le.mp h1)] at m1
      rw [if_pos (not_lt.mp h2)] at m2
      rw [fbH]; linarith [k1, k2]
  calc z * (S.welfare H aH + r1 * S.welfare w (σ w) + r2 * S.welfare c (σ c))
      ≤ z * (S.firstBest H + r1 * S.firstBest w + r2 * S.firstBest c -
        ((B - A) * (H - c) + (1 - B) * (H - 1))) := mul_le_mul_of_nonneg_left key hZ
    _ = (1 - loss A B c H) * (z * (S.firstBest H + r1 * S.firstBest w + r2 * S.firstBest c)) := by
        rw [← hloss]; ring

end family

end Bellam3
