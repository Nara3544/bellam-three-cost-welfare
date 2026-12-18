import BellamModel

/-!
# Pointwise loss bounds for the normalized sellers (Bellam, Appendix B.2)

For the normalized three-point seller (costs `0, c, 1` with probabilities `A, B-A, 1-B`),
every best response of a buyer type `v ≥ 0` under a reserve `R ∈ [0,1]` loses at most an
explicit sum of indicator terms (`lb3R`). Averaging those terms over the reserve law whose
distribution function is `N` gives at most `L * firstBest v`; this is where `Nine` and
`Ten` (inequalities (9), (10)) and the definitions of `T` and `psi` enter.
The same is done for the two-point seller (costs `0, 1`) with the law `T`.
-/

noncomputable section
namespace Bellam3

open Finset

variable {A B c L x y v : ℝ}

/-! ## Elementary facts -/

/-- Passing to the limit `x ↑ v` in an affine bound. -/
lemma aff_limit {q a b k v lo : ℝ} (hlo : lo < v)
    (h : ∀ x, lo < x → x < v → q ≤ a + b * x + k * (v - x)) : q ≤ a + b * v := by
  by_contra hcon
  push_neg at hcon
  set d := q - (a + b * v) with hd
  have hd0 : 0 < d := by linarith
  set M := |k - b| + 1 with hM
  have hM0 : 0 < M := by positivity
  have hdm : 0 < d / (2 * M) := by positivity
  set x := max ((lo + v) / 2) (v - d / (2 * M)) with hx
  have hx1 : lo < x := lt_of_lt_of_le (by linarith) (le_max_left _ _)
  have hx2 : x < v := max_lt (by linarith) (by linarith)
  have hvx : v - x ≤ d / (2 * M) := by
    have := le_max_right ((lo + v) / 2) (v - d / (2 * M)); linarith
  have key := h x hx1 hx2
  have e1 : (k - b) * (v - x) ≤ |k - b| * (v - x) :=
    mul_le_mul_of_nonneg_right (le_abs_self _) (by linarith)
  have e2 : |k - b| * (v - x) ≤ M * (v - x) :=
    mul_le_mul_of_nonneg_right (by linarith) (by linarith)
  have e3 : M * (v - x) ≤ M * (d / (2 * M)) := mul_le_mul_of_nonneg_left hvx hM0.le
  have e4 : M * (d / (2 * M)) = d / 2 := by field_simp
  have : a + b * x + k * (v - x) = a + b * v + (k - b) * (v - x) := by ring
  linarith

lemma ind_nonneg {P : Prop} [Decidable P] {z : ℝ} (hz : 0 ≤ z) : 0 ≤ (if P then z else 0) := by
  split <;> simp [hz]

lemma g_anti (p : Seller A B c) (hxy : x < y) : g A B c y < g A B c x := by
  have hBA : 1 < B / A := (one_lt_div p.a).mpr p.ab
  unfold g
  rw [mul_div_assoc, mul_div_assoc]
  nlinarith [mul_pos (sub_pos.mpr hxy) (sub_pos.mpr hBA)]

lemma gk_anti (hA : 0 < A) (hA1 : A < 1) (hxy : x < y) : g₁ A y < g₁ A x := by
  have h1 : (y - x) < (y - x) / A := by
    rw [lt_div_iff₀ hA]; nlinarith [sub_pos.mpr hxy]
  have : (y - 1) / A - (x - 1) / A = (y - x) / A := by ring
  unfold g₁; linarith

lemma gk_lt_one (hA : 0 < A) (hA1 : A < 1) (hx : 1 < x) : g₁ A x < 1 := by
  have h1 : x - 1 < (x - 1) / A := by
    rw [lt_div_iff₀ hA]; nlinarith [sub_pos.mpr hx]
  unfold g₁; linarith

lemma g₂_eq (B v : ℝ) : g₂ B v = g₁ B v := rfl

lemma Seller.A1 (p : Seller A B c) : A < 1 := p.ab.trans p.b

/-! ## Facts about the reserve distribution function `N` -/

lemma N_nonneg (A B c L y : ℝ) : 0 ≤ N A B c L y := by
  unfold N; split
  · exact T_nonneg _ _ _ _
  · exact (T_nonneg _ _ _ _).trans (le_max_left _ _)

lemma psi_bdd (p : Seller A B c) (hl : 1 ≤ 7 * L) (y : ℝ) :
    BddAbove (psi A B c L '' Set.Ioc c y) :=
  ⟨1, by rintro _ ⟨u, hu, rfl⟩; exact psi_le_one p hl hu.1.le⟩

lemma N_mono (p : Seller A B c) (hl : 1 ≤ 7 * L) {y z : ℝ} (hyz : y ≤ z) :
    N A B c L y ≤ N A B c L z := by
  have hL : 0 ≤ L := by linarith
  unfold N
  by_cases hz : z ≤ c
  · rw [if_pos (hyz.trans hz), if_pos hz]; exact T_mono p.a hL p.m0.le le_rfl hyz
  · rw [if_neg hz]
    by_cases hy : y ≤ c
    · rw [if_pos hy]; exact (T_mono p.a hL p.m0.le le_rfl hy).trans (le_max_left _ _)
    · rw [if_neg hy]
      apply max_le_max le_rfl
      apply csSup_le_csSup (psi_bdd p hl z)
      · exact ⟨_, y, ⟨lt_of_not_ge hy, le_rfl⟩, rfl⟩
      · exact Set.image_mono (Set.Ioc_subset_Ioc_right hyz)

lemma psi_le_N (p : Seller A B c) (hl : 1 ≤ 7 * L) (hx : c < x) :
    psi A B c L x ≤ N A B c L x := by
  unfold N; rw [if_neg (not_le.mpr hx)]
  exact (le_csSup (psi_bdd p hl x) ⟨x, ⟨hx, le_rfl⟩, rfl⟩).trans (le_max_right _ _)

lemma N_eq_T (hy : y ≤ c) : N A B c L y = T A (mean A B c) L y := by
  unfold N; rw [if_pos hy]

lemma T_premise {m : ℝ} (hA : 0 < A) (hx : 0 < x) :
    A * x * (1 - T A m L x) ≤ L * (A * x + m) := by
  have h := raw_le_T (A := A) (m := m) (L := L) hx
  have hax := mul_pos hA hx
  have e : A * x * (L * m / (A * x)) = L * m := by field_simp
  have h2 := mul_le_mul_of_nonneg_left (show 1 - T A m L x ≤ L + L * m / (A * x) by linarith)
    hax.le
  rw [mul_add, e] at h2
  linarith

lemma psi_premise (p : Seller A B c) (hx : c < x) :
    (B * x - (B - A) * c) * (1 - psi A B c L x) +
      (B - A) * (x - c) * T A (mean A B c) L (g A B c x) = L * (B * x + 1 - B) := by
  have hd := (p.den hx.le).ne'
  unfold psi
  field_simp
  unfold mean
  ring

/-! ## The normalized three-point seller -/

/-- Costs `0, c, 1` with probabilities `A, B - A, 1 - B`. -/
def mk3 (A B c : ℝ) (p : Seller A B c) : Seller3 where
  c := ![0, c, 1]
  f := ![A, B - A, 1 - B]
  c_nonneg := by intro i; fin_cases i <;> simp [p.c0.le]
  f_nonneg := by
    intro i; fin_cases i <;> simp [p.a.le, sub_nonneg.mpr p.ab.le, sub_nonneg.mpr p.b.le]
  f_sum := by simp [Fin.sum_univ_three]

/-- The reserve-indicator coefficients of the loss bound. -/
def α3 (A B c v : ℝ) := if v ≤ c then A * v else if v ≤ 1 then B * v - (B - A) * c else 0
def β3 (A B c v : ℝ) := if c < v ∧ v ≤ h B c then (B - A) * (v - c) else 0
def γ3 (B c v : ℝ) := if 1 < v ∧ v ≤ h B c then (1 - B) * (v - 1) else 0
def δ3 (A B c v : ℝ) := if h B c < v then (B - A) * (v - c) + (1 - B) * (v - 1) else 0

/-- The loss bound of buyer type `v` under reserve `R`. -/
def lb3R (A B c v R : ℝ) : ℝ :=
  (if v ≤ R then α3 A B c v else 0) + (if R ≤ g A B c v then β3 A B c v else 0) +
    (if R ≤ g₂ B v then γ3 B c v else 0) + (if R ≤ g₁ A v then δ3 A B c v else 0)

section three
variable (p : Seller A B c)
include p

lemma mk3_E (φ : ℝ → ℝ) : (mk3 A B c p).E φ = A * φ 0 + (B - A) * φ c + (1 - B) * φ 1 := by
  simp [Seller3.E, mk3, Fin.sum_univ_three]

lemma mk3_acc_low (h0 : 0 ≤ x) (hx : x < c) : (mk3 A B c p).acc x = A := by
  simp only [Seller3.acc, mk3_E, if_pos h0, if_neg (not_le.mpr hx),
    if_neg (not_le.mpr (hx.trans p.c1))]; ring

lemma mk3_acc_mid (hx0 : c ≤ x) (hx : x < 1) : (mk3 A B c p).acc x = B := by
  simp only [Seller3.acc, mk3_E, if_pos (p.c0.le.trans hx0), if_pos hx0, if_neg (not_le.mpr hx)]
  ring

lemma mk3_acc_high (hx : 1 ≤ x) : (mk3 A B c p).acc x = 1 := by
  simp only [Seller3.acc, mk3_E, if_pos (zero_le_one.trans hx), if_pos (p.c1.le.trans hx),
    if_pos hx]
  ring

lemma mk3_acc_ge (h0 : 0 ≤ x) : A ≤ (mk3 A B c p).acc x := by
  rcases lt_or_ge x c with h | h
  · rw [mk3_acc_low p h0 h]
  · rcases lt_or_ge x 1 with h' | h'
    · rw [mk3_acc_mid p h h']; exact p.ab.le
    · rw [mk3_acc_high p h']; exact p.A1.le

lemma mk3_firstBest (hv : 0 ≤ v) :
    (mk3 A B c p).firstBest v = A * v + (B - A) * max v c + (1 - B) * max v 1 := by
  simp only [Seller3.firstBest, mk3_E, max_eq_left hv]

lemma α3_nonneg (hv : 0 ≤ v) : 0 ≤ α3 A B c v := by
  unfold α3; split
  · exact mul_nonneg p.a.le hv
  · split
    · rename_i h1 h2; exact (p.den (le_of_lt (lt_of_not_ge h1))).le
    · exact le_rfl

lemma β3_nonneg : 0 ≤ β3 A B c v := by
  unfold β3; split
  · rename_i h; exact mul_nonneg (sub_nonneg.mpr p.ab.le) (sub_nonneg.mpr h.1.le)
  · exact le_rfl

lemma γ3_nonneg : 0 ≤ γ3 B c v := by
  unfold γ3; split
  · rename_i h; exact mul_nonneg (sub_nonneg.mpr p.b.le) (sub_nonneg.mpr h.1.le)
  · exact le_rfl

lemma δ3_nonneg : 0 ≤ δ3 A B c v := by
  unfold δ3; split
  · rename_i h
    have h1 := (one_lt_h p).trans h
    exact add_nonneg (mul_nonneg (sub_nonneg.mpr p.ab.le) (by linarith [p.c1]))
      (mul_nonneg (sub_nonneg.mpr p.b.le) (by linarith))
  · exact le_rfl

lemma lb3R_nonneg (hv : 0 ≤ v) (R : ℝ) : 0 ≤ lb3R A B c v R := by
  unfold lb3R
  have := ind_nonneg (P := v ≤ R) (α3_nonneg p hv)
  have := ind_nonneg (P := R ≤ g A B c v) (β3_nonneg p (v := v))
  have := ind_nonneg (P := R ≤ g₂ B v) (γ3_nonneg p (v := v))
  have := ind_nonneg (P := R ≤ g₁ A v) (δ3_nonneg p (v := v))
  linarith

/-- Inequality (iii) of the proof: the welfare loss of any best response. -/
theorem mk3_loss {R : ℝ} {a : Option ℝ} (hv : 0 ≤ v) (hR0 : 0 ≤ R) (hR1 : R ≤ 1)
    (hb : BestResponse (mk3 A B c p) R v a) :
    (mk3 A B c p).firstBest v - (mk3 A B c p).welfare v a ≤ lb3R A B c v R := by
  obtain ⟨hf, hbest⟩ := hb
  have hA := p.a; have hAB := p.ab; have hB1 := p.b; have hc0 := p.c0; have hc1 := p.c1
  have hh := one_lt_h p
  have hFB := mk3_firstBest p hv
  have i1 := ind_nonneg (P := v ≤ R) (α3_nonneg p hv)
  have i2 := ind_nonneg (P := R ≤ g A B c v) (β3_nonneg p (v := v))
  have i3 := ind_nonneg (P := R ≤ g₂ B v) (γ3_nonneg p (v := v))
  have i4 := ind_nonneg (P := R ≤ g₁ A v) (δ3_nonneg p (v := v))
  have h1 := hbest (some 1) hR1
  rw [Seller3.profit, mk3_acc_high p le_rfl, mul_one] at h1
  -- the conditions under which a shading loss can occur
  have cg : ∀ z, R ≤ z → (v - c) * B ≤ (v - z) * A → R ≤ g A B c v := by
    intro z hz hcz
    unfold g
    have : (v - c) * B / A ≤ v - R := by
      rw [div_le_iff₀ hA]; nlinarith
    linarith
  have cg₂ : 1 < v → v - 1 ≤ (v - R) * B → R ≤ g₂ B v := by
    intro hv1 hz
    unfold g₂
    have : (v - 1) / B ≤ v - R := by rw [div_le_iff₀ p.b0]; linarith
    linarith
  have cg₁ : v - 1 ≤ (v - R) * A → R ≤ g₁ A v := by
    intro hz
    unfold g₁
    have : (v - 1) / A ≤ v - R := by rw [div_le_iff₀ hA]; linarith
    linarith
  cases a with
  | none =>
    have hR := hbest (some R) (le_refl R)
    simp only [Seller3.profit] at hR
    have hacc := mk3_acc_ge p hR0
    have hvR : v ≤ R := by
      by_contra hcon
      push_neg at hcon
      nlinarith [mul_pos (sub_pos.mpr hcon) (lt_of_lt_of_le hA hacc)]
    have hW : (mk3 A B c p).welfare v none = (B - A) * c + (1 - B) := by
      simp only [Seller3.welfare, Seller3.meanCost, mk3_E, id]; ring
    rw [hW, hFB]
    unfold lb3R
    rw [if_pos hvR]
    unfold α3
    rcases le_or_gt v c with hvc | hvc
    · rw [if_pos hvc, max_eq_right hvc, max_eq_right (hvc.trans hc1.le)]
      linarith
    · rw [if_neg (not_le.mpr hvc), if_pos (hvR.trans hR1), max_eq_left hvc.le,
        max_eq_right (hvR.trans hR1)]
      linarith
  | some q =>
    have hq : R ≤ q := hf
    have h0 := hbest none trivial
    simp only [Seller3.profit] at h0 h1
    rcases lt_or_ge q c with hqc | hqc
    · -- trade only with the cost-0 atom
      have hacc := mk3_acc_low p (hR0.trans hq) hqc
      have hW : (mk3 A B c p).welfare v (some q) = A * v + (B - A) * c + (1 - B) := by
        simp only [Seller3.welfare, mk3_E, if_pos (hR0.trans hq), if_neg (not_le.mpr hqc),
          if_neg (not_le.mpr (hqc.trans hc1))]; ring
      rw [hW, hFB]
      rw [hacc] at h1
      rcases le_or_gt v c with hvc | hvc
      · rw [max_eq_right hvc, max_eq_right (hvc.trans hc1.le)]
        linarith [lb3R_nonneg p hv R]
      · have hm := hbest (some c) (hq.trans hqc.le)
        simp only [Seller3.profit, mk3_acc_mid p le_rfl hc1, hacc] at hm
        have hRg := cg q hq hm
        rw [max_eq_left hvc.le]
        unfold lb3R
        rw [if_pos hRg]
        rcases le_or_gt v 1 with hv1 | hv1
        · have hb3 : β3 A B c v = (B - A) * (v - c) := by
            unfold β3; rw [if_pos ⟨hvc, hv1.trans hh.le⟩]
          rw [hb3, max_eq_right hv1]
          linarith
        · have hRg₂ : R ≤ g₂ B v := cg₂ hv1 (by nlinarith)
          have hRg₁ : R ≤ g₁ A v := cg₁ (by nlinarith)
          rw [max_eq_left hv1.le, if_pos hRg₂, if_pos hRg₁]
          rcases le_or_gt v (h B c) with hvh | hvh
          · have hb3 : β3 A B c v = (B - A) * (v - c) := by
              unfold β3; rw [if_pos ⟨hvc, hvh⟩]
            have hg3 : γ3 B c v = (1 - B) * (v - 1) := by
              unfold γ3; rw [if_pos ⟨hv1, hvh⟩]
            rw [hb3, hg3]
            linarith [δ3_nonneg p (v := v)]
          · have hd3 : δ3 A B c v = (B - A) * (v - c) + (1 - B) * (v - 1) := by
              unfold δ3; rw [if_pos hvh]
            rw [hd3]
            linarith [β3_nonneg p (v := v), γ3_nonneg p (v := v)]
    · rcases lt_or_ge q 1 with hq1 | hq1
      · -- trade with the cost-0 and cost-c atoms
        have hacc := mk3_acc_mid p hqc hq1
        have hW : (mk3 A B c p).welfare v (some q) = A * v + (B - A) * v + (1 - B) := by
          simp only [Seller3.welfare, mk3_E, if_pos (hc0.le.trans hqc), if_pos hqc,
            if_neg (not_le.mpr hq1)]; ring
        rw [hW, hFB]
        rw [hacc] at h0 h1
        have hvq : q ≤ v := by nlinarith [p.b0]
        rw [max_eq_left (hqc.trans hvq)]
        rcases le_or_gt v 1 with hv1 | hv1
        · rw [max_eq_right hv1]; linarith [lb3R_nonneg p hv R]
        · rw [max_eq_left hv1.le]
          rcases le_or_gt v (h B c) with hvh | hvh
          · have hRg₂ : R ≤ g₂ B v := cg₂ hv1 (by nlinarith [p.b0])
            unfold lb3R
            have hg3 : γ3 B c v = (1 - B) * (v - 1) := by
              unfold γ3; rw [if_pos ⟨hv1, hvh⟩]
            rw [if_pos hRg₂, hg3]
            linarith
          · exfalso
            have hs := shift_cost p hvh
            unfold g₂ at hs
            have : v - c < (v - 1) / B := by linarith
            rw [lt_div_iff₀ p.b0] at this
            nlinarith [p.b0]
      · -- trade with every atom
        have hacc := mk3_acc_high p hq1
        have hW : (mk3 A B c p).welfare v (some q) = v := by
          simp only [Seller3.welfare, mk3_E, if_pos (zero_le_one.trans hq1),
            if_pos (hc1.le.trans hq1), if_pos hq1]; ring
        rw [hacc] at h0
        have hv1 : 1 ≤ v := by linarith
        rw [hW, hFB, max_eq_left (hc1.le.trans hv1), max_eq_left hv1]
        linarith [lb3R_nonneg p hv R]

/-- Averaging the loss bound over the reserve law gives at most `L * firstBest v`.
`P v` stands for `ν(R < v)` and `Q y` for `ν(R ≤ y)`. -/
theorem mk3_expect (hl : 1 ≤ 7 * L) (h9 : Nine L) (h10 : Ten L) (P Q : ℝ → ℝ)
    (hP : ∀ x v, x < v → x < 1 → N A B c L x ≤ P v)
    (hQ : ∀ y z, y < z → z < 1 → Q y ≤ N A B c L z) (hv : 0 ≤ v) :
    α3 A B c v * (1 - P v) + β3 A B c v * Q (g A B c v) + γ3 B c v * Q (g₂ B v) +
      δ3 A B c v * Q (g₁ A v) ≤ L * (mk3 A B c p).firstBest v := by
  have hA := p.a; have hAB := p.ab; have hB1 := p.b; have hc0 := p.c0; have hc1 := p.c1
  have hh := one_lt_h p
  have hL : 0 ≤ L := by linarith
  have hFB := mk3_firstBest p hv
  have Nn := N_nonneg A B c L
  have N1 := N_le_one p hl
  have hA1 := p.A1
  rcases le_or_gt v c with hvc | hcv
  · have ea : α3 A B c v = A * v := by unfold α3; rw [if_pos hvc]
    have eb : β3 A B c v = 0 := by unfold β3; rw [if_neg (fun h => by linarith [h.1])]
    have eg : γ3 B c v = 0 := by unfold γ3; rw [if_neg (fun h => by linarith [h.1])]
    have ed : δ3 A B c v = 0 := by unfold δ3; rw [if_neg (by linarith)]
    rw [ea, eb, eg, ed, hFB, max_eq_right hvc, max_eq_right (hvc.trans hc1.le)]
    rcases hv.eq_or_lt with h0 | h0
    · rw [← h0]
      have := mul_nonneg hL p.m0.le; unfold mean at this
      linarith
    · have key : A * v * (1 - P v) ≤ L * mean A B c + L * A * v := by
        apply aff_limit (k := A) h0
        intro x hx0 hxv
        have hNx := hP x v hxv (by linarith)
        rw [N_eq_T (hxv.le.trans hvc)] at hNx
        have ht := T_premise (m := mean A B c) (L := L) hA hx0
        have hT0 := T_nonneg A (mean A B c) L x
        have e1 : A * v * (1 - P v) ≤ A * v * (1 - T A (mean A B c) L x) :=
          mul_le_mul_of_nonneg_left (by linarith) (by positivity)
        have e2 : A * (v - x) * (1 - T A (mean A B c) L x) ≤ A * (v - x) :=
          mul_le_of_le_one_right (mul_nonneg hA.le (by linarith)) (by linarith)
        linarith
      unfold mean at key
      linarith
  · rcases le_or_gt v 1 with hv1 | hv1
    · have ea : α3 A B c v = B * v - (B - A) * c := by
        unfold α3; rw [if_neg (not_le.mpr hcv), if_pos hv1]
      have eb : β3 A B c v = (B - A) * (v - c) := by
        unfold β3; rw [if_pos ⟨hcv, hv1.trans hh.le⟩]
      have eg : γ3 B c v = 0 := by unfold γ3; rw [if_neg (fun h => by linarith [h.1])]
      have ed : δ3 A B c v = 0 := by unfold δ3; rw [if_neg (by linarith)]
      rw [ea, eb, eg, ed, hFB, max_eq_left hcv.le, max_eq_right hv1]
      have key : (B * v - (B - A) * c) * (1 - P v) + (B - A) * (v - c) * Q (g A B c v) ≤
          L * (1 - B) + L * B * v := by
        apply aff_limit (k := 2 * B - A) hcv
        intro x hcx hxv
        have hNx := hP x v hxv (by linarith)
        have hgx : g A B c v < g A B c x := g_anti p hxv
        have hgc : g A B c x ≤ c := p.g_le hcx.le
        have hQx := hQ _ _ hgx (by linarith)
        rw [N_eq_T hgc] at hQx
        have hpsi := psi_le_N p hl hcx
        have hprem := psi_premise (L := L) p hcx
        have hdx := (p.den hcx.le).le
        have hT0 := T_nonneg A (mean A B c) L (g A B c x)
        have hT1 := T_le_one hA p.m0.le hL (g A B c x)
        have hNx1 := N1 x
        have e1 : (B * v - (B - A) * c) * (1 - P v) ≤ (B * v - (B - A) * c) * (1 - N A B c L x) :=
          mul_le_mul_of_nonneg_left (by linarith) (p.den (by linarith)).le
        have e2 : (B - A) * (v - c) * Q (g A B c v) ≤
            (B - A) * (v - c) * T A (mean A B c) L (g A B c x) :=
          mul_le_mul_of_nonneg_left hQx (mul_nonneg (by linarith) (by linarith))
        have e3 : (B * x - (B - A) * c) * (1 - N A B c L x) ≤
            (B * x - (B - A) * c) * (1 - psi A B c L x) :=
          mul_le_mul_of_nonneg_left (by linarith) hdx
        have e4 : B * (v - x) * (1 - N A B c L x) ≤ B * (v - x) :=
          mul_le_of_le_one_right (mul_nonneg p.b0.le (by linarith)) (by linarith [Nn x])
        have e5 : (B - A) * (v - x) * T A (mean A B c) L (g A B c x) ≤ (B - A) * (v - x) :=
          mul_le_of_le_one_right (mul_nonneg (by linarith) (by linarith)) hT1
        linarith
      linarith
    · rcases le_or_gt v (h B c) with hvh | hvh
      · have ea : α3 A B c v = 0 := by
          unfold α3; rw [if_neg (not_le.mpr hcv), if_neg (not_le.mpr hv1)]
        have eb : β3 A B c v = (B - A) * (v - c) := by
          unfold β3; rw [if_pos ⟨hcv, hvh⟩]
        have eg : γ3 B c v = (1 - B) * (v - 1) := by unfold γ3; rw [if_pos ⟨hv1, hvh⟩]
        have ed : δ3 A B c v = 0 := by unfold δ3; rw [if_neg (not_lt.mpr hvh)]
        rw [ea, eb, eg, ed, hFB, max_eq_left hcv.le, max_eq_left hv1.le]
        have key : (B - A) * (v - c) * Q (g A B c v) + (1 - B) * (v - 1) * Q (g₂ B v) ≤
            0 + L * v := by
          apply aff_limit (k := 1 - A) hv1
          intro x hx1 hxv
          have hgx : g A B c v < g A B c x := g_anti p hxv
          have hgc : g A B c x ≤ c := p.g_le (by linarith)
          have hQx := hQ _ _ hgx (by linarith)
          have hg2 : g₂ B v < g₂ B x := gk_anti p.b0 hB1 hxv
          have hQ2 := hQ _ _ hg2 (gk_lt_one p.b0 hB1 hx1)
          have h9x := h9 A B c x p hx1 (by linarith)
          have hN1 := N1 (g A B c x)
          have hN2 := N1 (g₂ B x)
          have e1 : (B - A) * (v - c) * Q (g A B c v) ≤ (B - A) * (v - c) * N A B c L (g A B c x) :=
            mul_le_mul_of_nonneg_left hQx (mul_nonneg (by linarith) (by linarith))
          have e2 : (1 - B) * (v - 1) * Q (g₂ B v) ≤ (1 - B) * (v - 1) * N A B c L (g₂ B x) :=
            mul_le_mul_of_nonneg_left hQ2 (mul_nonneg (by linarith) (by linarith))
          have e3 : (B - A) * (v - x) * N A B c L (g A B c x) ≤ (B - A) * (v - x) :=
            mul_le_of_le_one_right (mul_nonneg (by linarith) (by linarith)) hN1
          have e4 : (1 - B) * (v - x) * N A B c L (g₂ B x) ≤ (1 - B) * (v - x) :=
            mul_le_of_le_one_right (mul_nonneg (by linarith) (by linarith)) hN2
          linarith
        linarith
      · have ea : α3 A B c v = 0 := by
          unfold α3; rw [if_neg (not_le.mpr hcv), if_neg (not_le.mpr hv1)]
        have eb : β3 A B c v = 0 := by unfold β3; rw [if_neg (fun h => by linarith [h.2])]
        have eg : γ3 B c v = 0 := by unfold γ3; rw [if_neg (fun h => by linarith [h.2])]
        have ed : δ3 A B c v = (B - A) * (v - c) + (1 - B) * (v - 1) := by
          unfold δ3; rw [if_pos hvh]
        rw [ea, eb, eg, ed, hFB, max_eq_left hcv.le, max_eq_left hv1.le]
        have key : ((B - A) * (v - c) + (1 - B) * (v - 1)) * Q (g₁ A v) ≤ 0 + L * v := by
          apply aff_limit (k := 1 - A) hvh
          intro x hxh hxv
          have hx1 : 1 < x := hh.trans hxh
          have hg1 : g₁ A v < g₁ A x := gk_anti hA hA1 hxv
          have hQ1 := hQ _ _ hg1 (gk_lt_one hA hA1 hx1)
          have h10x := h10 A B c x p hxh
          have hN := N1 (g₁ A x)
          have e1 : ((B - A) * (v - c) + (1 - B) * (v - 1)) * Q (g₁ A v) ≤
              ((B - A) * (v - c) + (1 - B) * (v - 1)) * N A B c L (g₁ A x) :=
            mul_le_mul_of_nonneg_left hQ1 (by nlinarith)
          have e2 : (1 - A) * (v - x) * N A B c L (g₁ A x) ≤ (1 - A) * (v - x) :=
            mul_le_of_le_one_right (mul_nonneg (by linarith) (by linarith)) hN
          linarith
        linarith

end three

/-! ## The normalized two-point seller -/

/-- Costs `0, 1` with probabilities `C, 1 - C` (the third slot has probability `0`). -/
def mk2 (C : ℝ) (h0 : 0 < C) (h1 : C < 1) : Seller3 where
  c := ![0, 1, 1]
  f := ![C, 1 - C, 0]
  c_nonneg := by intro i; fin_cases i <;> simp
  f_nonneg := by intro i; fin_cases i <;> simp [h0.le, sub_nonneg.mpr h1.le]
  f_sum := by simp [Fin.sum_univ_three]

def α2 (C v : ℝ) := if v ≤ 1 then C * v else 0
def δ2 (C v : ℝ) := if 1 < v then (1 - C) * (v - 1) else 0
def lb2R (C v R : ℝ) : ℝ := (if v ≤ R then α2 C v else 0) + (if R ≤ g₁ C v then δ2 C v else 0)

section two
variable {C : ℝ} (h0 : 0 < C) (h1 : C < 1)
include h0 h1

lemma mk2_E (φ : ℝ → ℝ) : (mk2 C h0 h1).E φ = C * φ 0 + (1 - C) * φ 1 := by
  simp [Seller3.E, mk2, Fin.sum_univ_three]

lemma mk2_acc_low (hx0 : 0 ≤ x) (hx : x < 1) : (mk2 C h0 h1).acc x = C := by
  simp only [Seller3.acc, mk2_E, if_pos hx0, if_neg (not_le.mpr hx)]; ring

lemma mk2_acc_high (hx : 1 ≤ x) : (mk2 C h0 h1).acc x = 1 := by
  simp only [Seller3.acc, mk2_E, if_pos (zero_le_one.trans hx), if_pos hx]; ring

lemma mk2_firstBest (hv : 0 ≤ v) : (mk2 C h0 h1).firstBest v = C * v + (1 - C) * max v 1 := by
  simp only [Seller3.firstBest, mk2_E, max_eq_left hv]

lemma α2_nonneg (hv : 0 ≤ v) : 0 ≤ α2 C v := by
  unfold α2; split
  · exact mul_nonneg h0.le hv
  · exact le_rfl

lemma δ2_nonneg : 0 ≤ δ2 C v := by
  unfold δ2; split
  · rename_i h; exact mul_nonneg (by linarith) (by linarith)
  · exact le_rfl

lemma lb2R_nonneg (hv : 0 ≤ v) (R : ℝ) : 0 ≤ lb2R C v R := by
  unfold lb2R
  have := ind_nonneg (P := v ≤ R) (α2_nonneg h0 h1 hv)
  have := ind_nonneg (P := R ≤ g₁ C v) (δ2_nonneg h0 h1 (v := v))
  linarith

theorem mk2_loss {R : ℝ} {a : Option ℝ} (hv : 0 ≤ v) (hR0 : 0 ≤ R) (hR1 : R ≤ 1)
    (hb : BestResponse (mk2 C h0 h1) R v a) :
    (mk2 C h0 h1).firstBest v - (mk2 C h0 h1).welfare v a ≤ lb2R C v R := by
  obtain ⟨hf, hbest⟩ := hb
  have hFB := mk2_firstBest h0 h1 hv
  have i1 := ind_nonneg (P := v ≤ R) (α2_nonneg h0 h1 hv)
  have i2 := ind_nonneg (P := R ≤ g₁ C v) (δ2_nonneg h0 h1 (v := v))
  cases a with
  | none =>
    have hR := hbest (some R) (le_refl R)
    simp only [Seller3.profit] at hR
    have hacc : C ≤ (mk2 C h0 h1).acc R := by
      rcases lt_or_ge R 1 with h | h
      · rw [mk2_acc_low h0 h1 hR0 h]
      · rw [mk2_acc_high h0 h1 h]; exact h1.le
    have hvR : v ≤ R := by
      by_contra hcon
      push_neg at hcon
      nlinarith [mul_pos (sub_pos.mpr hcon) (lt_of_lt_of_le h0 hacc)]
    have hW : (mk2 C h0 h1).welfare v none = 1 - C := by
      simp only [Seller3.welfare, Seller3.meanCost, mk2_E, id]; ring
    rw [hW, hFB]
    unfold lb2R α2
    rw [if_pos hvR, if_pos (hvR.trans hR1), max_eq_right (hvR.trans hR1)]
    linarith
  | some q =>
    have hq : R ≤ q := hf
    have hh0 := hbest none trivial
    have hh1 := hbest (some 1) hR1
    simp only [Seller3.profit, mk2_acc_high h0 h1 le_rfl, mul_one] at hh0 hh1
    rcases lt_or_ge q 1 with hq1 | hq1
    · have hacc := mk2_acc_low h0 h1 (hR0.trans hq) hq1
      have hW : (mk2 C h0 h1).welfare v (some q) = C * v + (1 - C) := by
        simp only [Seller3.welfare, mk2_E, if_pos (hR0.trans hq), if_neg (not_le.mpr hq1)]; ring
      rw [hW, hFB]
      rw [hacc] at hh1
      rcases le_or_gt v 1 with hv1 | hv1
      · rw [max_eq_right hv1]; linarith [lb2R_nonneg h0 h1 hv R]
      · have hRg : R ≤ g₁ C v := by
          unfold g₁
          have : (v - 1) / C ≤ v - R := by rw [div_le_iff₀ h0]; nlinarith
          linarith
        unfold lb2R δ2
        rw [if_pos hRg, if_pos hv1, max_eq_left hv1.le]
        linarith
    · have hacc := mk2_acc_high h0 h1 hq1
      have hW : (mk2 C h0 h1).welfare v (some q) = v := by
        simp only [Seller3.welfare, mk2_E, if_pos (zero_le_one.trans hq1), if_pos hq1]; ring
      rw [hacc] at hh0
      have hv1 : 1 ≤ v := by linarith
      rw [hW, hFB, max_eq_left hv1]
      linarith [lb2R_nonneg h0 h1 hv R]

theorem mk2_expect (hl : 1 ≤ 7 * L) (P Q : ℝ → ℝ)
    (hP : ∀ x v, x < v → x < 1 → T C (1 - C) L x ≤ P v)
    (hQ : ∀ y z, y < z → z < 1 → Q y ≤ T C (1 - C) L z) (hv : 0 ≤ v) :
    α2 C v * (1 - P v) + δ2 C v * Q (g₁ C v) ≤ L * (mk2 C h0 h1).firstBest v := by
  have hL : 0 ≤ L := by linarith
  have hFB := mk2_firstBest h0 h1 hv
  rcases le_or_gt v 1 with hv1 | hv1
  · have ea : α2 C v = C * v := by unfold α2; rw [if_pos hv1]
    have ed : δ2 C v = 0 := by unfold δ2; rw [if_neg (not_lt.mpr hv1)]
    rw [ea, ed, hFB, max_eq_right hv1]
    rcases hv.eq_or_lt with hz | hz
    · rw [← hz]; nlinarith
    · have key : C * v * (1 - P v) ≤ L * (1 - C) + L * C * v := by
        apply aff_limit (k := C) hz
        intro x hx0 hxv
        have hNx := hP x v hxv (by linarith)
        have ht := T_premise (m := 1 - C) (L := L) h0 hx0
        have hT0 := T_nonneg C (1 - C) L x
        have e1 : C * v * (1 - P v) ≤ C * v * (1 - T C (1 - C) L x) :=
          mul_le_mul_of_nonneg_left (by linarith) (by positivity)
        have e2 : C * (v - x) * (1 - T C (1 - C) L x) ≤ C * (v - x) :=
          mul_le_of_le_one_right (mul_nonneg h0.le (by linarith)) (by linarith)
        linarith
      linarith
  · have ea : α2 C v = 0 := by unfold α2; rw [if_neg (not_le.mpr hv1)]
    have ed : δ2 C v = (1 - C) * (v - 1) := by unfold δ2; rw [if_pos hv1]
    rw [ea, ed, hFB, max_eq_left hv1.le]
    have key : (1 - C) * (v - 1) * Q (g₁ C v) ≤ 0 + L * v := by
      apply aff_limit (k := 1 - C) hv1
      intro x hx1 hxv
      have hg : g₁ C v < g₁ C x := gk_anti h0 h1 hxv
      have hQx := hQ _ _ hg (gk_lt_one h0 h1 hx1)
      have hs := shading_bound (A := C) (B := 1) (c := 1) (L := L) h0 h1 le_rfl one_pos hl hx1.le
      have em : mean C 1 1 = 1 - C := by unfold mean; ring
      have eg : g C 1 1 x = g₁ C x := by unfold g g₁; ring
      rw [em, eg, one_mul] at hs
      have hT1 := T_le_one h0 (sub_nonneg.mpr h1.le) hL (g₁ C x)
      have e1 : (1 - C) * (v - 1) * Q (g₁ C v) ≤ (1 - C) * (v - 1) * T C (1 - C) L (g₁ C x) :=
        mul_le_mul_of_nonneg_left hQx (mul_nonneg (by linarith) (by linarith))
      have e2 : (1 - C) * (v - x) * T C (1 - C) L (g₁ C x) ≤ (1 - C) * (v - x) :=
        mul_le_of_le_one_right (mul_nonneg (by linarith) (by linarith)) hT1
      linarith
    linarith

end two

/-! ## The one-point seller -/

/-- All cost mass at `0`. -/
def mk1 : Seller3 where
  c := ![0, 0, 0]
  f := ![1, 0, 0]
  c_nonneg := by intro i; fin_cases i <;> simp
  f_nonneg := by intro i; fin_cases i <;> simp
  f_sum := by simp [Fin.sum_univ_three]

lemma mk1_E (φ : ℝ → ℝ) : mk1.E φ = φ 0 := by
  simp [Seller3.E, mk1, Fin.sum_univ_three]

/-- With a single cost `0` and reserve `0`, every best response is efficient. -/
theorem mk1_loss {a : Option ℝ} (hv : 0 ≤ v) (hb : BestResponse mk1 0 v a) :
    mk1.firstBest v ≤ mk1.welfare v a := by
  obtain ⟨hf, hbest⟩ := hb
  have hFB : mk1.firstBest v = v := by simp [Seller3.firstBest, mk1_E, hv]
  cases a with
  | none =>
    have h := hbest (some 0) le_rfl
    simp [Seller3.profit, Seller3.acc, mk1_E] at h
    simp [hFB, Seller3.welfare, Seller3.meanCost, mk1_E]
    linarith
  | some q =>
    have hq : 0 ≤ q := hf
    simp [hFB, Seller3.welfare, mk1_E, hq]

/-! ## Buyer types below every cost -/

/-- A buyer whose value is at most every cost loses nothing at any best response. -/
theorem firstBest_le_welfare_of_low (S : Seller3) {R : ℝ} {a : Option ℝ}
    (hv : ∀ i, v ≤ S.c i) (hb : BestResponse S R v a) : S.firstBest v ≤ S.welfare v a := by
  obtain ⟨-, hbest⟩ := hb
  have hFB : S.firstBest v = S.meanCost := by
    unfold Seller3.firstBest Seller3.meanCost
    exact S.E_congr (fun i => by simp [max_eq_right (hv i)])
  rw [hFB]
  cases a with
  | none => exact le_rfl
  | some q =>
    have h0 := hbest none trivial
    simp only [Seller3.profit] at h0
    -- each traded atom has cost exactly `v`, or the trade has probability zero
    have key : ∀ i, S.f i * (if S.c i ≤ q then v else S.c i) = S.f i * S.c i := by
      intro i
      by_cases hi : S.c i ≤ q
      · rw [if_pos hi]
        by_cases hvq : q ≤ v
        · have : S.c i = v := le_antisymm (hi.trans hvq) (hv i)
          rw [this]
        · push_neg at hvq
          have hacc : S.acc q = 0 := by
            have := S.acc_nonneg q
            nlinarith
          have hterm : S.f i * (if S.c i ≤ q then 1 else 0) = 0 := by
            have hsum : ∑ j, S.f j * (if S.c j ≤ q then 1 else 0) = 0 := hacc
            have hnn : ∀ j ∈ (Finset.univ : Finset (Fin 3)),
                0 ≤ S.f j * (if S.c j ≤ q then (1:ℝ) else 0) :=
              fun j _ => mul_nonneg (S.f_nonneg j) (by split <;> norm_num)
            exact (Finset.sum_eq_zero_iff_of_nonneg hnn).mp hsum i (Finset.mem_univ _)
          rw [if_pos hi, mul_one] at hterm
          rw [hterm, zero_mul, zero_mul]
      · rw [if_neg hi]
    unfold Seller3.welfare Seller3.meanCost Seller3.E
    exact le_of_eq (Finset.sum_congr rfl (fun i _ => (key i).symm))

end Bellam3
