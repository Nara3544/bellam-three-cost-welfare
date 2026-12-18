import BellamUpper

/-!
# Bellam's Conjecture 8 for sellers with at most three costs

The guarantee of reserve-price mechanisms over all instances

  `guarantee3 = inf over (seller law S with at most 3 cost points,
                          buyer law μ on [0,∞) with finite mean, E max(V,C) > 0)
                sup over reserves R ≥ 0
                inf over best-response selections σ of the buyer
                E[welfare] / E[max(V, C)]`

equals `ρ₃ = 1 - Lstar` (`guarantee3_eq`). Here a selection is any function
choosing, for each buyer value, one of the buyer's best responses (ties are
broken against welfare by taking the infimum); welfare is the value of the
final owner of the good.
-/

open MeasureTheory Set
open scoped ENNReal

namespace Bellam3

/-! ## Facts on the family buyer -/

section family
variable {A B c : ℝ} (p : Seller A B c) (hg : 0 < g A B c (h B c))
include p hg

lemma fam_isBuyer : IsBuyer (famBuyer A B c) := by
  obtain ⟨hH1, hw0, hwc, -, -⟩ := fam_facts p hg
  have hA := p.a; have hAB := p.ab; have hB1 := p.b; have hc0 := p.c0; have hc1 := p.c1
  have hr1 : 0 ≤ (B - A) * (h B c - c) / (A * g A B c (h B c)) :=
    div_nonneg (mul_nonneg (by linarith) (by linarith)) (by positivity)
  have hr2 : 0 ≤ (1 - B) * (h B c - 1) / (A * c) :=
    div_nonneg (mul_nonneg (by linarith) (by linarith)) (by positivity)
  have hZ : 0 < 1 + (B - A) * (h B c - c) / (A * g A B c (h B c)) + (1 - B) * (h B c - 1) / (A * c) := by
    linarith
  refine ⟨⟨?_⟩, ?_, ?_⟩
  · rw [← lintegral_one, famBuyer_lint, ← ENNReal.ofReal_one,
      ofReal_combo (by positivity) hr1 hr2 zero_le_one zero_le_one zero_le_one]
    congr 1; rw [mul_one, mul_one, one_div_mul_cancel hZ.ne']
  · rw [← lintegral_indicator_one measurableSet_Iio, famBuyer_lint]
    simp [indicator_of_notMem, not_lt.mpr hw0.le, not_lt.mpr hc0.le,
      not_lt.mpr (show (0:ℝ) ≤ h B c by linarith)]
  · rw [famBuyer_lint, ofReal_combo (by positivity) hr1 hr2 (by linarith) hw0.le hc0.le]
    exact ENNReal.ofReal_lt_top

lemma fam_Wfb_pos : 0 < Wfb (mk3 A B c p) (famBuyer A B c) := by
  obtain ⟨hH1, hw0, hwc, -, -⟩ := fam_facts p hg
  have hA := p.a; have hAB := p.ab; have hB1 := p.b; have hc0 := p.c0; have hc1 := p.c1
  have hr1 : 0 ≤ (B - A) * (h B c - c) / (A * g A B c (h B c)) :=
    div_nonneg (mul_nonneg (by linarith) (by linarith)) (by positivity)
  have hr2 : 0 ≤ (1 - B) * (h B c - 1) / (A * c) :=
    div_nonneg (mul_nonneg (by linarith) (by linarith)) (by positivity)
  have hS := mk3 A B c p
  have fbH : h B c ≤ (mk3 A B c p).firstBest (h B c) := by
    rw [mk3_firstBest p (by linarith)]
    have := le_max_left (h B c) c; have := le_max_left (h B c) 1
    nlinarith
  unfold Wfb
  rw [famBuyer_lint, ofReal_combo (by positivity) hr1 hr2
    ((mk3 A B c p).firstBest_nonneg (by linarith)) ((mk3 A B c p).firstBest_nonneg hw0.le)
    ((mk3 A B c p).firstBest_nonneg hc0.le), ENNReal.ofReal_pos]
  have := mul_nonneg hr1 ((mk3 A B c p).firstBest_nonneg hw0.le)
  have := mul_nonneg hr2 ((mk3 A B c p).firstBest_nonneg hc0.le)
  apply mul_pos (by positivity)
  linarith

end family

/-! ## The guarantee and the main theorem -/

/-- The worst-case welfare guarantee of the best deterministic reserve, over all
seller laws with at most three cost points and all admissible buyer laws. -/
noncomputable def guarantee3 : ℝ≥0∞ :=
  ⨅ (S : Seller3) (μ : Measure ℝ) (_ : IsBuyer μ) (_ : 0 < Wfb S μ),
    ⨆ (R : ℝ) (_ : 0 ≤ R), ⨅ (σ : ℝ → Option ℝ) (_ : ∀ v, BestResponse S R v (σ v)),
      Wel S μ σ / Wfb S μ

lemma Lstar_nonneg' : 0 ≤ Lstar := by linarith [Lstar_seventh]

/-- **Lower bound.** For every seller law with at most three cost points and every
admissible buyer law there is a reserve `R ≥ 0` such that every best-response
selection achieves at least `ρ₃` of first-best welfare. -/
theorem three_cost_lower (S : Seller3) {μ : Measure ℝ} (hμ : IsBuyer μ) :
    ∃ R, 0 ≤ R ∧ ∀ σ : ℝ → Option ℝ, (∀ v, BestResponse S R v (σ v)) →
      ENNReal.ofReal rho3 * Wfb S μ ≤ Wel S μ σ := by
  obtain ⟨C⟩ := cert_all S
  rw [rho3_eq]
  exact cert_lower C Lstar_nonneg' (by linarith [Lstar_half]) hμ

/-- **Upper bound.** For every `ρ > ρ₃` there is a seller law with three cost points
and an admissible buyer law (three types) such that for every reserve `R ≥ 0`
some best-response selection achieves less than `ρ` of first-best welfare. -/
theorem three_cost_upper {ρ : ℝ} (hρ : rho3 < ρ) :
    ∃ (S : Seller3) (μ : Measure ℝ), IsBuyer μ ∧ 0 < Wfb S μ ∧
      ∀ R, 0 ≤ R → ∃ σ : ℝ → Option ℝ, (∀ v, BestResponse S R v (σ v)) ∧
        Wel S μ σ / Wfb S μ < ENNReal.ofReal ρ := by
  rw [rho3_eq] at hρ
  obtain ⟨z, ⟨A, B, c, v, p, he, hg, rfl⟩, hz⟩ :=
    exists_lt_of_lt_csSup family_nonempty (show 1 - ρ < Lstar by linarith)
  subst he
  refine ⟨mk3 A B c p, famBuyer A B c, fam_isBuyer p hg, fam_Wfb_pos p hg, fun R hR => ?_⟩
  obtain ⟨σ, hσ, hle⟩ := fam_upper p hg R hR
  have hz2 := (Lstar_le p rfl hg).trans Lstar_half
  refine ⟨σ, hσ, (ENNReal.div_le_of_le_mul hle).trans_lt ?_⟩
  exact (ENNReal.ofReal_lt_ofReal_iff (by linarith)).2 (by linarith)

/-- **Bellam's Conjecture 8, three costs.** The guarantee is exactly `ρ₃ = 1 - Lstar`. -/
theorem guarantee3_eq : guarantee3 = ENNReal.ofReal rho3 := by
  apply le_antisymm
  · apply ENNReal.le_of_forall_pos_le_add
    intro ε hε _
    have hρ : rho3 < rho3 + ε := by simpa using hε
    obtain ⟨S, μ, hμ, hpos, hup⟩ := three_cost_upper hρ
    calc guarantee3 ≤ ⨆ (R : ℝ) (_ : 0 ≤ R), ⨅ (σ : ℝ → Option ℝ)
          (_ : ∀ v, BestResponse S R v (σ v)), Wel S μ σ / Wfb S μ :=
          iInf_le_of_le S (iInf_le_of_le μ (iInf_le_of_le hμ (iInf_le_of_le hpos le_rfl)))
      _ ≤ ENNReal.ofReal (rho3 + ε) := by
          apply iSup₂_le
          intro R hR
          obtain ⟨σ, hσ, hlt⟩ := hup R hR
          exact iInf₂_le_of_le σ hσ hlt.le
      _ = ENNReal.ofReal rho3 + ε := by
          rw [ENNReal.ofReal_add (by rw [rho3_eq]; linarith [Lstar_half]) ε.coe_nonneg,
            ENNReal.ofReal_coe_nnreal]
  · apply le_iInf; intro S; apply le_iInf; intro μ; apply le_iInf; intro hμ
    apply le_iInf; intro hpos
    obtain ⟨R, hR, hlow⟩ := three_cost_lower S hμ
    refine le_iSup₂_of_le R hR (le_iInf₂ fun σ hσ => ?_)
    rw [ENNReal.le_div_iff_mul_le (Or.inl hpos.ne') (Or.inl (Wfb_lt_top S hμ).ne)]
    exact hlow σ hσ

/-- The same statement with `ρ₃` spelled out. -/
theorem guarantee3_eq_one_sub_Lstar : guarantee3 = ENNReal.ofReal (1 - Lstar) := by
  rw [guarantee3_eq, rho3_eq]

end Bellam3

#print axioms Bellam3.three_cost_lower
#print axioms Bellam3.three_cost_upper
#print axioms Bellam3.guarantee3_eq
#print axioms Bellam3.guarantee3_eq_one_sub_Lstar
