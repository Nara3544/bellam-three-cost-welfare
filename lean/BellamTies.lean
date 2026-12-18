import BellamMain

/-!
# Adverse ties: a measurable welfare-minimizing best response from five candidates

The paper's expected welfare (ties broken against welfare, Definition 2) is the integral of
the *smallest* welfare among the buyer's best responses. `guarantee3`
instead takes the infimum of `Wel S μ σ` over all best-response selections `σ`, where `Wel` is
a lower Lebesgue integral and `σ` is not required to be measurable. This file shows the two
agree, and that the minimizing selection can be chosen measurably.

* `cands S R` lists five actions: opting out, and offering `max R x` for `x ∈ {R, c₀, c₁, c₂}`.
* `exists_cand_same` : every best response has a candidate best response with the same
  acceptance set, hence the same welfare (`cand` reduction of a price to the largest cost
  it accepts).
* `bestResponse_iff_cands` : a feasible action is a best response iff no candidate earns more.
* `advIdx` : a welfare-minimizing candidate best response, chosen by a fixed order of the
  five candidates. `measurable_advIdx` : `v ↦ advIdx S R v` is measurable, and so is the
  realized welfare `advWel S R` (`measurable_advWel`).
* `advWel_le` : `advWel S R v` is at most the welfare of **every** best response, and is
  attained by one (`advSel_best`). So it is the welfare under adverse ties.
* `iInf_Wel_eq` : `⨅ σ (best responses), Wel S μ σ = ∫⁻ v, ofReal (advWel S R v) ∂μ`, the
  integral of a measurable function.
* `guarantee3_eq_adverse` : `guarantee3` written with the adverse-tie expected welfare.
-/

noncomputable section
namespace Bellam3

open MeasureTheory Set Finset
open scoped ENNReal

namespace Seller3
variable (S : Seller3)

/-- Welfare of an offer as a sum over cost points. -/
lemma welfare_some_eq (v p : ℝ) :
    S.welfare v (some p) = ∑ i, S.f i * (if S.c i ≤ p then v else S.c i) := rfl

lemma measurable_profit (a : Option ℝ) : Measurable fun v => S.profit v a := by
  cases a with
  | none => exact measurable_const
  | some p => exact (measurable_id.sub measurable_const).mul measurable_const

lemma measurable_welfare (a : Option ℝ) : Measurable fun v => S.welfare v a := by
  cases a with
  | none => exact measurable_const
  | some p =>
    simp only [welfare_some_eq]
    refine Finset.measurable_sum _ fun i _ => measurable_const.mul ?_
    split_ifs
    · exact measurable_id
    · exact measurable_const

end Seller3

/-- The five candidate actions under reserve `R`. -/
def cands (S : Seller3) (R : ℝ) : Fin 5 → Option ℝ :=
  ![none, some (max R R), some (max R (S.c 0)), some (max R (S.c 1)), some (max R (S.c 2))]

lemma cands_feasible (S : Seller3) (R : ℝ) (j : Fin 5) : Feasible R (cands S R j) := by
  fin_cases j <;> simp [cands, Feasible]

/-- Reduction of an offer `p ≥ R` to a candidate with the same acceptance set. -/
lemma exists_cand_offer (S : Seller3) {R p : ℝ} (hp : R ≤ p) :
    ∃ j : Fin 5, ∃ q, cands S R j = some q ∧ q ≤ p ∧ ∀ i, (S.c i ≤ q ↔ S.c i ≤ p) := by
  classical
  let m : Fin 3 → ℝ := fun i => if S.c i ≤ p then S.c i else R
  have hmp : ∀ i, m i ≤ p := by
    intro i; simp only [m]; split
    · assumption
    · exact hp
  let x := max (m 0) (max (m 1) (m 2))
  have hmx : ∀ i, m i ≤ x := by
    intro i
    fin_cases i
    · exact le_max_left _ _
    · exact (le_max_left _ _).trans (le_max_right _ _)
    · exact (le_max_right _ _).trans (le_max_right _ _)
  have hqp : max R x ≤ p := max_le hp (max_le (hmp 0) (max_le (hmp 1) (hmp 2)))
  have hiff : ∀ i, (S.c i ≤ max R x ↔ S.c i ≤ p) := by
    intro i
    constructor
    · intro h; exact h.trans hqp
    · intro hi
      have h1 : m i = S.c i := by simp only [m, if_pos hi]
      exact (h1 ▸ hmx i).trans (le_max_right _ _)
  -- `max R x` is one of the candidates
  have hmem : ∀ i : Fin 3, ∃ j : Fin 5, cands S R j = some (max R (m i)) := by
    intro i
    by_cases hi : S.c i ≤ p
    · have : m i = S.c i := by simp only [m, if_pos hi]
      rw [this]
      fin_cases i
      · exact ⟨2, rfl⟩
      · exact ⟨3, rfl⟩
      · exact ⟨4, rfl⟩
    · have : m i = R := by simp only [m, if_neg hi]
      rw [this]; exact ⟨1, rfl⟩
  have hx : ∃ i : Fin 3, x = m i := by
    rcases max_choice (m 1) (m 2) with h1 | h1 <;>
      rcases max_choice (m 0) (max (m 1) (m 2)) with h0 | h0
    · exact ⟨0, h0⟩
    · exact ⟨1, h0.trans h1⟩
    · exact ⟨0, h0⟩
    · exact ⟨2, h0.trans h1⟩
  obtain ⟨i, hi⟩ := hx
  obtain ⟨j, hj⟩ := hmem i
  exact ⟨j, max R x, by rw [hj, hi], hqp, hiff⟩

lemma acc_congr (S : Seller3) {p q : ℝ} (h : ∀ i, (S.c i ≤ q ↔ S.c i ≤ p)) :
    S.acc q = S.acc p := by
  unfold Seller3.acc; apply S.E_congr; intro i; simp only [h i]

lemma welfare_congr (S : Seller3) (v : ℝ) {p q : ℝ} (h : ∀ i, (S.c i ≤ q ↔ S.c i ≤ p)) :
    S.welfare v (some q) = S.welfare v (some p) := by
  simp only [Seller3.welfare_some_eq, h]

/-- Every feasible action is weakly dominated by a candidate with the same welfare. -/
lemma exists_cand_dom (S : Seller3) {R v : ℝ} {a : Option ℝ} (ha : Feasible R a) :
    ∃ j : Fin 5, S.profit v a ≤ S.profit v (cands S R j) ∧
      S.welfare v (cands S R j) = S.welfare v a := by
  cases a with
  | none => exact ⟨0, le_rfl, rfl⟩
  | some p =>
    obtain ⟨j, q, hj, hqp, hiff⟩ := exists_cand_offer S (p := p) ha
    refine ⟨j, ?_, ?_⟩
    · rw [hj]; simp only [Seller3.profit, acc_congr S hiff]
      exact mul_le_mul_of_nonneg_right (by linarith) (S.acc_nonneg p)
    · rw [hj, welfare_congr S v hiff]

/-- A feasible action is a best response iff no candidate earns strictly more. -/
lemma bestResponse_iff_cands (S : Seller3) {R v : ℝ} {a : Option ℝ} :
    BestResponse S R v a ↔ Feasible R a ∧ ∀ j, S.profit v (cands S R j) ≤ S.profit v a := by
  constructor
  · rintro ⟨ha, h⟩; exact ⟨ha, fun j => h _ (cands_feasible S R j)⟩
  · rintro ⟨ha, h⟩
    refine ⟨ha, fun a' ha' => ?_⟩
    obtain ⟨j, hj, -⟩ := exists_cand_dom S (v := v) ha'
    exact hj.trans (h j)

/-- Every best response has a candidate best response with the same welfare. -/
lemma exists_cand_same (S : Seller3) {R v : ℝ} {a : Option ℝ} (ha : BestResponse S R v a) :
    ∃ j : Fin 5, BestResponse S R v (cands S R j) ∧
      S.welfare v (cands S R j) = S.welfare v a := by
  obtain ⟨j, hj, hw⟩ := exists_cand_dom S (v := v) ha.1
  refine ⟨j, ⟨cands_feasible S R j, fun a' ha' => (ha.2 a' ha').trans hj⟩, hw⟩

/-- Candidate `i` is a best response. -/
def BRc (S : Seller3) (R v : ℝ) (i : Fin 5) : Prop :=
  ∀ j, S.profit v (cands S R j) ≤ S.profit v (cands S R i)

lemma brc_iff (S : Seller3) (R v : ℝ) (i : Fin 5) :
    BRc S R v i ↔ BestResponse S R v (cands S R i) := by
  rw [bestResponse_iff_cands]; exact ⟨fun h => ⟨cands_feasible S R i, h⟩, fun h => h.2⟩

/-- Candidate `i` is a best response with the least welfare among candidate best responses. -/
def AdvGood (S : Seller3) (R v : ℝ) (i : Fin 5) : Prop :=
  BRc S R v i ∧ ∀ j, BRc S R v j → S.welfare v (cands S R i) ≤ S.welfare v (cands S R j)

lemma exists_advGood (S : Seller3) (R v : ℝ) : ∃ i, AdvGood S R v i := by
  classical
  obtain ⟨a, ha⟩ := exists_best_response S R v
  obtain ⟨j0, hj0, -⟩ := exists_cand_same S ha
  have hne : (univ.filter (BRc S R v)).Nonempty := ⟨j0, by simp [(brc_iff S R v j0).mpr hj0]⟩
  obtain ⟨i, hi, hmin⟩ := (univ.filter (BRc S R v)).exists_min_image
    (fun j => S.welfare v (cands S R j)) hne
  refine ⟨i, (mem_filter.mp hi).2, fun j hj => hmin j (by simp [hj])⟩

lemma measurableSet_brc (S : Seller3) (R : ℝ) (i : Fin 5) :
    MeasurableSet {v | BRc S R v i} := by
  simp only [BRc, measurableSet_setOf]
  exact Measurable.forall fun j =>
    measurableSet_setOf.mp (measurableSet_le (S.measurable_profit _) (S.measurable_profit _))

lemma measurableSet_advGood (S : Seller3) (R : ℝ) (i : Fin 5) :
    MeasurableSet {v | AdvGood S R v i} := by
  simp only [AdvGood, measurableSet_setOf]
  refine (measurableSet_setOf.mp (measurableSet_brc S R i)).and
    (Measurable.forall fun j => (measurableSet_setOf.mp (measurableSet_brc S R j)).imp
      (measurableSet_setOf.mp (measurableSet_le (S.measurable_welfare _) (S.measurable_welfare _))))

open Classical in
/-- The adverse choice: the first candidate, in the fixed order `0,…,4`, that is a
welfare-minimizing best response. -/
def advIdx (S : Seller3) (R v : ℝ) : Fin 5 :=
  if AdvGood S R v 0 then 0 else if AdvGood S R v 1 then 1 else if AdvGood S R v 2 then 2
  else if AdvGood S R v 3 then 3 else 4

lemma advGood_advIdx (S : Seller3) (R v : ℝ) : AdvGood S R v (advIdx S R v) := by
  classical
  obtain ⟨i, hi⟩ := exists_advGood S R v
  unfold advIdx
  split_ifs with h0 h1 h2 h3
  · exact h0
  · exact h1
  · exact h2
  · exact h3
  · fin_cases i
    · exact absurd hi h0
    · exact absurd hi h1
    · exact absurd hi h2
    · exact absurd hi h3
    · exact hi

/-- The selection is measurable (`Fin 5` carries the discrete σ-algebra). -/
theorem measurable_advIdx (S : Seller3) (R : ℝ) : Measurable (advIdx S R) := by
  classical
  unfold advIdx
  refine Measurable.ite (measurableSet_advGood S R 0) measurable_const ?_
  refine Measurable.ite (measurableSet_advGood S R 1) measurable_const ?_
  refine Measurable.ite (measurableSet_advGood S R 2) measurable_const ?_
  exact Measurable.ite (measurableSet_advGood S R 3) measurable_const measurable_const

/-- The adverse selection. -/
def advSel (S : Seller3) (R : ℝ) (v : ℝ) : Option ℝ := cands S R (advIdx S R v)

/-- Welfare under adverse ties. -/
def advWel (S : Seller3) (R v : ℝ) : ℝ := S.welfare v (advSel S R v)

theorem advSel_best (S : Seller3) (R v : ℝ) : BestResponse S R v (advSel S R v) :=
  (brc_iff S R v _).mp (advGood_advIdx S R v).1

/-- `advWel` is the smallest welfare among **all** best responses. -/
theorem advWel_le (S : Seller3) {R v : ℝ} {a : Option ℝ} (ha : BestResponse S R v a) :
    advWel S R v ≤ S.welfare v a := by
  obtain ⟨j, hj, hw⟩ := exists_cand_same S ha
  rw [← hw]
  exact (advGood_advIdx S R v).2 j ((brc_iff S R v j).mpr hj)

theorem measurable_advWel (S : Seller3) (R : ℝ) : Measurable (advWel S R) := by
  have h : advWel S R = fun v => ∑ i : Fin 5,
      (if advIdx S R v = i then S.welfare v (cands S R i) else 0) := by
    funext v; simp [advWel, advSel]
  rw [h]
  refine Finset.measurable_sum _ fun i _ => Measurable.ite ?_ (S.measurable_welfare _)
    measurable_const
  exact measurable_advIdx S R (measurableSet_singleton i)

/-- **The two definitions of expected welfare under adverse ties agree.** The infimum over
best-response selections of the (lower) integral `Wel` equals the Lebesgue integral of the
measurable adverse welfare `advWel`, and is attained by the measurable selection `advSel`. -/
theorem iInf_Wel_eq (S : Seller3) (μ : Measure ℝ) (R : ℝ) :
    ⨅ (σ : ℝ → Option ℝ) (_ : ∀ v, BestResponse S R v (σ v)), Wel S μ σ =
      ∫⁻ v, ENNReal.ofReal (advWel S R v) ∂μ := by
  apply le_antisymm
  · exact iInf₂_le (advSel S R) (advSel_best S R)
  · refine le_iInf₂ fun σ hσ => lintegral_mono fun v => ?_
    exact ENNReal.ofReal_le_ofReal (advWel_le S (hσ v))

theorem iInf_ratio_eq (S : Seller3) (μ : Measure ℝ) (R : ℝ) :
    ⨅ (σ : ℝ → Option ℝ) (_ : ∀ v, BestResponse S R v (σ v)), Wel S μ σ / Wfb S μ =
      (∫⁻ v, ENNReal.ofReal (advWel S R v) ∂μ) / Wfb S μ := by
  apply le_antisymm
  · exact iInf₂_le (advSel S R) (advSel_best S R)
  · refine le_iInf₂ fun σ hσ => ENNReal.div_le_div_right ?_ _
    exact lintegral_mono fun v => ENNReal.ofReal_le_ofReal (advWel_le S (hσ v))

/-- `guarantee3` with the paper's adverse-tie expected welfare: best deterministic reserve's
`E[welfare under adverse ties] / E[first-best welfare]`, worst case over instances. -/
theorem guarantee3_eq_adverse :
    guarantee3 = ⨅ (S : Seller3) (μ : Measure ℝ) (_ : IsBuyer μ) (_ : 0 < Wfb S μ),
      ⨆ (R : ℝ) (_ : 0 ≤ R), (∫⁻ v, ENNReal.ofReal (advWel S R v) ∂μ) / Wfb S μ := by
  unfold guarantee3
  simp only [iInf_ratio_eq]

end Bellam3
