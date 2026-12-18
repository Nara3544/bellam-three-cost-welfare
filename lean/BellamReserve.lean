import BellamPointwise
import BellamDeps

/-!
# From pointwise loss bounds to a deterministic reserve

* `ResLaw F0`: a probability measure on reserves built from a monotone function
  `F0` with `F0 = 0` on `(-∞, 0]` and `F0 ≤ 1` (Stieltjes measure of the right
  limit of `F0` capped at `1` from `1` on).
* `Certificate S L`: a reserve law together with a measurable per-type loss
  bound whose average is at most `L` times first-best welfare.
* `cert_lower`: averaging over the reserve law yields one deterministic reserve
  `R ≥ 0` that guarantees `(1 - L)` of first-best welfare against every
  best-response selection of the buyer.
-/

open MeasureTheory Set Filter Topology Function
open scoped ENNReal

namespace Bellam3

/-! ## Reserve laws from distribution functions -/

/-- The candidate distribution function, capped at `1` from `1` on. -/
noncomputable def capF (F0 : ℝ → ℝ) (x : ℝ) : ℝ := if x < 1 then F0 x else 1

structure ResLaw (F0 : ℝ → ℝ) where
  ν : Measure ℝ
  prob : IsProbabilityMeasure ν
  P : ℝ → ℝ
  Q : ℝ → ℝ
  hIci : ∀ v, ν (Ici v) = ENNReal.ofReal (1 - P v)
  hIic : ∀ y, ν (Iic y) = ENNReal.ofReal (Q y)
  hP : ∀ x v, x < v → x < 1 → F0 x ≤ P v
  hQ : ∀ y z, y < z → z < 1 → Q y ≤ F0 z
  hP1 : ∀ v, P v ≤ 1
  hQ0 : ∀ y, 0 ≤ Q y
  hsupp : ν (Icc 0 1)ᶜ = 0

section reslaw
variable {F0 : ℝ → ℝ} (hmono : Monotone F0) (hzero : ∀ x ≤ 0, F0 x = 0) (hone : ∀ x, F0 x ≤ 1)
include hmono hone

lemma capF_mono : Monotone (capF F0) := by
  intro x y hxy
  unfold capF
  by_cases hy : y < 1
  · rw [if_pos (lt_of_le_of_lt hxy hy), if_pos hy]; exact hmono hxy
  · rw [if_neg hy]; split
    · exact hone x
    · exact le_rfl

include hzero

lemma capF_F_one {x : ℝ} (hx : 1 ≤ x) :
    (capF_mono hmono hone).stieltjesFunction x = 1 := by
  rw [Monotone.stieltjesFunction_eq]
  apply le_antisymm
  · have := (capF_mono hmono hone).rightLim_le (show x < x + 1 by linarith)
    unfold capF at this; rwa [if_neg (by linarith)] at this
  · have := (capF_mono hmono hone).le_rightLim (le_refl x)
    unfold capF at this; rwa [if_neg (by linarith)] at this

lemma capF_F_neg {x : ℝ} (hx : x < 0) :
    (capF_mono hmono hone).stieltjesFunction x = 0 := by
  rw [Monotone.stieltjesFunction_eq]
  apply le_antisymm
  · have := (capF_mono hmono hone).rightLim_le (show x < x / 2 by linarith)
    unfold capF at this; rwa [if_pos (by linarith), hzero _ (by linarith)] at this
  · have := (capF_mono hmono hone).le_rightLim (le_refl x)
    unfold capF at this; rwa [if_pos (by linarith), hzero _ hx.le] at this

/-- The reserve law attached to `F0`. -/
noncomputable def mkResLaw : ResLaw F0 := by
  let F := (capF_mono hmono hone).stieltjesFunction
  have F1 : ∀ x, 1 ≤ x → F x = 1 := fun x hx => capF_F_one hmono hzero hone hx
  have F0' : ∀ x, x < 0 → F x = 0 := fun x hx => capF_F_neg hmono hzero hone hx
  have hbot : Tendsto F atBot (𝓝 0) :=
    tendsto_const_nhds.congr' (Filter.eventually_atBot.2 ⟨-1, fun x hx => (F0' x (by linarith)).symm⟩)
  have htop : Tendsto F atTop (𝓝 1) :=
    tendsto_const_nhds.congr' (Filter.eventually_atTop.2 ⟨1, fun x hx => (F1 x hx).symm⟩)
  have Fle : ∀ x, F x ≤ 1 := fun x => (F.mono (le_max_left x 1)).trans_eq (F1 _ (le_max_right _ _))
  have Fge : ∀ x, 0 ≤ F x := fun x =>
    (F0' (min x (-1)) (by have := min_le_right x (-1); linarith)).symm.le.trans (F.mono (min_le_left _ _))
  have Fcap : ∀ x, capF F0 x ≤ F x := fun x => by
    show capF F0 x ≤ (capF_mono hmono hone).stieltjesFunction x
    rw [Monotone.stieltjesFunction_eq]; exact (capF_mono hmono hone).le_rightLim le_rfl
  have hl0 : leftLim F 0 = 0 := by
    apply leftLim_eq_of_tendsto (NeBot.ne inferInstance)
    exact tendsto_const_nhds.congr' (Filter.mem_of_superset (Ioo_mem_nhdsLT (show (-1:ℝ) < 0 by norm_num))
      (fun x hx => (F0' x hx.2).symm))
  exact
  { ν := F.measure
    prob := F.isProbabilityMeasure hbot htop
    P := leftLim F
    Q := F
    hIci := fun v => F.measure_Ici htop v
    hIic := fun y => by rw [F.measure_Iic hbot y, sub_zero]
    hP := fun x v hxv hx1 => by
      have h1 := Fcap x
      unfold capF at h1; rw [if_pos hx1] at h1
      exact h1.trans (F.mono.le_leftLim hxv)
    hQ := fun y z hyz hz1 => by
      show (capF_mono hmono hone).stieltjesFunction y ≤ F0 z
      rw [Monotone.stieltjesFunction_eq]
      have := (capF_mono hmono hone).rightLim_le hyz
      unfold capF at this; rwa [if_pos hz1] at this
    hP1 := fun v => (F.mono.leftLim_le le_rfl).trans (Fle v)
    hQ0 := Fge
    hsupp := by
      have hc : (Icc (0:ℝ) 1)ᶜ = Iio 0 ∪ Ioi 1 := by
        ext x; simp only [mem_compl_iff, mem_Icc, mem_union, mem_Iio, mem_Ioi, not_and_or, not_le]
      rw [hc]
      apply measure_union_null
      · rw [F.measure_Iio hbot 0, hl0]; simp
      · rw [F.measure_Ioi htop 1, F1 1 le_rfl]; simp }

end reslaw

/-! ## Integrals of the threshold indicators -/

lemma lint_ge (ν : Measure ℝ) (a v : ℝ) :
    ∫⁻ R, ENNReal.ofReal (if v ≤ R then a else 0) ∂ν = ENNReal.ofReal a * ν (Ici v) := by
  rw [← lintegral_indicator_const measurableSet_Ici]
  congr 1; funext R
  by_cases h : v ≤ R
  · rw [if_pos h, indicator_of_mem (show R ∈ Ici v from h)]
  · rw [if_neg h, indicator_of_notMem (show R ∉ Ici v from h), ENNReal.ofReal_zero]

lemma lint_le (ν : Measure ℝ) (a y : ℝ) :
    ∫⁻ R, ENNReal.ofReal (if R ≤ y then a else 0) ∂ν = ENNReal.ofReal a * ν (Iic y) := by
  rw [← lintegral_indicator_const measurableSet_Iic]
  congr 1; funext R
  by_cases h : R ≤ y
  · rw [if_pos h, indicator_of_mem (show R ∈ Iic y from h)]
  · rw [if_neg h, indicator_of_notMem (show R ∉ Iic y from h), ENNReal.ofReal_zero]

lemma meas_ge (a v : ℝ) : Measurable fun R : ℝ => ENNReal.ofReal (if v ≤ R then a else 0) :=
  ENNReal.measurable_ofReal.comp (Measurable.ite measurableSet_Ici measurable_const measurable_const)

lemma meas_le (a y : ℝ) : Measurable fun R : ℝ => ENNReal.ofReal (if R ≤ y then a else 0) :=
  ENNReal.measurable_ofReal.comp (Measurable.ite measurableSet_Iic measurable_const measurable_const)

/-! ## Certificates -/

/-- A randomized-reserve certificate that the seller `S` guarantees `1 - L`. -/
structure Certificate (S : Seller3) (L : ℝ) where
  ν : Measure ℝ
  prob : IsProbabilityMeasure ν
  K : Set ℝ
  hK : MeasurableSet K
  hνK : ν Kᶜ = 0
  hK0 : ∀ R ∈ K, 0 ≤ R
  lb : ℝ × ℝ → ℝ≥0∞
  hlb : Measurable lb
  loss : ∀ v, 0 ≤ v → ∀ R ∈ K, ∀ a, BestResponse S R v a →
    ENNReal.ofReal (S.firstBest v) ≤ ENNReal.ofReal (S.welfare v a) + lb (v, R)
  avg : ∀ v, 0 ≤ v → ∫⁻ R, lb (v, R) ∂ν ≤ ENNReal.ofReal (L * S.firstBest v)

/-! ## Buyers and welfare -/

/-- An admissible buyer value distribution: a probability law on `[0, ∞)` with
finite mean. No other restriction (atoms, unbounded support, … are allowed). -/
def IsBuyer (μ : Measure ℝ) : Prop :=
  IsProbabilityMeasure μ ∧ μ (Iio 0) = 0 ∧ ∫⁻ v, ENNReal.ofReal v ∂μ < ⊤

/-- Expected welfare (value of the final owner) when the buyer of value `v`
plays `σ v`. -/
noncomputable def Wel (S : Seller3) (μ : Measure ℝ) (σ : ℝ → Option ℝ) : ℝ≥0∞ :=
  ∫⁻ v, ENNReal.ofReal (S.welfare v (σ v)) ∂μ

/-- Expected first-best welfare `E max(V, C)`. -/
noncomputable def Wfb (S : Seller3) (μ : Measure ℝ) : ℝ≥0∞ :=
  ∫⁻ v, ENNReal.ofReal (S.firstBest v) ∂μ

lemma IsBuyer.ae_nonneg {μ : Measure ℝ} (hμ : IsBuyer μ) : ∀ᵐ v ∂μ, 0 ≤ v := by
  rw [ae_iff]
  have : {a : ℝ | ¬ 0 ≤ a} = Iio 0 := by ext; simp
  rw [this]; exact hμ.2.1

lemma Wfb_lt_top (S : Seller3) {μ : Measure ℝ} (hμ : IsBuyer μ) : Wfb S μ < ⊤ := by
  haveI := hμ.1
  calc Wfb S μ ≤ ∫⁻ v, (ENNReal.ofReal v + ENNReal.ofReal S.meanCost) ∂μ := by
        apply lintegral_mono_ae
        filter_upwards [hμ.ae_nonneg] with v hv
        exact (ENNReal.ofReal_le_ofReal (S.firstBest_le hv)).trans ENNReal.ofReal_add_le
    _ = ∫⁻ v, ENNReal.ofReal v ∂μ + ENNReal.ofReal S.meanCost := by
        rw [lintegral_add_right _ measurable_const, lintegral_const, measure_univ, mul_one]
    _ < ⊤ := ENNReal.add_lt_top.2 ⟨hμ.2.2, ENNReal.ofReal_lt_top⟩

/-- **Averaging lemma.** A certificate yields one deterministic reserve. -/
theorem cert_lower {S : Seller3} {L : ℝ} (C : Certificate S L) (hL0 : 0 ≤ L) (hL1 : L ≤ 1)
    {μ : Measure ℝ} (hμ : IsBuyer μ) :
    ∃ R, 0 ≤ R ∧ ∀ σ : ℝ → Option ℝ, (∀ v, BestResponse S R v (σ v)) →
      ENNReal.ofReal (1 - L) * Wfb S μ ≤ Wel S μ σ := by
  haveI := hμ.1
  haveI := C.prob
  set t := ENNReal.ofReal L * Wfb S μ with ht
  have htop : t ≠ ⊤ := ENNReal.mul_ne_top ENNReal.ofReal_ne_top (Wfb_lt_top S hμ).ne
  set D : ℝ → ℝ≥0∞ := fun R => ∫⁻ v, C.lb (v, R) ∂μ with hD
  have hDm : Measurable D := Measurable.lintegral_prod_left' C.hlb
  have hint : ∫⁻ R, D R ∂C.ν ≤ t := by
    show ∫⁻ R, ∫⁻ v, C.lb (v, R) ∂μ ∂C.ν ≤ t
    rw [← lintegral_lintegral_swap (f := fun v R => C.lb (v, R)) C.hlb.aemeasurable]
    calc ∫⁻ v, ∫⁻ R, C.lb (v, R) ∂C.ν ∂μ ≤ ∫⁻ v, ENNReal.ofReal L * ENNReal.ofReal (S.firstBest v) ∂μ := by
          apply lintegral_mono_ae
          filter_upwards [hμ.ae_nonneg] with v hv
          rw [← ENNReal.ofReal_mul hL0]; exact C.avg v hv
      _ = t := by rw [lintegral_const_mul' _ _ ENNReal.ofReal_ne_top]; rfl
  have hex : ∃ R ∈ C.K, D R ≤ t := by
    by_contra hcon
    push_neg at hcon
    have hae : ∀ᵐ R ∂C.ν, t < D R := by
      have hK : ∀ᵐ R ∂C.ν, R ∈ C.K := by
        rw [ae_iff]; exact C.hνK
      filter_upwards [hK] with R hR using hcon R hR
    have := lintegral_strict_mono (f := fun _ => t) (IsProbabilityMeasure.ne_zero C.ν)
      hDm.aemeasurable (by rw [lintegral_const, measure_univ, mul_one]; exact htop) hae
    rw [lintegral_const, measure_univ, mul_one] at this
    exact absurd (this.trans_le hint) (lt_irrefl _)
  obtain ⟨R, hRK, hDR⟩ := hex
  refine ⟨R, C.hK0 R hRK, fun σ hσ => ?_⟩
  have hW : Wfb S μ ≤ Wel S μ σ + t := by
    calc Wfb S μ ≤ ∫⁻ v, (ENNReal.ofReal (S.welfare v (σ v)) + C.lb (v, R)) ∂μ := by
          apply lintegral_mono_ae
          filter_upwards [hμ.ae_nonneg] with v hv
          exact C.loss v hv R hRK (σ v) (hσ v)
      _ = Wel S μ σ + D R := by
          rw [lintegral_add_right _ (g := fun v => C.lb (v, R)) (C.hlb.comp measurable_prodMk_right)]; rfl
      _ ≤ Wel S μ σ + t := add_le_add_left hDR _
  rw [ENNReal.ofReal_sub 1 hL0, ENNReal.ofReal_one,
    ENNReal.sub_mul (fun _ _ => (Wfb_lt_top S hμ).ne), one_mul]
  exact tsub_le_iff_right.2 hW

end Bellam3
