import BellamReserve

/-!
# The trade model of Bellam §2 with a seller of at most `k` cost points

The same model as `BellamModel.lean` (which fixes `k = 3`), for an arbitrary number `k`
of cost points. A buyer with value `v` and a seller with cost `C` are independent. The
designer posts a reserve `R ≥ 0`. The buyer either opts out or offers `p ≥ R`; the seller
accepts iff `C ≤ p`. The buyer maximizes `(v - p) * P(C ≤ p)` (opting out gives `0`), and
ties are resolved against welfare by taking the infimum over all best-response
selections. Welfare is the value of the final owner.
-/

noncomputable section
namespace BellamK

open Finset MeasureTheory Set
open scoped ENNReal

/-- A seller whose cost takes at most `k` values: cost `c i ≥ 0` with probability `f i`.
Repeated values and zero probabilities are allowed. -/
structure Seller (k : ℕ) where
  c : Fin k → ℝ
  f : Fin k → ℝ
  c_nonneg : ∀ i, 0 ≤ c i
  f_nonneg : ∀ i, 0 ≤ f i
  f_sum : ∑ i, f i = 1

namespace Seller
variable {k : ℕ} (S : Seller k)

def E (φ : ℝ → ℝ) : ℝ := ∑ i, S.f i * φ (S.c i)
def acc (p : ℝ) : ℝ := S.E (fun x => if x ≤ p then 1 else 0)
def meanCost : ℝ := S.E id
def firstBest (v : ℝ) : ℝ := S.E (fun x => max v x)

def profit (v : ℝ) : Option ℝ → ℝ
  | none => 0
  | some p => (v - p) * S.acc p

def welfare (v : ℝ) : Option ℝ → ℝ
  | none => S.meanCost
  | some p => S.E (fun x => if x ≤ p then v else x)

lemma E_congr {φ ψ : ℝ → ℝ} (h : ∀ i, φ (S.c i) = ψ (S.c i)) : S.E φ = S.E ψ := by
  unfold E; exact Finset.sum_congr rfl (fun i _ => by rw [h i])

lemma E_mono {φ ψ : ℝ → ℝ} (h : ∀ i, φ (S.c i) ≤ ψ (S.c i)) : S.E φ ≤ S.E ψ := by
  unfold E
  exact Finset.sum_le_sum (fun i _ => mul_le_mul_of_nonneg_left (h i) (S.f_nonneg i))

lemma E_nonneg {φ : ℝ → ℝ} (h : ∀ i, 0 ≤ φ (S.c i)) : 0 ≤ S.E φ := by
  unfold E; exact Finset.sum_nonneg (fun i _ => mul_nonneg (S.f_nonneg i) (h i))

lemma acc_nonneg (p : ℝ) : 0 ≤ S.acc p :=
  S.E_nonneg (fun _ => by split <;> norm_num)

lemma firstBest_nonneg {v : ℝ} (hv : 0 ≤ v) : 0 ≤ S.firstBest v :=
  S.E_nonneg (fun _ => le_max_of_le_left hv)

lemma welfare_nonneg {v : ℝ} (hv : 0 ≤ v) (a : Option ℝ) : 0 ≤ S.welfare v a := by
  cases a with
  | none => exact S.E_nonneg (fun i => S.c_nonneg i)
  | some p =>
    exact S.E_nonneg (φ := fun x => if x ≤ p then v else x)
      (fun i => by dsimp only; split; exacts [hv, S.c_nonneg i])

lemma welfare_le_firstBest (v : ℝ) (a : Option ℝ) : S.welfare v a ≤ S.firstBest v := by
  unfold firstBest
  cases a with
  | none => exact S.E_mono (fun i => le_max_right _ _)
  | some p =>
    simp only [welfare]
    exact S.E_mono (fun i => by
      show (if S.c i ≤ p then v else S.c i) ≤ max v (S.c i)
      split
      · exact le_max_left _ _
      · exact le_max_right _ _)

end Seller

/-- Actions allowed by a reserve `R`: opt out, or offer at least `R`. -/
def Feasible (R : ℝ) : Option ℝ → Prop
  | none => True
  | some p => R ≤ p

/-- `a` is a best response of buyer type `v` under reserve `R` (all maximizers count). -/
def BestResponse {k : ℕ} (S : Seller k) (R v : ℝ) (a : Option ℝ) : Prop :=
  Feasible R a ∧ ∀ a', Feasible R a' → S.profit v a' ≤ S.profit v a

/-- Opting out is a best response when the value is at most the reserve. -/
lemma none_best {k : ℕ} (S : Seller k) {R v : ℝ} (hvR : v ≤ R) : BestResponse S R v none := by
  refine ⟨trivial, fun a' ha' => ?_⟩
  cases a' with
  | none => exact le_rfl
  | some p =>
    have hp : R ≤ p := ha'
    simp only [Seller.profit]
    nlinarith [S.acc_nonneg p]

/-- Every buyer type has a best response under every reserve. -/
theorem exists_best_response {k : ℕ} (S : Seller k) (R v : ℝ) : ∃ a, BestResponse S R v a := by
  classical
  let X : Finset ℝ := insert R (univ.image S.c)
  let cand' : Finset (Option ℝ) := insert none (X.image (fun x => some (max R x)))
  obtain ⟨b, hb, hbmax⟩ := cand'.exists_max_image (S.profit v) ⟨none, mem_insert_self _ _⟩
  refine ⟨b, ?_, ?_⟩
  · rcases mem_insert.mp hb with rfl | h
    · trivial
    · obtain ⟨x, -, rfl⟩ := mem_image.mp h
      exact le_max_left _ _
  · intro a' ha'
    cases a' with
    | none => exact hbmax none (mem_insert_self _ _)
    | some p =>
      have hp : R ≤ p := ha'
      let Y : Finset ℝ := insert R ((univ.filter (fun i => S.c i ≤ p)).image S.c)
      have hYne : Y.Nonempty := ⟨R, mem_insert_self _ _⟩
      set q := Y.max' hYne with hq
      have hqY : q ∈ Y := Y.max'_mem hYne
      have hqp : q ≤ p := by
        rcases mem_insert.mp hqY with h | h
        · rw [h]; exact hp
        · obtain ⟨i, hi, e⟩ := mem_image.mp h
          rw [← e]; exact (mem_filter.mp hi).2
      have hRq : R ≤ q := Y.le_max' R (mem_insert_self _ _)
      have hqX : q ∈ X := by
        rcases mem_insert.mp hqY with h | h
        · rw [h]; exact mem_insert_self _ _
        · obtain ⟨i, -, e⟩ := mem_image.mp h
          rw [← e]; exact mem_insert_of_mem (mem_image_of_mem _ (mem_univ i))
      have hacc : S.acc q = S.acc p := by
        unfold Seller.acc
        apply S.E_congr
        intro i
        by_cases hi : S.c i ≤ p
        · have : S.c i ≤ q := Y.le_max' _ (mem_insert_of_mem
            (mem_image_of_mem _ (mem_filter.mpr ⟨mem_univ i, hi⟩)))
          simp [hi, this]
        · have : ¬ S.c i ≤ q := fun h => hi (h.trans hqp)
          simp [hi, this]
      have hle : S.profit v (some p) ≤ S.profit v (some q) := by
        simp only [Seller.profit, hacc]
        exact mul_le_mul_of_nonneg_right (by linarith) (S.acc_nonneg p)
      have hmq : max R q = q := max_eq_right hRq
      have := hbmax (some (max R q)) (mem_insert_of_mem (mem_image_of_mem _ hqX))
      rw [hmq] at this
      exact hle.trans this

/-- Expected welfare when the buyer of value `v` plays `σ v`. -/
def Wel {k : ℕ} (S : Seller k) (μ : Measure ℝ) (σ : ℝ → Option ℝ) : ℝ≥0∞ :=
  ∫⁻ v, ENNReal.ofReal (S.welfare v (σ v)) ∂μ

/-- Expected first-best welfare `E max(V, C)`. -/
def Wfb {k : ℕ} (S : Seller k) (μ : Measure ℝ) : ℝ≥0∞ :=
  ∫⁻ v, ENNReal.ofReal (S.firstBest v) ∂μ

/-- The welfare guarantee of the best deterministic reserve over all sellers with at most
`k` cost points and all admissible buyers (`Bellam3.IsBuyer`: a probability law on
`[0, ∞)` with finite mean), with ties broken against welfare. -/
def guarantee (k : ℕ) : ℝ≥0∞ :=
  ⨅ (S : Seller k) (μ : Measure ℝ) (_ : Bellam3.IsBuyer μ) (_ : 0 < Wfb S μ),
    ⨆ (R : ℝ) (_ : 0 ≤ R), ⨅ (σ : ℝ → Option ℝ) (_ : ∀ v, BestResponse S R v (σ v)),
      Wel S μ σ / Wfb S μ

end BellamK
