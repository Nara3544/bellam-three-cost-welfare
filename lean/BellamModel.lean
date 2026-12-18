import BellamThree
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Data.Fin.VecNotation
import Mathlib.Tactic.FinCases

/-!
# The trade model of Bellam §2, with a seller of at most three cost points

Bellam, arXiv:2612.03036v2, §2. A buyer with value `v` and a seller with cost `C` are
independent. The designer posts a reserve `R ≥ 0`. The buyer either opts out or offers a
price `p ≥ R`; the seller accepts iff `C ≤ p` (acceptance at equality). The buyer
maximizes `(v - p) * P(C ≤ p)`; opting out gives profit `0`. Welfare is the value of the
final owner: `v` after a trade, `C` otherwise.

This file holds the seller side and the pointwise (per buyer type, per reserve) analysis.
Everything is exact real arithmetic.
-/

noncomputable section
namespace Bellam3

open Finset

/-- A seller whose cost takes at most three values: cost `c i ≥ 0` with probability `f i`.
Repeated values and zero probabilities are allowed, so this covers one, two or three points. -/
structure Seller3 where
  c : Fin 3 → ℝ
  f : Fin 3 → ℝ
  c_nonneg : ∀ i, 0 ≤ c i
  f_nonneg : ∀ i, 0 ≤ f i
  f_sum : ∑ i, f i = 1

namespace Seller3
variable (S : Seller3)

/-- Expectation of `φ C` for the seller's cost `C`. -/
def E (φ : ℝ → ℝ) : ℝ := ∑ i, S.f i * φ (S.c i)

/-- Probability that an offer `p` is accepted. -/
def acc (p : ℝ) : ℝ := S.E (fun x => if x ≤ p then 1 else 0)
def meanCost : ℝ := S.E id
/-- First-best welfare against buyer value `v`: `E max(v, C)`. -/
def firstBest (v : ℝ) : ℝ := S.E (fun x => max v x)

/-- Buyer's expected profit; `none` is opting out. -/
def profit (v : ℝ) : Option ℝ → ℝ
  | none => 0
  | some p => (v - p) * S.acc p

/-- Expected welfare (value of the final owner) for buyer value `v` and buyer action. -/
def welfare (v : ℝ) : Option ℝ → ℝ
  | none => S.meanCost
  | some p => S.E (fun x => if x ≤ p then v else x)

end Seller3

/-- Actions allowed by a reserve `R`: opt out, or offer at least `R`. -/
def Feasible (R : ℝ) : Option ℝ → Prop
  | none => True
  | some p => R ≤ p

/-- `a` is a best response of buyer type `v` under reserve `R`. All maximizers count, so a
statement "for every best response" resolves ties against welfare. -/
def BestResponse (S : Seller3) (R v : ℝ) (a : Option ℝ) : Prop :=
  Feasible R a ∧ ∀ a', Feasible R a' → S.profit v a' ≤ S.profit v a

namespace Seller3
variable (S : Seller3)

lemma E_congr {φ ψ : ℝ → ℝ} (h : ∀ i, φ (S.c i) = ψ (S.c i)) : S.E φ = S.E ψ := by
  unfold E; exact Finset.sum_congr rfl (fun i _ => by rw [h i])

lemma E_mono {φ ψ : ℝ → ℝ} (h : ∀ i, φ (S.c i) ≤ ψ (S.c i)) : S.E φ ≤ S.E ψ := by
  unfold E
  exact Finset.sum_le_sum (fun i _ => mul_le_mul_of_nonneg_left (h i) (S.f_nonneg i))

lemma E_affine (a b : ℝ) (φ : ℝ → ℝ) : S.E (fun x => a + b * φ x) = a + b * S.E φ := by
  unfold E
  simp only [mul_add, Finset.sum_add_distrib, ← Finset.sum_mul, S.f_sum, one_mul]
  rw [Finset.mul_sum]
  congr 1
  exact Finset.sum_congr rfl (fun i _ => by ring)

lemma E_const (a : ℝ) : S.E (fun _ => a) = a := by
  have := S.E_affine a 0 id
  simpa using this

lemma E_nonneg {φ : ℝ → ℝ} (h : ∀ i, 0 ≤ φ (S.c i)) : 0 ≤ S.E φ := by
  have := S.E_mono (φ := fun _ => 0) (ψ := φ) h
  rwa [E_const] at this

lemma acc_nonneg (p : ℝ) : 0 ≤ S.acc p :=
  S.E_nonneg (fun i => by split <;> norm_num)

lemma firstBest_nonneg {v : ℝ} (hv : 0 ≤ v) : 0 ≤ S.firstBest v :=
  S.E_nonneg (fun i => le_max_of_le_left hv)

lemma welfare_nonneg {v : ℝ} (hv : 0 ≤ v) (a : Option ℝ) : 0 ≤ S.welfare v a := by
  cases a with
  | none => exact S.E_nonneg (fun i => S.c_nonneg i)
  | some p =>
    exact S.E_nonneg (φ := fun x => if x ≤ p then v else x)
      (fun i => by dsimp only; split; exacts [hv, S.c_nonneg i])

lemma firstBest_le {v : ℝ} (hv : 0 ≤ v) : S.firstBest v ≤ v + S.meanCost := by
  unfold firstBest meanCost
  have := S.E_affine v 1 id
  simp only [one_mul, id] at this
  rw [← this]
  exact S.E_mono (fun i => max_le (by linarith [S.c_nonneg i]) (by simp; linarith))

end Seller3

/-! ## Existence of a best response -/

theorem exists_best_response (S : Seller3) (R v : ℝ) : ∃ a, BestResponse S R v a := by
  classical
  let X : Finset ℝ := {R, S.c 0, S.c 1, S.c 2}
  let cand : Finset (Option ℝ) := insert none (X.image (fun x => some (max R x)))
  obtain ⟨a, ha, hmax⟩ := cand.exists_max_image (S.profit v) ⟨none, mem_insert_self _ _⟩
  refine ⟨a, ?_, ?_⟩
  · rcases mem_insert.mp ha with rfl | h
    · trivial
    · obtain ⟨x, -, rfl⟩ := mem_image.mp h
      exact le_max_left _ _
  · intro a' ha'
    cases a' with
    | none => exact hmax none (mem_insert_self _ _)
    | some p =>
      have hp : R ≤ p := ha'
      let m : Fin 3 → ℝ := fun i => if S.c i ≤ p then S.c i else R
      have hmX : ∀ i, m i ∈ X := by
        intro i
        fin_cases i <;> simp only [m, X] <;> split <;> simp
      have hmp : ∀ i, m i ≤ p := by
        intro i; simp only [m]; split
        · assumption
        · exact hp
      let x := max (m 0) (max (m 1) (m 2))
      have hxX : x ∈ X := by
        rcases max_choice (m 1) (m 2) with h1 | h1 <;>
          rcases max_choice (m 0) (max (m 1) (m 2)) with h0 | h0 <;>
          simp only [x, h0, h1, hmX]
      have hmx : ∀ i, m i ≤ x := by
        intro i
        fin_cases i
        · exact le_max_left _ _
        · exact (le_max_left _ _).trans (le_max_right _ _)
        · exact (le_max_right _ _).trans (le_max_right _ _)
      set q := max R x with hq
      have hqp : q ≤ p := max_le hp (max_le (hmp 0) (max_le (hmp 1) (hmp 2)))
      have hacc : S.acc q = S.acc p := by
        unfold Seller3.acc
        apply S.E_congr
        intro i
        by_cases hi : S.c i ≤ p
        · have : S.c i ≤ q := by
            have h1 : m i = S.c i := by simp only [m, if_pos hi]
            exact (h1 ▸ hmx i).trans (le_max_right _ _)
          simp [hi, this]
        · have : ¬ S.c i ≤ q := fun h => hi (h.trans hqp)
          simp [hi, this]
      have hle : S.profit v (some p) ≤ S.profit v (some q) := by
        simp only [Seller3.profit, hacc]
        exact mul_le_mul_of_nonneg_right (by linarith) (S.acc_nonneg p)
      exact hle.trans (hmax _ (mem_insert_of_mem (mem_image_of_mem _ hxX)))

/-! ## Sellers with the same cost distribution, and affine images -/

/-- Two sellers whose cost distributions agree. -/
def SameDist (S T : Seller3) : Prop := ∀ φ : ℝ → ℝ, S.E φ = T.E φ

namespace SameDist
variable {S T : Seller3} (h : SameDist S T)
include h
lemma acc (p : ℝ) : S.acc p = T.acc p := h _
lemma firstBest (v : ℝ) : S.firstBest v = T.firstBest v := h _
lemma profit (v : ℝ) (a : Option ℝ) : S.profit v a = T.profit v a := by
  cases a <;> simp [Seller3.profit, h.acc]
lemma welfare (v : ℝ) (a : Option ℝ) : S.welfare v a = T.welfare v a := by
  cases a with
  | none => exact h id
  | some p => exact h (fun x => if x ≤ p then v else x)
lemma bestResponse {R v : ℝ} {a : Option ℝ} : BestResponse S R v a ↔ BestResponse T R v a := by
  simp only [BestResponse, h.profit]
lemma symm : SameDist T S := fun φ => (h φ).symm
end SameDist

/-- Costs `k + s * c i`, same probabilities. -/
def affine (k s : ℝ) (hk : 0 ≤ k) (hs : 0 < s) (S : Seller3) : Seller3 where
  c i := k + s * S.c i
  f := S.f
  c_nonneg i := by have := S.c_nonneg i; positivity
  f_nonneg := S.f_nonneg
  f_sum := S.f_sum

lemma affine_iff {k s x p : ℝ} (hs : 0 < s) : k + s * x ≤ p ↔ x ≤ (p - k) / s := by
  rw [le_div_iff₀ hs]; constructor <;> intro h <;> linarith

section affine
variable {k s : ℝ} (hk : 0 ≤ k) (hs : 0 < s) (S : Seller3)

lemma affine_E (φ : ℝ → ℝ) : (affine k s hk hs S).E φ = S.E (fun x => φ (k + s * x)) := rfl

lemma affine_acc (p : ℝ) : (affine k s hk hs S).acc p = S.acc ((p - k) / s) := by
  unfold Seller3.acc; rw [affine_E]
  apply S.E_congr; intro i
  simp only [affine_iff hs]

lemma affine_firstBest (u : ℝ) :
    (affine k s hk hs S).firstBest (k + s * u) = k + s * S.firstBest u := by
  unfold Seller3.firstBest; rw [affine_E, ← S.E_affine]
  apply S.E_congr; intro i
  rw [max_add_add_left, mul_max_of_nonneg _ _ hs.le]

lemma affine_profit (u : ℝ) (p : ℝ) :
    (affine k s hk hs S).profit (k + s * u) (some (k + s * p)) = s * S.profit u (some p) := by
  simp only [Seller3.profit, affine_acc]
  have : (k + s * p - k) / s = p := by field_simp; ring
  rw [this]; ring

lemma affine_welfare (u : ℝ) (a : Option ℝ) :
    (affine k s hk hs S).welfare (k + s * u) (a.map (fun p => k + s * p)) =
      k + s * S.welfare u a := by
  cases a with
  | none =>
    simp only [Option.map_none, Seller3.welfare, Seller3.meanCost, affine_E, ← S.E_affine]
    rfl
  | some p =>
    simp only [Option.map_some, Seller3.welfare, affine_E, ← S.E_affine]
    apply S.E_congr; intro i
    by_cases hi : S.c i ≤ p
    · have : k + s * S.c i ≤ k + s * p := by nlinarith
      simp [hi, this]
    · have : ¬ k + s * S.c i ≤ k + s * p := fun h => hi (by nlinarith)
      simp [hi, this]

/-- A best response for the affine image gives one for the original seller. -/
lemma affine_bestResponse {R u : ℝ} {a : Option ℝ}
    (hb : BestResponse (affine k s hk hs S) (k + s * R) (k + s * u)
      (a.map (fun p => k + s * p))) : BestResponse S R u a := by
  obtain ⟨hf, hbest⟩ := hb
  refine ⟨?_, ?_⟩
  · cases a with
    | none => trivial
    | some p =>
      have : k + s * R ≤ k + s * p := hf
      show R ≤ p
      nlinarith
  · intro a' ha'
    have hf' : Feasible (k + s * R) (a'.map (fun p => k + s * p)) := by
      cases a' with
      | none => trivial
      | some p' =>
        have : R ≤ p' := ha'
        show k + s * R ≤ k + s * p'
        nlinarith
    have h := hbest _ hf'
    have hp : ∀ b : Option ℝ, (affine k s hk hs S).profit (k + s * u)
        (b.map (fun p => k + s * p)) = s * S.profit u b := by
      intro b; cases b with
      | none => simp [Seller3.profit]
      | some p => exact affine_profit hk hs S u p
    rw [hp, hp] at h
    exact le_of_mul_le_mul_left h hs

end affine

end Bellam3
