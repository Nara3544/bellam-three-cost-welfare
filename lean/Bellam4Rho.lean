import Bellam4Family

/-!
# The four-cost counterexample against Bellam's `ρ₄`, in one theorem

Bellam's conjectured four-cost value `ρ₄` (Appendix B of arXiv:2612.03036v2, as restated in
`ALL-K.md` §1) is the infimum, over the Appendix B family with `0 < w < c < d < 1 < H`, of
the best deterministic reserve's welfare ratio, adverse ties, when the buyer masses on
`w, c, d, H` are the ones that equalize the reserve regimes. For `k = 4` the equalizing
masses of `ALL-K.md` (1), in coordinates with `H = 1`, are

* `b_H = 1`,
* `b_d = x g / D`,
* `b_c = x b / C`,
* `b_w = x a (1 + b · b_d) / A`,

where `A = w/H`, `C = A + a x`, `D = C + b x` (`WW`, `CC`, `DD`). Masses are invariant under
the rescaling of values, so they are used as unnormalized weights of the original family.

`rho4` is that infimum. `counterexample_below_rho4` compares it, exactly, with the
counterexample of `Bellam4Witness`:
`guarantee 4 ≤ ρw < 419/500 ≤ rho4`.

The proof is light: the only input is `famValue_ge` (already built from the Bernstein
certificate). The equalizing weights are one admissible choice of weights, and
`famValue` is the infimum over all choices (`famValue_le_rhoOf`). The theorem does not use
the equalizing property itself, so it holds for any weight rule
(`counterexample_below_any_rule`). What is **not** formalized is the paper's closed form
`B/(B+L)` for the equalized ratio (that the equalized loss is the minimum over reserves);
`rho4` is stated directly as the best-reserve ratio.
-/

noncomputable section
namespace BellamK.Fam

open MeasureTheory Finset
open scoped ENNReal
open BellamK.P4

/-- Best deterministic reserve's welfare ratio, adverse ties, for parameter `P` and buyer
weights `π` on `w, c, d, H`. -/
def famRatio (P : Par) (π : Fin 4 → ℝ) : ℝ≥0∞ :=
  ⨆ (R : ℝ) (_ : 0 ≤ R), ⨅ (σ : ℝ → Option ℝ) (_ : ∀ v, BestResponse P.seller R v (σ v)),
    Wel P.seller (P.buyer π) σ / Wfb P.seller (P.buyer π)

/-- The family's worst case for a given weight rule, over `0 < w` as in the paper. -/
def rhoOf (π : Par → Fin 4 → ℝ) : ℝ≥0∞ :=
  ⨅ (P : Par) (_ : 0 < P.w), famRatio P (π P)

/-- Any weight rule that gives probability weights is at least the all-weights infimum. -/
theorem famValue_le_rhoOf (π : Par → Fin 4 → ℝ)
    (h0 : ∀ P : Par, 0 < P.w → ∀ i, 0 ≤ π P i)
    (h1 : ∀ P : Par, 0 < P.w → ∑ i, π P i = 1) : famValue ≤ rhoOf π :=
  le_iInf fun P => le_iInf fun hw =>
    iInf_le_of_le P (iInf_le_of_le (π P) (iInf_le_of_le (h0 P hw) (iInf_le_of_le (h1 P hw) le_rfl)))

namespace Par
variable (P : Par)

lemma WW_nonneg : 0 ≤ WW P.x := by unfold WW; linarith [P.x_le]
lemma CC_nonneg : 0 ≤ CC P.a P.x := by
  unfold CC; nlinarith [P.x_le, P.a_nonneg, P.x_nonneg, mul_nonneg P.a_nonneg P.x_nonneg]
lemma DD_nonneg : 0 ≤ DD P.a P.b P.x := by
  unfold DD; nlinarith [P.x_le, mul_nonneg P.a_nonneg P.x_nonneg, mul_nonneg P.b_nonneg P.x_nonneg]

/-- `A = w/H` in the paper's normalized coordinates. -/
lemma WW_eq : WW P.x = P.w / P.H := by
  unfold WW x; field_simp [P.hH0.ne']; ring

/-- The equalizing masses (`ALL-K.md` (1), `k = 4`), unnormalized, on `w, c, d, H`. -/
def eqMass : Fin 4 → ℝ :=
  ![P.x * P.a * (1 + P.b * (P.x * P.g / DD P.a P.b P.x)) / WW P.x,
    P.x * P.b / CC P.a P.x,
    P.x * P.g / DD P.a P.b P.x,
    1]

lemma eqMass_nonneg (i : Fin 4) : 0 ≤ P.eqMass i := by
  have hd := div_nonneg (mul_nonneg P.x_nonneg P.g_nonneg) P.DD_nonneg
  fin_cases i <;> simp only [eqMass, Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Matrix.cons_val_three,
    Matrix.head_cons, Matrix.tail_cons, zero_le_one]
  · exact div_nonneg (mul_nonneg (mul_nonneg P.x_nonneg P.a_nonneg)
      (add_nonneg zero_le_one (mul_nonneg P.b_nonneg hd))) P.WW_nonneg
  · exact div_nonneg (mul_nonneg P.x_nonneg P.b_nonneg) P.CC_nonneg
  · exact hd

lemma eqMass_sum_pos : 0 < ∑ j, P.eqMass j := by
  rw [Fin.sum_univ_four]
  have := P.eqMass_nonneg 0; have := P.eqMass_nonneg 1; have := P.eqMass_nonneg 2
  have h3 : P.eqMass 3 = 1 := rfl
  linarith

/-- The equalizing masses normalized to probability weights. -/
def eqWeight : Fin 4 → ℝ := fun i => P.eqMass i / ∑ j, P.eqMass j

lemma eqWeight_nonneg (i : Fin 4) : 0 ≤ P.eqWeight i :=
  div_nonneg (P.eqMass_nonneg i) P.eqMass_sum_pos.le

lemma eqWeight_sum : ∑ i, P.eqWeight i = 1 := by
  have hS := P.eqMass_sum_pos
  rw [Fin.sum_univ_four] at hS
  simp only [eqWeight, Fin.sum_univ_four]
  field_simp

end Par

/-- Bellam's `ρ₄`: the Appendix B family with the equalizing buyer weights, worst case over
`0 < w < c < d < 1 < H` of the best deterministic reserve's welfare ratio, adverse ties. -/
def rho4 : ℝ≥0∞ := rhoOf Par.eqWeight

/-- **The counterexample is below Bellam's `ρ₄`, exactly.** The unrestricted four-cost
guarantee is at most the counterexample's best-reserve ratio `ρw`, and
`ρw < 419/500 ≤ ρ₄`. No decimals are used. -/
theorem counterexample_below_rho4 :
    guarantee 4 ≤ ENNReal.ofReal W4.ρw ∧ ENNReal.ofReal W4.ρw < ENNReal.ofReal (419/500) ∧
      ENNReal.ofReal (419/500) ≤ rho4 ∧ guarantee 4 < rho4 := by
  obtain ⟨h1, h2, h3⟩ := separation
  have h4 : ENNReal.ofReal (419/500) ≤ rho4 :=
    h3.trans (famValue_le_rhoOf _ (fun P _ => P.eqWeight_nonneg) (fun P _ => P.eqWeight_sum))
  exact ⟨h1, h2, h4, h1.trans_lt (h2.trans_le h4)⟩

/-- The same comparison for every weight rule on the family, so it does not depend on how
the equalization is read. -/
theorem counterexample_below_any_rule (π : Par → Fin 4 → ℝ)
    (h0 : ∀ P : Par, 0 < P.w → ∀ i, 0 ≤ π P i)
    (h1 : ∀ P : Par, 0 < P.w → ∑ i, π P i = 1) :
    ENNReal.ofReal W4.ρw < ENNReal.ofReal (419/500) ∧ ENNReal.ofReal (419/500) ≤ rhoOf π :=
  ⟨separation.2.1, separation.2.2.trans (famValue_le_rhoOf π h0 h1)⟩

/-- `ρw` to six decimals, matching Bellam's "about 0.837962". -/
theorem ρw_decimals : (837961 / 1000000 : ℝ) < W4.ρw ∧ W4.ρw < 837962 / 1000000 := by
  unfold W4.ρw; constructor <;> norm_num

end BellamK.Fam
