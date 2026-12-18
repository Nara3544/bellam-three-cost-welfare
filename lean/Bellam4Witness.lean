import Bellam4Model

/-!
# The four-cost, five-buyer-type witness (exact rational arithmetic)

Seller costs `0, 12/25, 3/4, 1` with cumulative probabilities `44/71, 275/392, 44/53, 1`
(Bellam's Appendix B parameterization with `w = 1/4`, `c = 12/25`, `d = 3/4`, `H = 20/9`).
Buyer values `w = 1/4`, `t = 2787/6272`, `c = 12/25`, `d = 3/4`, `H = 20/9` with unnormalized
masses `23/25, 69134688/2021818931, 15975/25088, 2783200/6529017, 1`
(`four-cost/PROOF.md`, §3).

For **every** reserve `R ≥ 0` we exhibit a best-response selection whose welfare ratio is
at most `ρw = 4778825234814511301338273 / 5702914156402129919923873`. The classification of
reserves is by the thresholds `w, t, c, d` (all endpoints included).
-/

noncomputable section
namespace BellamK

open MeasureTheory Set
open scoped ENNReal

namespace W4

/-! ## The seller -/

def S : Seller 4 where
  c := ![0, 12/25, 3/4, 1]
  f := ![44/71, 2277/27832, 2673/20776, 9/53]
  c_nonneg i := by fin_cases i <;> norm_num
  f_nonneg i := by fin_cases i <;> norm_num
  f_sum := by simp [Fin.sum_univ_four]; norm_num

lemma E_eq (φ : ℝ → ℝ) : S.E φ =
    44/71 * φ 0 + 2277/27832 * φ (12/25) + 2673/20776 * φ (3/4) + 9/53 * φ 1 := by
  simp [Seller.E, S, Fin.sum_univ_four]

lemma acc_low {p : ℝ} (h0 : 0 ≤ p) (h1 : p < 12/25) : S.acc p = 44/71 := by
  rw [Seller.acc, E_eq]; split_ifs <;> first | (norm_num; done) | linarith

lemma acc_mid {p : ℝ} (h0 : 12/25 ≤ p) (h1 : p < 3/4) : S.acc p = 275/392 := by
  rw [Seller.acc, E_eq]; split_ifs <;> first | (norm_num; done) | linarith

lemma acc_high {p : ℝ} (h0 : 3/4 ≤ p) (h1 : p < 1) : S.acc p = 44/53 := by
  rw [Seller.acc, E_eq]; split_ifs <;> first | (norm_num; done) | linarith

lemma acc_top {p : ℝ} (h0 : 1 ≤ p) : S.acc p = 1 := by
  rw [Seller.acc, E_eq]; split_ifs <;> first | (norm_num; done) | linarith

/-- Profit of any offer `q ≥ 0`, by the region of `q`. -/
lemma profit_cases (v : ℝ) {q : ℝ} (hq : 0 ≤ q) :
    (q < 12/25 ∧ S.profit v (some q) = (v - q) * (44/71)) ∨
    (12/25 ≤ q ∧ q < 3/4 ∧ S.profit v (some q) = (v - q) * (275/392)) ∨
    (3/4 ≤ q ∧ q < 1 ∧ S.profit v (some q) = (v - q) * (44/53)) ∨
    (1 ≤ q ∧ S.profit v (some q) = (v - q) * 1) := by
  simp only [Seller.profit]
  rcases lt_or_ge q (12/25) with h1 | h1
  · exact Or.inl ⟨h1, by rw [acc_low hq h1]⟩
  rcases lt_or_ge q (3/4) with h2 | h2
  · exact Or.inr (Or.inl ⟨h1, h2, by rw [acc_mid h1 h2]⟩)
  rcases lt_or_ge q 1 with h3 | h3
  · exact Or.inr (Or.inr (Or.inl ⟨h2, h3, by rw [acc_high h2 h3]⟩))
  · exact Or.inr (Or.inr (Or.inr ⟨h3, by rw [acc_top h3]⟩))

lemma meanCost_eq : S.meanCost = 45075213/147509600 := by
  rw [Seller.meanCost, E_eq]; norm_num

lemma welfare_none (v : ℝ) : S.welfare v none = 45075213/147509600 := meanCost_eq

lemma welfare_low (v : ℝ) {p : ℝ} (h0 : 0 ≤ p) (h1 : p < 12/25) :
    S.welfare v (some p) = 44/71 * v + 2277/27832 * (12/25) + 2673/20776 * (3/4) + 9/53 := by
  simp only [Seller.welfare]; rw [E_eq]; split_ifs <;> first | (norm_num; done) | linarith

lemma welfare_mid (v : ℝ) {p : ℝ} (h0 : 12/25 ≤ p) (h1 : p < 3/4) :
    S.welfare v (some p) = (44/71 + 2277/27832) * v + 2673/20776 * (3/4) + 9/53 := by
  simp only [Seller.welfare]; rw [E_eq]; split_ifs <;> first | (norm_num; ring_nf; done) | linarith

lemma welfare_high (v : ℝ) {p : ℝ} (h0 : 3/4 ≤ p) (h1 : p < 1) :
    S.welfare v (some p) = (44/71 + 2277/27832 + 2673/20776) * v + 9/53 := by
  simp only [Seller.welfare]; rw [E_eq]; split_ifs <;> first | (norm_num; ring_nf; done) | linarith

/-! ## The buyer types -/

def vw : ℝ := 1/4
def vt : ℝ := 2787/6272
def vc : ℝ := 12/25
def vd : ℝ := 3/4
def vH : ℝ := 20/9

lemma fb_w : S.firstBest vw = 67928813/147509600 := by
  rw [Seller.firstBest, E_eq, vw]; norm_num [max_def]
lemma fb_t : S.firstBest vt = 42847869/73754800 := by
  rw [Seller.firstBest, E_eq, vt]; norm_num [max_def]
lemma fb_c : S.firstBest vc = 50115/83104 := by
  rw [Seller.firstBest, E_eq, vc]; norm_num [max_def]
lemma fb_d : S.firstBest vd = 42/53 := by
  rw [Seller.firstBest, E_eq, vd]; norm_num [max_def]
lemma fb_H : S.firstBest vH = 20/9 := by
  rw [Seller.firstBest, E_eq, vH]; norm_num [max_def]

/-! ### Best responses of the top type `H = 20/9` -/

/-- The adverse best response of the top type: bid the reserve while `R ≤ w`, then the
least cost `c` while `R ≤ c`, then `d` while `R ≤ d`. -/
lemma br_H_low {R : ℝ} (h0 : 0 ≤ R) (h1 : R ≤ 1/4) : BestResponse S R vH (some R) := by
  refine ⟨le_refl R, fun a' ha' => ?_⟩
  have e : S.profit vH (some R) = (vH - R) * (44/71) := by
    simp only [Seller.profit]; rw [acc_low h0 (by linarith)]
  rw [e, vH]
  cases a' with
  | none => simp only [Seller.profit]; nlinarith
  | some q =>
    have hq : R ≤ q := ha'
    rcases profit_cases (20/9) (h0.trans hq) with ⟨q1, e⟩ | ⟨q1, q2, e⟩ | ⟨q1, q2, e⟩ | ⟨q1, e⟩ <;>
      rw [e] <;> nlinarith

lemma br_H_c {R : ℝ} (h1 : 1/4 < R) (h2 : R ≤ 12/25) : BestResponse S R vH (some (12/25)) := by
  refine ⟨h2, fun a' ha' => ?_⟩
  have e : S.profit vH (some (12/25)) = (vH - 12/25) * (275/392) := by
    simp only [Seller.profit]; rw [acc_mid le_rfl (by norm_num)]
  rw [e, vH]
  cases a' with
  | none => simp only [Seller.profit]; norm_num
  | some q =>
    have hq : R ≤ q := ha'
    rcases profit_cases (20/9) (by linarith : (0:ℝ) ≤ q) with ⟨q1, e⟩ | ⟨q1, q2, e⟩ | ⟨q1, q2, e⟩ | ⟨q1, e⟩ <;>
      rw [e] <;> nlinarith

lemma br_H_d {R : ℝ} (h1 : 12/25 < R) (h2 : R ≤ 3/4) : BestResponse S R vH (some (3/4)) := by
  refine ⟨h2, fun a' ha' => ?_⟩
  have e : S.profit vH (some (3/4)) = (vH - 3/4) * (44/53) := by
    simp only [Seller.profit]; rw [acc_high le_rfl (by norm_num)]
  rw [e, vH]
  cases a' with
  | none => simp only [Seller.profit]; norm_num
  | some q =>
    have hq : R ≤ q := ha'
    rcases profit_cases (20/9) (by linarith : (0:ℝ) ≤ q) with ⟨h, e⟩ | ⟨q1, q2, e⟩ | ⟨q1, q2, e⟩ | ⟨q1, e⟩
    · linarith
    all_goals rw [e]; nlinarith

/-! ### The type `d = 3/4` shades at reserves up to `t` -/

lemma br_d_low {R : ℝ} (h0 : 0 ≤ R) (h1 : R ≤ 2787/6272) : BestResponse S R vd (some R) := by
  refine ⟨le_refl R, fun a' ha' => ?_⟩
  have e : S.profit vd (some R) = (vd - R) * (44/71) := by
    simp only [Seller.profit]; rw [acc_low h0 (by linarith)]
  rw [e, vd]
  cases a' with
  | none => simp only [Seller.profit]; nlinarith
  | some q =>
    have hq : R ≤ q := ha'
    rcases profit_cases (3/4) (h0.trans hq) with ⟨q1, e⟩ | ⟨q1, q2, e⟩ | ⟨q1, q2, e⟩ | ⟨q1, e⟩ <;>
      rw [e] <;> nlinarith


/-! ### Welfare lower bounds on loss, type by type -/

section bounds
variable {R : ℝ} (hR : 0 ≤ R)
include hR

/-- The adverse action of the top type at reserve `R`. -/
def aH (dflt : Option ℝ) (R : ℝ) : Option ℝ :=
  if R ≤ 1/4 then some R else if R ≤ 12/25 then some (12/25) else
    if R ≤ 3/4 then some (3/4) else dflt

lemma aH_best {dflt : Option ℝ} (hd : BestResponse S R vH dflt) :
    BestResponse S R vH (aH dflt R) := by
  unfold aH
  split_ifs with h1 h2 h3
  · exact br_H_low hR h1
  · exact br_H_c (not_le.mp h1) h2
  · exact br_H_d (not_le.mp h2) h3
  · exact hd

lemma aH_welfare (dflt : Option ℝ) :
    S.welfare vH (aH dflt R) ≤ 20/9 - (if R ≤ 1/4 then 253/1775 else 0) -
      (if R ≤ 12/25 then 297/1568 else 0) - (if R ≤ 3/4 then 11/53 else 0) := by
  unfold aH
  split_ifs <;>
    first
    | (exfalso; linarith)
    | (rw [welfare_low vH hR (by linarith), vH]; norm_num)
    | (rw [welfare_mid vH le_rfl (by norm_num), vH]; norm_num)
    | (rw [welfare_high vH le_rfl (by norm_num), vH]; norm_num)
    | (have := S.welfare_le_firstBest vH dflt; rw [fb_H] at this; linarith)

/-- The adverse action of the type `d`. -/
def ad (dflt : Option ℝ) (R : ℝ) : Option ℝ :=
  if R ≤ 2787/6272 then some R else if 3/4 ≤ R then none else dflt

lemma ad_best {dflt : Option ℝ} (hd : BestResponse S R vd dflt) :
    BestResponse S R vd (ad dflt R) := by
  unfold ad
  split_ifs with h1 h2
  · exact br_d_low hR h1
  · exact none_best S (by rw [vd]; exact h2)
  · exact hd

lemma ad_welfare (dflt : Option ℝ) :
    S.welfare vd (ad dflt R) ≤ 42/53 - (if R ≤ 2787/6272 then 61479/2783200 else 0) -
      (if 3/4 ≤ R then 1355079/2783200 else 0) := by
  unfold ad
  split_ifs <;>
    first
    | (exfalso; linarith)
    | (rw [welfare_low vd hR (by linarith), vd]; norm_num)
    | (rw [welfare_none]; norm_num)
    | (have := S.welfare_le_firstBest vd dflt; rw [fb_d] at this; linarith)

end bounds

/-- A low type opts out (adversely) once the reserve reaches its value. -/
def aLow (v : ℝ) (dflt : Option ℝ) (R : ℝ) : Option ℝ := if v ≤ R then none else dflt

lemma aLow_best {v R : ℝ} {dflt : Option ℝ} (hd : BestResponse S R v dflt) :
    BestResponse S R v (aLow v dflt R) := by
  unfold aLow; split_ifs with h
  · exact none_best S h
  · exact hd

lemma aLow_welfare {v R fb e : ℝ} (dflt : Option ℝ) (hfb : S.firstBest v = fb)
    (he : fb - e = 45075213/147509600) :
    S.welfare v (aLow v dflt R) ≤ fb - (if v ≤ R then e else 0) := by
  unfold aLow; split_ifs with h
  · rw [welfare_none]; linarith
  · have := S.welfare_le_firstBest v dflt; rw [hfb] at this; linarith

lemma pair {R y a b X Y : ℝ} (ha : 0 ≤ a) (hX : 0 ≤ X) (hab : a * X = b * Y) :
    a * X ≤ a * (if R ≤ y then X else 0) + b * (if y ≤ R then Y else 0) := by
  split_ifs with h1 h2 h2
  · nlinarith [mul_nonneg ha hX]
  · simp
  · rw [mul_zero, zero_add, hab]
  · exfalso; rcases le_total R y with h | h <;> contradiction

/-! ## The buyer -/

def πw : ℝ := 3499914140524032 / 11478328080898807
def πt : ℝ := 130083828940800 / 11478328080898807
def πc : ℝ := 2422391806704375 / 11478328080898807
def πd : ℝ := 1621683804160000 / 11478328080898807
def πH : ℝ := 3804254500569600 / 11478328080898807

/-- The five-type buyer, masses `23/25, 69134688/2021818931, 15975/25088, 2783200/6529017, 1`
normalized. -/
def μ : Measure ℝ :=
  ENNReal.ofReal πw • Measure.dirac vw + ENNReal.ofReal πt • Measure.dirac vt +
    ENNReal.ofReal πc • Measure.dirac vc + ENNReal.ofReal πd • Measure.dirac vd +
    ENNReal.ofReal πH • Measure.dirac vH

lemma μ_lint (F : ℝ → ℝ≥0∞) : ∫⁻ x, F x ∂μ =
    ENNReal.ofReal πw * F vw + ENNReal.ofReal πt * F vt + ENNReal.ofReal πc * F vc +
      ENNReal.ofReal πd * F vd + ENNReal.ofReal πH * F vH := by
  simp only [μ, lintegral_add_measure, lintegral_smul_measure, lintegral_dirac, smul_eq_mul]

lemma combo5 {a b c d e : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (hd : 0 ≤ d) (he : 0 ≤ e) :
    ENNReal.ofReal πw * ENNReal.ofReal a + ENNReal.ofReal πt * ENNReal.ofReal b +
      ENNReal.ofReal πc * ENNReal.ofReal c + ENNReal.ofReal πd * ENNReal.ofReal d +
      ENNReal.ofReal πH * ENNReal.ofReal e =
    ENNReal.ofReal (πw * a + πt * b + πc * c + πd * d + πH * e) := by
  have h1 : (0:ℝ) ≤ πw := by norm_num [πw]
  have h2 : (0:ℝ) ≤ πt := by norm_num [πt]
  have h3 : (0:ℝ) ≤ πc := by norm_num [πc]
  have h4 : (0:ℝ) ≤ πd := by norm_num [πd]
  have h5 : (0:ℝ) ≤ πH := by norm_num [πH]
  rw [← ENNReal.ofReal_mul h1, ← ENNReal.ofReal_mul h2, ← ENNReal.ofReal_mul h3,
    ← ENNReal.ofReal_mul h4, ← ENNReal.ofReal_mul h5,
    ← ENNReal.ofReal_add (by positivity) (by positivity),
    ← ENNReal.ofReal_add (by positivity) (by positivity),
    ← ENNReal.ofReal_add (by positivity) (by positivity),
    ← ENNReal.ofReal_add (by positivity) (by positivity)]

lemma vals_distinct : vw ≠ vH ∧ vt ≠ vH ∧ vc ≠ vH ∧ vd ≠ vH ∧ vw ≠ vd ∧ vt ≠ vd ∧ vc ≠ vd ∧
    vw ≠ vt ∧ vw ≠ vc ∧ vt ≠ vc := by
  norm_num [vw, vt, vc, vd, vH]

/-- The witnessed ratio `ρw`. -/
def ρw : ℝ := 4778825234814511301338273 / 5702914156402129919923873

/-- **Classification of all reserves.** For every reserve `R ≥ 0` some best-response
selection gives welfare at most `ρw` times first-best welfare. -/
theorem witness_upper (R : ℝ) (hR : 0 ≤ R) :
    ∃ σ : ℝ → Option ℝ, (∀ x, BestResponse S R x (σ x)) ∧
      Wel S μ σ ≤ ENNReal.ofReal ρw * Wfb S μ := by
  classical
  choose dflt hdflt using fun x => exists_best_response S R x
  obtain ⟨d1, d2, d3, d4, d5, d6, d7, d8, d9, d10⟩ := vals_distinct
  let σ : ℝ → Option ℝ := fun x =>
    if x = vH then aH (dflt vH) R else if x = vd then ad (dflt vd) R else aLow x (dflt x) R
  have sH : σ vH = aH (dflt vH) R := by simp only [σ, if_pos rfl]
  have sd : σ vd = ad (dflt vd) R := by simp only [σ, if_neg d4, if_true]
  have sw : σ vw = aLow vw (dflt vw) R := by simp only [σ, if_neg d1, if_neg d5]
  have st : σ vt = aLow vt (dflt vt) R := by simp only [σ, if_neg d2, if_neg d6]
  have sc : σ vc = aLow vc (dflt vc) R := by simp only [σ, if_neg d3, if_neg d7]
  refine ⟨σ, ?_, ?_⟩
  · intro x
    by_cases h1 : x = vH
    · subst h1; rw [sH]; exact aH_best hR (hdflt _)
    by_cases h2 : x = vd
    · subst h2; rw [sd]; exact ad_best hR (hdflt _)
    simp only [σ, if_neg h1, if_neg h2]; exact aLow_best (hdflt x)
  have bH := aH_welfare hR (dflt vH) (R := R)
  have bd := ad_welfare hR (dflt vd) (R := R)
  have bw := aLow_welfare (R := R) (dflt vw) fb_w (e := 11/71) (by norm_num)
  have bt := aLow_welfare (R := R) (dflt vt) fb_t (e := 30657/111328) (by norm_num)
  have bc := aLow_welfare (R := R) (dflt vc) fb_c (e := 528/1775) (by norm_num)
  rw [← sH] at bH; rw [← sd] at bd; rw [← sw] at bw; rw [← st] at bt; rw [← sc] at bc
  have nw : (0:ℝ) ≤ vw := by norm_num [vw]
  have nt : (0:ℝ) ≤ vt := by norm_num [vt]
  have nc : (0:ℝ) ≤ vc := by norm_num [vc]
  have nd : (0:ℝ) ≤ vd := by norm_num [vd]
  have nH : (0:ℝ) ≤ vH := by norm_num [vH]
  have hWel : Wel S μ σ = ENNReal.ofReal (πw * S.welfare vw (σ vw) + πt * S.welfare vt (σ vt) +
      πc * S.welfare vc (σ vc) + πd * S.welfare vd (σ vd) + πH * S.welfare vH (σ vH)) := by
    unfold Wel; rw [μ_lint]
    exact combo5 (S.welfare_nonneg nw _) (S.welfare_nonneg nt _) (S.welfare_nonneg nc _)
      (S.welfare_nonneg nd _) (S.welfare_nonneg nH _)
  have hWfb : Wfb S μ = ENNReal.ofReal (πw * S.firstBest vw + πt * S.firstBest vt +
      πc * S.firstBest vc + πd * S.firstBest vd + πH * S.firstBest vH) := by
    unfold Wfb; rw [μ_lint]
    exact combo5 (S.firstBest_nonneg nw) (S.firstBest_nonneg nt) (S.firstBest_nonneg nc)
      (S.firstBest_nonneg nd) (S.firstBest_nonneg nH)
  rw [hWel, hWfb, ← ENNReal.ofReal_mul (by norm_num [ρw])]
  apply ENNReal.ofReal_le_ofReal
  rw [fb_w, fb_t, fb_c, fb_d, fb_H]
  have pw : (0:ℝ) ≤ πw := by norm_num [πw]
  have pt : (0:ℝ) ≤ πt := by norm_num [πt]
  have pc : (0:ℝ) ≤ πc := by norm_num [πc]
  have pd : (0:ℝ) ≤ πd := by norm_num [πd]
  have pH : (0:ℝ) ≤ πH := by norm_num [πH]
  have m1 := mul_le_mul_of_nonneg_left bw pw
  have m2 := mul_le_mul_of_nonneg_left bt pt
  have m3 := mul_le_mul_of_nonneg_left bc pc
  have m4 := mul_le_mul_of_nonneg_left bd pd
  have m5 := mul_le_mul_of_nonneg_left bH pH
  -- shading of one type is paid back by the shutdown of a lower type
  have q1 := pair (R := R) (y := vw) pH (show (0:ℝ) ≤ 253/1775 by norm_num)
    (show πH * (253/1775) = πw * (11/71) by norm_num [πH, πw])
  have q2 := pair (R := R) (y := vt) pd (show (0:ℝ) ≤ 61479/2783200 by norm_num)
    (show πd * (61479/2783200) = πt * (30657/111328) by norm_num [πd, πt])
  have q3 := pair (R := R) (y := vc) pH (show (0:ℝ) ≤ 297/1568 by norm_num)
    (show πH * (297/1568) = πc * (528/1775) by norm_num [πH, πc])
  have q4 := pair (R := R) (y := vd) pH (show (0:ℝ) ≤ 11/53 by norm_num)
    (show πH * (11/53) = πd * (1355079/2783200) by norm_num [πH, πd])
  simp only [vw, vt, vc, vd, vH] at q1 q2 q3 q4 m1 m2 m3 m4 m5 ⊢
  have num : πw * (67928813/147509600) + πt * (42847869/73754800) + πc * (50115/83104) +
      πd * (42/53) + πH * (20/9) - (πH * (253/1775) + πd * (61479/2783200) +
        πH * (297/1568) + πH * (11/53)) ≤
      ρw * (πw * (67928813/147509600) + πt * (42847869/73754800) + πc * (50115/83104) +
        πd * (42/53) + πH * (20/9)) := by
    norm_num [πw, πt, πc, πd, πH, ρw]
  nlinarith [num, m1, m2, m3, m4, m5, q1, q2, q3, q4]


lemma μ_isBuyer : Bellam3.IsBuyer μ := by
  have pw : (0:ℝ) ≤ πw := by norm_num [πw]
  have pt : (0:ℝ) ≤ πt := by norm_num [πt]
  have pc : (0:ℝ) ≤ πc := by norm_num [πc]
  have pd : (0:ℝ) ≤ πd := by norm_num [πd]
  have pH : (0:ℝ) ≤ πH := by norm_num [πH]
  refine ⟨⟨?_⟩, ?_, ?_⟩
  · rw [← lintegral_one, μ_lint, ← ENNReal.ofReal_one,
      combo5 zero_le_one zero_le_one zero_le_one zero_le_one zero_le_one]
    congr 1; norm_num [πw, πt, πc, πd, πH]
  · rw [← lintegral_indicator_one measurableSet_Iio, μ_lint]
    simp [indicator_of_notMem, vw, vt, vc, vd, vH]; norm_num
  · rw [μ_lint, combo5 (by norm_num [vw]) (by norm_num [vt]) (by norm_num [vc])
      (by norm_num [vd]) (by norm_num [vH])]
    exact ENNReal.ofReal_lt_top

lemma μ_Wfb : Wfb S μ = ENNReal.ofReal (πw * (67928813/147509600) + πt * (42847869/73754800) +
    πc * (50115/83104) + πd * (42/53) + πH * (20/9)) := by
  unfold Wfb; rw [μ_lint, fb_w, fb_t, fb_c, fb_d, fb_H]
  exact combo5 (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

lemma μ_Wfb_pos : 0 < Wfb S μ := by
  rw [μ_Wfb, ENNReal.ofReal_pos]; norm_num [πw, πt, πc, πd, πH]

end W4

/-- **The four-cost welfare guarantee is at most `ρw`.** The five-type witness, with the
best reserve for it and adverse ties, gives welfare ratio at most
`4778825234814511301338273 / 5702914156402129919923873`. -/
theorem guarantee_four_le : guarantee 4 ≤ ENNReal.ofReal W4.ρw := by
  refine (iInf_le_of_le W4.S (iInf_le_of_le W4.μ (iInf_le_of_le W4.μ_isBuyer
    (iInf_le_of_le W4.μ_Wfb_pos ?_))))
  refine iSup₂_le (fun R hR => ?_)
  obtain ⟨σ, hσ, hle⟩ := W4.witness_upper R hR
  exact (iInf₂_le σ hσ).trans (ENNReal.div_le_of_le_mul hle)

lemma ρw_lt : W4.ρw < 419/500 := by norm_num [W4.ρw]

end BellamK
