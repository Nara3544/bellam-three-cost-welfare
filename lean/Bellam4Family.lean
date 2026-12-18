import Bellam4Alg
import Bellam4Witness

/-!
# Bellam's four-cost family (Appendix B, `k = 4`): every buyer weight gives ratio ≥ 419/500

Seller costs `0 < c < d < 1` together with `0`, cumulative probabilities
`F₁ = (H-1)/(H-w)`, `F₂ = (H-1)/(H-c)`, `F₃ = (H-1)/(H-d)`, `F₄ = 1`, and buyer values
`w, c, d, H` with `0 ≤ w < c < d < 1 < H` (`four-cost/PROOF.md`, scope paragraph). The buyer
puts **arbitrary** nonnegative weights `π` (summing to one) on the four values.

`family_lower` proves, for every such parameter and weight, a deterministic reserve
`R ≥ 0` at which **every** best-response selection (adverse ties included) has welfare at
least `419/500` times first-best welfare. This is PROOF.md §2: the randomized reserve
`0, (t+c)/2, (c+d)/2, (d+1)/2` with probabilities `Z₀, Z₁-Z₀, Z₂-Z₁, 1-Z₂`, the per-type
loss bounds, and averaging. Combined with `guarantee_four_le` this gives the strict
separation `guarantee 4 ≤ ρw < 419/500 ≤ famValue`.
-/

noncomputable section
namespace BellamK.Fam

open MeasureTheory Set Finset
open scoped ENNReal
open BellamK.P4

/-- Parameters of the family. -/
structure Par where
  w : ℝ
  c : ℝ
  d : ℝ
  H : ℝ
  hw : 0 ≤ w
  hwc : w < c
  hcd : c < d
  hd1 : d < 1
  hH : 1 < H

namespace Par
variable (P : Par)

def F1 : ℝ := (P.H - 1) / (P.H - P.w)
def F2 : ℝ := (P.H - 1) / (P.H - P.c)
def F3 : ℝ := (P.H - 1) / (P.H - P.d)

lemma hHw : 0 < P.H - P.w := by linarith [P.hwc, P.hcd, P.hd1, P.hH]
lemma hHc : 0 < P.H - P.c := by linarith [P.hcd, P.hd1, P.hH]
lemma hHd : 0 < P.H - P.d := by linarith [P.hd1, P.hH]
lemma hc0 : 0 < P.c := lt_of_le_of_lt P.hw P.hwc
lemma hd0 : 0 < P.d := P.hc0.trans P.hcd

lemma F1_pos : 0 < P.F1 := div_pos (by linarith [P.hH]) P.hHw
lemma F1_lt_F2 : P.F1 < P.F2 := by
  unfold F1 F2; exact div_lt_div_of_pos_left (by linarith [P.hH]) P.hHc (by linarith [P.hwc])
lemma F2_lt_F3 : P.F2 < P.F3 := by
  unfold F2 F3; exact div_lt_div_of_pos_left (by linarith [P.hH]) P.hHd (by linarith [P.hcd])
lemma F3_lt_one : P.F3 < 1 := by
  unfold F3; rw [div_lt_one P.hHd]; linarith [P.hd1]

lemma F1_mul : P.F1 * (P.H - P.w) = P.H - 1 := by
  unfold F1; field_simp [P.hHw.ne']
lemma F2_mul : P.F2 * (P.H - P.c) = P.H - 1 := by
  unfold F2; field_simp [P.hHc.ne']
lemma F3_mul : P.F3 * (P.H - P.d) = P.H - 1 := by
  unfold F3; field_simp [P.hHd.ne']

/-- The seller of the family: costs `0, c, d, 1`. -/
def seller : Seller 4 where
  c := ![0, P.c, P.d, 1]
  f := ![P.F1, P.F2 - P.F1, P.F3 - P.F2, 1 - P.F3]
  c_nonneg i := by
    fin_cases i <;> simp [P.hc0.le, P.hd0.le]
  f_nonneg i := by
    fin_cases i <;> simp
    · exact P.F1_pos.le
    · exact P.F1_lt_F2.le
    · exact P.F2_lt_F3.le
    · exact P.F3_lt_one.le
  f_sum := by simp [Fin.sum_univ_four]

lemma E_eq (φ : ℝ → ℝ) : P.seller.E φ =
    P.F1 * φ 0 + (P.F2 - P.F1) * φ P.c + (P.F3 - P.F2) * φ P.d + (1 - P.F3) * φ 1 := by
  simp [Seller.E, seller, Fin.sum_univ_four]

/-- Mean cost. -/
def M : ℝ := (P.F2 - P.F1) * P.c + (P.F3 - P.F2) * P.d + (1 - P.F3)

lemma meanCost_eq : P.seller.meanCost = P.M := by
  rw [Seller.meanCost, E_eq]; simp [M]

lemma welfare_none (v : ℝ) : P.seller.welfare v none = P.M := P.meanCost_eq

lemma welfare_some (v : ℝ) {p : ℝ} (hp : 0 ≤ p) : P.seller.welfare v (some p) =
    P.F1 * v + (P.F2 - P.F1) * (if P.c ≤ p then v else P.c)
      + (P.F3 - P.F2) * (if P.d ≤ p then v else P.d) + (1 - P.F3) * (if 1 ≤ p then v else 1) := by
  simp only [Seller.welfare, E_eq, if_pos hp]

lemma acc_eq {p : ℝ} (hp : 0 ≤ p) : P.seller.acc p =
    P.F1 + (P.F2 - P.F1) * (if P.c ≤ p then 1 else 0)
      + (P.F3 - P.F2) * (if P.d ≤ p then 1 else 0) + (1 - P.F3) * (if 1 ≤ p then 1 else 0) := by
  simp only [Seller.acc, E_eq, if_pos hp, mul_one]

lemma acc_low {p : ℝ} (h0 : 0 ≤ p) (h1 : p < P.c) : P.seller.acc p = P.F1 := by
  rw [P.acc_eq h0, if_neg (by linarith), if_neg (by linarith [P.hcd]),
    if_neg (by linarith [P.hcd, P.hd1])]; ring
lemma acc_mid {p : ℝ} (h0 : P.c ≤ p) (h1 : p < P.d) : P.seller.acc p = P.F2 := by
  rw [P.acc_eq (P.hc0.le.trans h0), if_pos h0, if_neg (by linarith),
    if_neg (by linarith [P.hd1])]; ring
lemma acc_high {p : ℝ} (h0 : P.d ≤ p) (h1 : p < 1) : P.seller.acc p = P.F3 := by
  rw [P.acc_eq (P.hd0.le.trans h0), if_pos (P.hcd.le.trans h0), if_pos h0, if_neg (by linarith)]
  ring
lemma acc_top {p : ℝ} (h0 : 1 ≤ p) : P.seller.acc p = 1 := by
  rw [P.acc_eq (by linarith), if_pos (by linarith [P.hcd, P.hd1]),
    if_pos (by linarith [P.hd1]), if_pos h0]; ring

lemma acc_ge {p : ℝ} (hp : 0 ≤ p) : P.F1 ≤ P.seller.acc p := by
  rw [P.acc_eq hp]
  have h1 := P.F1_lt_F2; have h2 := P.F2_lt_F3; have h3 := P.F3_lt_one
  have e1 : (0:ℝ) ≤ (P.F2 - P.F1) * (if P.c ≤ p then 1 else 0) :=
    mul_nonneg (by linarith) (by split_ifs <;> norm_num)
  have e2 : (0:ℝ) ≤ (P.F3 - P.F2) * (if P.d ≤ p then 1 else 0) :=
    mul_nonneg (by linarith) (by split_ifs <;> norm_num)
  have e3 : (0:ℝ) ≤ (1 - P.F3) * (if 1 ≤ p then 1 else 0) :=
    mul_nonneg (by linarith) (by split_ifs <;> norm_num)
  linarith

/-- First-best welfare of each buyer value. -/
lemma fb_w : P.seller.firstBest P.w = P.M + P.F1 * P.w := by
  rw [Seller.firstBest, E_eq, max_eq_left P.hw, max_eq_right P.hwc.le,
    max_eq_right (P.hwc.trans P.hcd).le, max_eq_right (by linarith [P.hwc, P.hcd, P.hd1])]
  unfold M; ring
lemma fb_c : P.seller.firstBest P.c = P.M + P.F1 * P.c := by
  rw [Seller.firstBest, E_eq, max_eq_left P.hc0.le, max_self, max_eq_right P.hcd.le,
    max_eq_right (by linarith [P.hcd, P.hd1])]
  unfold M; ring
/-- `E(d)`: the first-best gain of buyer `d`. -/
def Ed : ℝ := P.F1 * P.d + (P.F2 - P.F1) * (P.d - P.c)
lemma fb_d : P.seller.firstBest P.d = P.M + P.Ed := by
  rw [Seller.firstBest, E_eq, max_eq_left P.hd0.le, max_eq_left P.hcd.le, max_self,
    max_eq_right P.hd1.le]
  unfold M Ed; ring
lemma fb_H : P.seller.firstBest P.H = P.H := by
  rw [Seller.firstBest, E_eq, max_eq_left (by linarith [P.hH]),
    max_eq_left (by linarith [P.hcd, P.hd1, P.hH]), max_eq_left (by linarith [P.hd1, P.hH]),
    max_eq_left P.hH.le]
  ring

/-! ## Normalized coordinates of PROOF.md §1 -/

def a : ℝ := (P.c - P.w) / (P.H - P.w)
def b : ℝ := (P.d - P.c) / (P.H - P.c)
def g : ℝ := (1 - P.d) / (P.H - P.d)
def x : ℝ := (P.H - P.w) / P.H

lemma hH0 : 0 < P.H := by linarith [P.hH]

lemma a_nonneg : 0 ≤ P.a := div_nonneg (by linarith [P.hwc]) P.hHw.le
lemma a_lt : P.a < 1 := by unfold a; rw [div_lt_one P.hHw]; linarith [P.hcd, P.hd1, P.hH]
lemma b_nonneg : 0 ≤ P.b := div_nonneg (by linarith [P.hcd]) P.hHc.le
lemma b_lt : P.b < 1 := by unfold b; rw [div_lt_one P.hHc]; linarith [P.hc0, P.hd1, P.hH]
lemma g_nonneg : 0 ≤ P.g := div_nonneg (by linarith [P.hd1]) P.hHd.le
lemma g_lt : P.g < 1 := by unfold g; rw [div_lt_one P.hHd]; linarith [P.hH]
lemma x_nonneg : 0 ≤ P.x := div_nonneg P.hHw.le P.hH0.le
lemma x_le : P.x ≤ 1 := by unfold x; rw [div_le_one P.hH0]; linarith [P.hw]

lemma pp_eq : pp P.a P.b P.g = P.F1 := by
  have := P.hHw.ne'; have := P.hHc.ne'; have := P.hHd.ne'
  simp only [pp, a, b, g, F1]; field_simp; ring

lemma pW_eq : pp P.a P.b P.g * WW P.x = P.F1 * P.w / P.H := by
  rw [pp_eq]; have := P.hHw.ne'; have := P.hH0.ne'
  simp only [WW, x]; field_simp; ring

lemma pC_eq : pp P.a P.b P.g * CC P.a P.x = P.F1 * P.c / P.H := by
  rw [pp_eq]; have := P.hHw.ne'; have := P.hH0.ne'
  simp only [CC, a, x]; field_simp; ring

lemma px_a : pp P.a P.b P.g * P.x * P.a = (P.F2 - P.F1) * (P.H - P.c) / P.H := by
  rw [pp_eq]; have := P.hHw.ne'; have := P.hH0.ne'; have := P.hHc.ne'
  simp only [x, a, F1, F2]; field_simp; ring

lemma px_b : pp P.a P.b P.g * P.x * P.b = (P.F3 - P.F2) * (P.H - P.d) / P.H := by
  rw [pp_eq]; have := P.hHw.ne'; have := P.hH0.ne'; have := P.hHc.ne'; have := P.hHd.ne'
  simp only [x, b, F1, F2, F3]; field_simp; ring

lemma px_g : pp P.a P.b P.g * P.x * P.g = (1 - P.F3) * (P.H - 1) / P.H := by
  rw [pp_eq]; have := P.hHw.ne'; have := P.hH0.ne'; have := P.hHd.ne'
  simp only [x, g, F1, F3]; field_simp; ring

lemma pab_eq : pp P.a P.b P.g * P.a * P.b * P.x = (P.F2 - P.F1) * (P.d - P.c) / P.H := by
  rw [pp_eq]; have := P.hHw.ne'; have := P.hH0.ne'; have := P.hHc.ne'
  simp only [x, a, b, F1, F2]; field_simp; ring

lemma pD_eq : pp P.a P.b P.g * DD P.a P.b P.x = P.Ed / P.H := by
  rw [pp_eq]; have := P.hHw.ne'; have := P.hH0.ne'; have := P.hHc.ne'
  simp only [DD, a, b, x, Ed, F1, F2]; field_simp; ring

lemma mm_eq' : mm P.a P.b P.g P.x = P.M / P.H := by
  have := P.hHw.ne'; have := P.hH0.ne'; have := P.hHc.ne'; have := P.hHd.ne'
  simp only [mm, pp, a, b, g, x, M, F1, F2, F3]; field_simp; ring


/-! ## Best responses in the family, by region of the reserve -/

lemma ite_ge {κ p v : ℝ} (h : κ ≤ p → κ ≤ v) : κ ≤ (if κ ≤ p then v else κ) := by
  split_ifs with h' <;> [exact h h'; exact le_rfl]

lemma f2_nonneg : 0 ≤ P.F2 - P.F1 := by linarith [P.F1_lt_F2]
lemma f3_nonneg : 0 ≤ P.F3 - P.F2 := by linarith [P.F2_lt_F3]
lemma f4_pos : 0 < 1 - P.F3 := by linarith [P.F3_lt_one]

/-- Lower bound for an offer, when every traded cost is at most the value. -/
lemma welfare_some_ge {v p : ℝ} (hp : 0 ≤ p) (hv : P.c ≤ p → P.c ≤ v) (hvd : P.d ≤ p → P.d ≤ v)
    (hv1 : 1 ≤ p → 1 ≤ v) :
    P.F1 * v + (P.F2 - P.F1) * P.c + (P.F3 - P.F2) * P.d + (1 - P.F3)
      ≤ P.seller.welfare v (some p) := by
  rw [P.welfare_some v hp]
  have e1 := mul_le_mul_of_nonneg_left (ite_ge hv) P.f2_nonneg
  have e2 := mul_le_mul_of_nonneg_left (ite_ge hvd) P.f3_nonneg
  have e3 := mul_le_mul_of_nonneg_left (ite_ge hv1) P.f4_pos.le
  linarith

lemma profit_some (v p : ℝ) : P.seller.profit v (some p) = (v - p) * P.seller.acc p := rfl
lemma profit_none (v : ℝ) : P.seller.profit v none = 0 := rfl

/-- Every best response yields at least the mean cost (the buyer never overpays). -/
lemma wel_ge_M {R v : ℝ} {a : Option ℝ} (hR : 0 ≤ R) (h : BestResponse P.seller R v a) :
    P.M ≤ P.seller.welfare v a := by
  cases a with
  | none => rw [P.welfare_none]
  | some p =>
    have hp : R ≤ p := h.1
    have hp0 : 0 ≤ p := hR.trans hp
    have h0 := h.2 none trivial
    rw [profit_none, profit_some] at h0
    have hacc := P.acc_ge hp0
    have hF := P.F1_pos
    have hpv : p ≤ v := by
      by_contra hc; push_neg at hc; nlinarith
    have := P.welfare_some_ge hp0 (fun h => h.trans hpv) (fun h => h.trans hpv)
      (fun h => h.trans hpv)
    have hF1v : 0 ≤ P.F1 * v := mul_nonneg hF.le (hp0.trans hpv)
    unfold M; linarith

/-- Buyer `w` at reserve `0`: no loss. -/
lemma wel_w0 {a : Option ℝ} (h : BestResponse P.seller 0 P.w a) :
    P.M + P.F1 * P.w ≤ P.seller.welfare P.w a := by
  have hF := P.F1_pos
  cases a with
  | none =>
    have h0 := h.2 (some 0) (show (0:ℝ) ≤ 0 from le_rfl)
    rw [profit_none, profit_some, P.acc_low le_rfl P.hc0] at h0
    rw [P.welfare_none]; nlinarith
  | some p =>
    have hp0 : 0 ≤ p := h.1
    have h0 := h.2 none trivial
    rw [profit_none, profit_some] at h0
    have hacc := P.acc_ge hp0
    have hpc : p < P.c := by
      by_contra hc; push_neg at hc
      have : P.w - p < 0 := by linarith [P.hwc]
      nlinarith
    rw [P.welfare_some _ hp0, if_neg (by linarith), if_neg (by linarith [P.hcd]),
      if_neg (by linarith [P.hcd, P.hd1])]
    unfold M; ring_nf; linarith

/-- Buyer `c` at any reserve below `c`: no loss. -/
lemma wel_c_low {R : ℝ} {a : Option ℝ} (hR : 0 ≤ R) (hRc : R < P.c)
    (h : BestResponse P.seller R P.c a) : P.M + P.F1 * P.c ≤ P.seller.welfare P.c a := by
  have hF := P.F1_pos
  cases a with
  | none =>
    have h0 := h.2 (some R) (show R ≤ R from le_rfl)
    rw [profit_none, profit_some, P.acc_low hR hRc] at h0
    nlinarith
  | some p =>
    have hp0 : 0 ≤ R := hR
    have hp : R ≤ p := h.1
    have h0 := h.2 none trivial
    rw [profit_none, profit_some] at h0
    have hacc := P.acc_ge (hR.trans hp)
    have hpd : p < P.d := by
      by_contra hc; push_neg at hc
      have : P.c - p < 0 := by linarith [P.hcd]
      nlinarith
    rw [P.welfare_some _ (hR.trans hp), if_neg (show ¬ P.d ≤ p by linarith),
      if_neg (show ¬ (1:ℝ) ≤ p by linarith [P.hd1])]
    have : (if P.c ≤ p then P.c else P.c) = P.c := by split_ifs <;> rfl
    rw [this]; unfold M; ring_nf; linarith

/-- Buyer `d` at any reserve below `d`: loses at most the gain at cost `c`. -/
lemma wel_d_low {R : ℝ} {a : Option ℝ} (hR : 0 ≤ R) (hRd : R < P.d)
    (h : BestResponse P.seller R P.d a) :
    P.F1 * P.d + (P.F2 - P.F1) * P.c + (P.F3 - P.F2) * P.d + (1 - P.F3)
      ≤ P.seller.welfare P.d a := by
  have hF := P.F1_pos
  have hpos : 0 < P.seller.profit P.d (some R) := by
    rw [profit_some]; exact mul_pos (by linarith) (lt_of_lt_of_le hF (P.acc_ge hR))
  cases a with
  | none =>
    have h0 := h.2 (some R) (show R ≤ R from le_rfl)
    rw [profit_none] at h0; linarith
  | some p =>
    have hp : R ≤ p := h.1
    have h0 := h.2 (some R) (show R ≤ R from le_rfl)
    have hacc := P.seller.acc_nonneg p
    have hpd : p < P.d := by
      by_contra hc; push_neg at hc
      rw [profit_some P P.d p] at h0
      have : (P.d - p) * P.seller.acc p ≤ 0 := mul_nonpos_of_nonpos_of_nonneg (by linarith) hacc
      linarith
    exact P.welfare_some_ge (hR.trans hp) (fun _ => P.hcd.le) (fun _ => le_rfl)
      (fun h => absurd h (by linarith [P.hd1]))

/-- The threshold `t = d - (d-c) F₂ / F₁` of PROOF.md §1. -/
def t : ℝ := P.d - (P.d - P.c) * P.F2 / P.F1

lemma t_prop : P.F1 * (P.d - P.t) = (P.d - P.c) * P.F2 := by
  unfold t; field_simp [P.F1_pos.ne']; ring

lemma t_eq : P.t - P.w = (P.c - P.w) * (P.H - P.d) / (P.H - P.c) := by
  have := P.hHw.ne'; have := P.hHc.ne'; have := P.hH0.ne'
  have h1 : P.H - 1 ≠ 0 := by linarith [P.hH]
  simp only [t, F1, F2]; field_simp; ring

lemma w_lt_t : P.w < P.t := by
  have := P.t_eq
  have : 0 < (P.c - P.w) * (P.H - P.d) / (P.H - P.c) :=
    div_pos (mul_pos (by linarith [P.hwc]) P.hHd) P.hHc
  linarith

lemma t_lt_c : P.t < P.c := by
  have h := P.t_prop
  have hF := P.F1_pos
  have h2 : (P.d - P.c) * P.F1 < (P.d - P.c) * P.F2 :=
    mul_lt_mul_of_pos_left P.F1_lt_F2 (show 0 < P.d - P.c by linarith [P.hcd])
  have h3 : P.F1 * (P.d - P.c) < P.F1 * (P.d - P.t) := by linarith
  by_contra hc; push_neg at hc
  have : P.F1 * (P.d - P.t) ≤ P.F1 * (P.d - P.c) :=
    mul_le_mul_of_nonneg_left (by linarith) hF.le
  linarith

/-- Buyer `d` at a reserve in `(t, d)`: no loss (she strictly prefers to reach cost `c`). -/
lemma wel_d_mid {R : ℝ} {a : Option ℝ} (htR : P.t < R) (hRd : R < P.d)
    (h : BestResponse P.seller R P.d a) : P.M + P.Ed ≤ P.seller.welfare P.d a := by
  have hR : 0 ≤ R := by linarith [P.w_lt_t, P.hw]
  have hF := P.F1_pos
  have hpos : 0 < P.seller.profit P.d (some R) := by
    rw [profit_some]; exact mul_pos (by linarith) (lt_of_lt_of_le hF (P.acc_ge hR))
  cases a with
  | none =>
    have h0 := h.2 (some R) (show R ≤ R from le_rfl)
    rw [profit_none] at h0; linarith
  | some p =>
    have hp : R ≤ p := h.1
    have hp0 : 0 ≤ p := hR.trans hp
    have h0 := h.2 (some R) (show R ≤ R from le_rfl)
    have hacc := P.seller.acc_nonneg p
    have hpd : p < P.d := by
      by_contra hc; push_neg at hc
      rw [profit_some P P.d p] at h0
      have : (P.d - p) * P.seller.acc p ≤ 0 := mul_nonpos_of_nonpos_of_nonneg (by linarith) hacc
      linarith
    have hpc : P.c ≤ p := by
      by_contra hc; push_neg at hc
      have h1 := h.2 (some P.c) (show R ≤ P.c by linarith)
      rw [profit_some, profit_some, P.acc_low hp0 hc, P.acc_mid le_rfl P.hcd] at h1
      have h2 := P.t_prop
      nlinarith
    rw [P.welfare_some _ hp0, if_pos hpc, if_neg (by linarith), if_neg (by linarith [P.hd1])]
    unfold M Ed; ring_nf; linarith

/-- The top buyer at any reserve in `[0, 1]`. -/
lemma wel_H0 {R : ℝ} {a : Option ℝ} (hR : 0 ≤ R) (hR1 : R ≤ 1)
    (h : BestResponse P.seller R P.H a) :
    P.F1 * P.H + (P.F2 - P.F1) * P.c + (P.F3 - P.F2) * P.d + (1 - P.F3)
      ≤ P.seller.welfare P.H a := by
  have h1 := h.2 (some 1) hR1
  rw [profit_some, P.acc_top le_rfl] at h1
  cases a with
  | none => rw [profit_none] at h1; linarith [P.hH]
  | some p =>
    have hp : R ≤ p := h.1
    exact P.welfare_some_ge (hR.trans hp) (fun _ => by linarith [P.hcd, P.hd1, P.hH])
      (fun _ => by linarith [P.hd1, P.hH]) (fun _ => P.hH.le)

/-- A best response of the top buyer is an offer of at least `κ` when every offer below `κ`
earns strictly less than `H - 1` (the profit of offering `1`). -/
lemma H_offer_ge {R κ : ℝ} {a : Option ℝ} (hR1 : R ≤ 1) (h : BestResponse P.seller R P.H a)
    (hlow : ∀ p, R ≤ p → p < κ → P.seller.profit P.H (some p) < P.H - 1) :
    ∃ p, a = some p ∧ κ ≤ p ∧ R ≤ p := by
  have h1 := h.2 (some 1) hR1
  rw [profit_some, P.acc_top le_rfl] at h1
  cases a with
  | none => rw [profit_none] at h1; linarith [P.hH]
  | some p =>
    have hp : R ≤ p := h.1
    refine ⟨p, rfl, ?_, hp⟩
    by_contra hc; push_neg at hc
    have := hlow p hp hc; linarith

lemma wel_H1 {R : ℝ} {a : Option ℝ} (hwR : P.w < R) (hR1 : R ≤ 1)
    (h : BestResponse P.seller R P.H a) :
    P.F2 * P.H + (P.F3 - P.F2) * P.d + (1 - P.F3) ≤ P.seller.welfare P.H a := by
  have hR : 0 ≤ R := by linarith [P.hw]
  obtain ⟨p, rfl, hcp, hRp⟩ := P.H_offer_ge hR1 h (κ := P.c) (fun p hp hpc => by
    rw [profit_some, P.acc_low (hR.trans hp) hpc]
    have := P.F1_mul; nlinarith [P.F1_pos])
  have := P.welfare_some_ge (v := P.H) (hR.trans hRp) (fun _ => by linarith [P.hcd, P.hd1, P.hH])
      (fun _ => by linarith [P.hd1, P.hH]) (fun _ => P.hH.le)
  rw [P.welfare_some _ (hR.trans hRp), if_pos hcp] at this ⊢
  have e2 := mul_le_mul_of_nonneg_left (ite_ge (κ := P.d) (p := p) (v := P.H)
    (fun _ => by linarith [P.hd1, P.hH])) P.f3_nonneg
  have e3 := mul_le_mul_of_nonneg_left (ite_ge (κ := 1) (p := p) (v := P.H)
    (fun _ => P.hH.le)) P.f4_pos.le
  linarith

lemma wel_H2 {R : ℝ} {a : Option ℝ} (hcR : P.c < R) (hR1 : R ≤ 1)
    (h : BestResponse P.seller R P.H a) :
    P.F3 * P.H + (1 - P.F3) ≤ P.seller.welfare P.H a := by
  have hR : 0 ≤ R := by linarith [P.hc0]
  obtain ⟨p, rfl, hdp, hRp⟩ := P.H_offer_ge hR1 h (κ := P.d) (fun p hp hpd => by
    rw [profit_some, P.acc_mid (by linarith) hpd]
    have := P.F2_mul; nlinarith [P.F1_pos, P.F1_lt_F2])
  rw [P.welfare_some _ (hR.trans hRp), if_pos (P.hcd.le.trans hdp), if_pos hdp]
  have e3 := mul_le_mul_of_nonneg_left (ite_ge (κ := 1) (p := p) (v := P.H)
    (fun _ => P.hH.le)) P.f4_pos.le
  linarith

lemma wel_H3 {R : ℝ} {a : Option ℝ} (hdR : P.d < R) (hR1 : R ≤ 1)
    (h : BestResponse P.seller R P.H a) : P.H ≤ P.seller.welfare P.H a := by
  have hR : 0 ≤ R := by linarith [P.hd0]
  obtain ⟨p, rfl, h1p, hRp⟩ := P.H_offer_ge hR1 h (κ := 1) (fun p hp hp1 => by
    rw [profit_some, P.acc_high (by linarith) hp1]
    have := P.F3_mul; nlinarith [P.F1_pos, P.F1_lt_F2, P.F2_lt_F3])
  rw [P.welfare_some _ (hR.trans hRp), if_pos (by linarith [P.hcd, P.hd1]),
    if_pos (by linarith [P.hd1]), if_pos h1p]
  ring_nf; exact le_rfl


/-! ## The loss bounds in original units -/

/-- Reserve probabilities of PROOF.md §2 for this parameter. -/
def z0 : ℝ := Z0 P.a P.b P.g P.x
def z1 : ℝ := Z1 P.a P.b P.g P.x
def z2 : ℝ := Z2 P.a P.b P.g P.x

lemma scale {A B : ℝ} (h : A / P.H ≤ B / P.H) : A ≤ B :=
  (div_le_div_iff_of_pos_right P.hH0).mp h

lemma loss_w : P.F1 * P.w * (1 - P.z0) ≤ lam * (P.M + P.F1 * P.w) := by
  have hm := mm_nonneg P.a_nonneg P.a_lt.le P.b_nonneg P.b_lt.le P.g_nonneg P.g_lt.le
    P.x_nonneg P.x_le
  have hz : 0 ≤ pp P.a P.b P.g * WW P.x := by
    rw [P.pW_eq]; exact div_nonneg (mul_nonneg P.F1_pos.le P.hw) P.hH0.le
  have h : pp P.a P.b P.g * WW P.x * (1 - P.z0) ≤ lam * (mm P.a P.b P.g P.x
      + pp P.a P.b P.g * WW P.x) := loss_nz hm hz
  rw [P.pW_eq, P.mm_eq'] at h
  refine P.scale ?_
  calc _ = P.F1 * P.w / P.H * (1 - P.z0) := by ring
    _ ≤ _ := h
    _ = _ := by ring

lemma loss_c : P.F1 * P.c * (1 - P.z1) ≤ lam * (P.M + P.F1 * P.c) := by
  have hm := mm_nonneg P.a_nonneg P.a_lt.le P.b_nonneg P.b_lt.le P.g_nonneg P.g_lt.le
    P.x_nonneg P.x_le
  have hz : 0 ≤ pp P.a P.b P.g * CC P.a P.x := by
    rw [P.pC_eq]; exact div_nonneg (mul_nonneg P.F1_pos.le P.hc0.le) P.hH0.le
  have h : pp P.a P.b P.g * CC P.a P.x * (1 - P.z1) ≤ lam * (mm P.a P.b P.g P.x
      + pp P.a P.b P.g * CC P.a P.x) := loss_nz hm hz
  rw [P.pC_eq, P.mm_eq'] at h
  refine P.scale ?_
  calc _ = P.F1 * P.c / P.H * (1 - P.z1) := by ring
    _ ≤ _ := h
    _ = _ := by ring

lemma Ed_pos : 0 < P.Ed := by
  unfold Ed
  have := mul_nonneg P.f2_nonneg (show 0 ≤ P.d - P.c by linarith [P.hcd])
  have := mul_pos P.F1_pos P.hd0
  linarith

lemma loss_d' : (P.F2 - P.F1) * (P.d - P.c) * P.z0 + P.Ed * (1 - P.z2)
    ≤ lam * (P.M + P.Ed) := by
  have hD : 0 < pp P.a P.b P.g * DD P.a P.b P.x := by
    rw [P.pD_eq]; exact div_pos P.Ed_pos P.hH0
  have h := loss_d P.a_nonneg P.a_lt.le P.b_nonneg P.b_lt.le P.g_nonneg P.g_lt.le
    P.x_nonneg P.x_le hD
  change pp P.a P.b P.g * P.a * P.b * P.x * P.z0 + pp P.a P.b P.g * DD P.a P.b P.x * (1 - P.z2)
      ≤ lam * (mm P.a P.b P.g P.x + pp P.a P.b P.g * DD P.a P.b P.x) at h
  rw [P.pab_eq, P.pD_eq, P.mm_eq'] at h
  refine P.scale ?_
  calc _ = (P.F2 - P.F1) * (P.d - P.c) / P.H * P.z0 + P.Ed / P.H * (1 - P.z2) := by ring
    _ ≤ _ := h
    _ = _ := by ring

lemma loss_H : (P.F2 - P.F1) * (P.H - P.c) * P.z0 + (P.F3 - P.F2) * (P.H - P.d) * P.z1
    + (1 - P.F3) * (P.H - 1) * P.z2 ≤ lam * P.H := by
  have h := ineq_one P.a_nonneg P.a_lt P.b_nonneg P.b_lt P.g_nonneg P.g_lt P.x_nonneg P.x_le
  unfold Hs at h
  have e : pp P.a P.b P.g * P.x * (P.a * Z0 P.a P.b P.g P.x + P.b * Z1 P.a P.b P.g P.x
      + P.g * Z2 P.a P.b P.g P.x) = pp P.a P.b P.g * P.x * P.a * P.z0
      + pp P.a P.b P.g * P.x * P.b * P.z1 + pp P.a P.b P.g * P.x * P.g * P.z2 := by
    simp only [z0, z1, z2]; ring
  rw [e, P.px_a, P.px_b, P.px_g] at h
  refine P.scale ?_
  calc _ = (P.F2 - P.F1) * (P.H - P.c) / P.H * P.z0 + (P.F3 - P.F2) * (P.H - P.d) / P.H * P.z1
      + (1 - P.F3) * (P.H - 1) / P.H * P.z2 := by ring
    _ ≤ _ := h
    _ = _ := by field_simp [P.hH0.ne']

lemma z0_nonneg : 0 ≤ P.z0 := Z0_nonneg
lemma z0_le_z1 : P.z0 ≤ P.z1 :=
  Z0_le_Z1 P.a_nonneg P.a_lt.le P.b_nonneg P.b_lt.le P.g_nonneg P.g_lt.le P.x_nonneg P.x_le
lemma z1_le_z2 : P.z1 ≤ P.z2 :=
  Z1_le_Z2 P.a_nonneg P.a_lt.le P.b_nonneg P.b_lt.le P.g_nonneg P.g_lt.le P.x_nonneg P.x_le
lemma z2_le_one : P.z2 ≤ 1 :=
  Z2_le_one P.a_nonneg P.a_lt P.b_nonneg P.b_lt P.g_nonneg P.g_lt P.x_nonneg P.x_le

/-! ## Averaging over the four reserves -/

variable (π : Fin 4 → ℝ)

/-- Guaranteed welfare (times weights) at the four reserves. -/
def Φ0 : ℝ := π 0 * (P.M + P.F1 * P.w) + π 1 * (P.M + P.F1 * P.c)
  + π 2 * (P.F1 * P.d + (P.F2 - P.F1) * P.c + (P.F3 - P.F2) * P.d + (1 - P.F3))
  + π 3 * (P.F1 * P.H + (P.F2 - P.F1) * P.c + (P.F3 - P.F2) * P.d + (1 - P.F3))
def Φ1 : ℝ := π 0 * P.M + π 1 * (P.M + P.F1 * P.c) + π 2 * (P.M + P.Ed)
  + π 3 * (P.F2 * P.H + (P.F3 - P.F2) * P.d + (1 - P.F3))
def Φ2 : ℝ := π 0 * P.M + π 1 * P.M + π 2 * (P.M + P.Ed) + π 3 * (P.F3 * P.H + (1 - P.F3))
def Φ3 : ℝ := π 0 * P.M + π 1 * P.M + π 2 * P.M + π 3 * P.H

/-- Weighted first-best welfare. -/
def B : ℝ := π 0 * (P.M + P.F1 * P.w) + π 1 * (P.M + P.F1 * P.c) + π 2 * (P.M + P.Ed)
  + π 3 * P.H

lemma mix (hπ : ∀ i, 0 ≤ π i) :
    rho * P.B π ≤ P.z0 * P.Φ0 π + (P.z1 - P.z0) * P.Φ1 π + (P.z2 - P.z1) * P.Φ2 π
      + (1 - P.z2) * P.Φ3 π := by
  have key : P.z0 * P.Φ0 π + (P.z1 - P.z0) * P.Φ1 π + (P.z2 - P.z1) * P.Φ2 π
      + (1 - P.z2) * P.Φ3 π - rho * P.B π
      = π 0 * (lam * (P.M + P.F1 * P.w) - P.F1 * P.w * (1 - P.z0))
      + π 1 * (lam * (P.M + P.F1 * P.c) - P.F1 * P.c * (1 - P.z1))
      + π 2 * (lam * (P.M + P.Ed) - ((P.F2 - P.F1) * (P.d - P.c) * P.z0 + P.Ed * (1 - P.z2)))
      + π 3 * (lam * P.H - ((P.F2 - P.F1) * (P.H - P.c) * P.z0
          + (P.F3 - P.F2) * (P.H - P.d) * P.z1 + (1 - P.F3) * (P.H - 1) * P.z2)) := by
    rw [rho_eq]; simp only [Φ0, Φ1, Φ2, Φ3, B, M, Ed]; ring
  have h0 := mul_nonneg (hπ 0) (sub_nonneg.mpr P.loss_w)
  have h1 := mul_nonneg (hπ 1) (sub_nonneg.mpr P.loss_c)
  have h2 := mul_nonneg (hπ 2) (sub_nonneg.mpr P.loss_d')
  have h3 := mul_nonneg (hπ 3) (sub_nonneg.mpr P.loss_H)
  linarith

end Par

/-- Some term of a convex combination is at least the combination. -/
lemma avg4 {q0 q1 q2 q3 u0 u1 u2 u3 T : ℝ} (h0 : 0 ≤ q0) (h1 : 0 ≤ q1) (h2 : 0 ≤ q2)
    (h3 : 0 ≤ q3) (hs : q0 + q1 + q2 + q3 = 1) (h : T ≤ q0 * u0 + q1 * u1 + q2 * u2 + q3 * u3) :
    T ≤ u0 ∨ T ≤ u1 ∨ T ≤ u2 ∨ T ≤ u3 := by
  set X := max (max u0 u1) (max u2 u3)
  have e0 : q0 * u0 ≤ q0 * X := mul_le_mul_of_nonneg_left
    ((le_max_left _ _).trans (le_max_left _ _)) h0
  have e1 : q1 * u1 ≤ q1 * X := mul_le_mul_of_nonneg_left
    ((le_max_right _ _).trans (le_max_left _ _)) h1
  have e2 : q2 * u2 ≤ q2 * X := mul_le_mul_of_nonneg_left
    ((le_max_left _ _).trans (le_max_right _ _)) h2
  have e3 : q3 * u3 ≤ q3 * X := mul_le_mul_of_nonneg_left
    ((le_max_right _ _).trans (le_max_right _ _)) h3
  have eX : q0 * X + q1 * X + q2 * X + q3 * X = X := by
    rw [← add_mul, ← add_mul, ← add_mul, hs, one_mul]
  have hX0 : T ≤ X := by linarith
  have hX : T ≤ max (max u0 u1) (max u2 u3) := hX0
  rcases max_choice (max u0 u1) (max u2 u3) with hm | hm <;> rw [hm] at hX
  · rcases max_choice u0 u1 with h' | h' <;> rw [h'] at hX
    · exact Or.inl hX
    · exact Or.inr (Or.inl hX)
  · rcases max_choice u2 u3 with h' | h' <;> rw [h'] at hX
    · exact Or.inr (Or.inr (Or.inl hX))
    · exact Or.inr (Or.inr (Or.inr hX))

namespace Par
variable (P : Par) (π : Fin 4 → ℝ)

/-- Total welfare (real-valued, weighted) of a selection. -/
def tot (σ : ℝ → Option ℝ) : ℝ :=
  π 0 * P.seller.welfare P.w (σ P.w) + π 1 * P.seller.welfare P.c (σ P.c)
    + π 2 * P.seller.welfare P.d (σ P.d) + π 3 * P.seller.welfare P.H (σ P.H)

/-- The four reserves `0, (t+c)/2, (c+d)/2, (d+1)/2`. -/
def R1 : ℝ := (P.t + P.c) / 2
def R2 : ℝ := (P.c + P.d) / 2
def R3 : ℝ := (P.d + 1) / 2

variable {P π}

lemma tot_ge0 (hπ : ∀ i, 0 ≤ π i) {σ : ℝ → Option ℝ}
    (hσ : ∀ v, BestResponse P.seller 0 v (σ v)) : P.Φ0 π ≤ P.tot π σ := by
  have a0 := mul_le_mul_of_nonneg_left (P.wel_w0 (hσ _)) (hπ 0)
  have a1 := mul_le_mul_of_nonneg_left (P.wel_c_low le_rfl P.hc0 (hσ _)) (hπ 1)
  have a2 := mul_le_mul_of_nonneg_left (P.wel_d_low le_rfl P.hd0 (hσ _)) (hπ 2)
  have a3 := mul_le_mul_of_nonneg_left (P.wel_H0 le_rfl zero_le_one (hσ _)) (hπ 3)
  unfold Φ0 tot; linarith

lemma tot_ge1 (hπ : ∀ i, 0 ≤ π i) {σ : ℝ → Option ℝ}
    (hσ : ∀ v, BestResponse P.seller P.R1 v (σ v)) : P.Φ1 π ≤ P.tot π σ := by
  have ht := P.t_lt_c; have hw := P.w_lt_t
  have hR : 0 ≤ P.R1 := by unfold R1; linarith [P.hw]
  have a0 := mul_le_mul_of_nonneg_left (P.wel_ge_M hR (hσ P.w)) (hπ 0)
  have a1 := mul_le_mul_of_nonneg_left (P.wel_c_low hR (by unfold R1; linarith) (hσ _)) (hπ 1)
  have a2 := mul_le_mul_of_nonneg_left
    (P.wel_d_mid (by unfold R1; linarith) (by unfold R1; linarith [P.hcd]) (hσ _)) (hπ 2)
  have a3 := mul_le_mul_of_nonneg_left
    (P.wel_H1 (by unfold R1; linarith) (by unfold R1; linarith [P.hcd, P.hd1]) (hσ _)) (hπ 3)
  have e : P.F1 * P.H + (P.F2 - P.F1) * P.H + (P.F3 - P.F2) * P.d + (1 - P.F3)
    = P.F2 * P.H + (P.F3 - P.F2) * P.d + (1 - P.F3) := by ring
  unfold Φ1 tot; linarith

lemma tot_ge2 (hπ : ∀ i, 0 ≤ π i) {σ : ℝ → Option ℝ}
    (hσ : ∀ v, BestResponse P.seller P.R2 v (σ v)) : P.Φ2 π ≤ P.tot π σ := by
  have ht := P.t_lt_c
  have hR : 0 ≤ P.R2 := by unfold R2; linarith [P.hc0, P.hd0]
  have a0 := mul_le_mul_of_nonneg_left (P.wel_ge_M hR (hσ P.w)) (hπ 0)
  have a1 := mul_le_mul_of_nonneg_left (P.wel_ge_M hR (hσ P.c)) (hπ 1)
  have a2 := mul_le_mul_of_nonneg_left
    (P.wel_d_mid (by unfold R2; linarith [P.hcd]) (by unfold R2; linarith [P.hcd]) (hσ _)) (hπ 2)
  have a3 := mul_le_mul_of_nonneg_left
    (P.wel_H2 (by unfold R2; linarith [P.hcd]) (by unfold R2; linarith [P.hcd, P.hd1]) (hσ _))
    (hπ 3)
  unfold Φ2 tot; linarith

lemma tot_ge3 (hπ : ∀ i, 0 ≤ π i) {σ : ℝ → Option ℝ}
    (hσ : ∀ v, BestResponse P.seller P.R3 v (σ v)) : P.Φ3 π ≤ P.tot π σ := by
  have hR : 0 ≤ P.R3 := by unfold R3; linarith [P.hd0]
  have a0 := mul_le_mul_of_nonneg_left (P.wel_ge_M hR (hσ P.w)) (hπ 0)
  have a1 := mul_le_mul_of_nonneg_left (P.wel_ge_M hR (hσ P.c)) (hπ 1)
  have a2 := mul_le_mul_of_nonneg_left (P.wel_ge_M hR (hσ P.d)) (hπ 2)
  have a3 := mul_le_mul_of_nonneg_left
    (P.wel_H3 (by unfold R3; linarith [P.hd1]) (by unfold R3; linarith [P.hd1]) (hσ _)) (hπ 3)
  unfold Φ3 tot; linarith

/-- **A deterministic reserve achieving `419/500` (real-valued form).** -/
theorem exists_reserve (hπ : ∀ i, 0 ≤ π i) :
    ∃ R, 0 ≤ R ∧ ∀ σ : ℝ → Option ℝ, (∀ v, BestResponse P.seller R v (σ v)) →
      rho * P.B π ≤ P.tot π σ := by
  have hm := P.mix π hπ
  have hz0 := P.z0_nonneg; have h01 := P.z0_le_z1; have h12 := P.z1_le_z2
  have h2 := P.z2_le_one
  have ht := P.t_lt_c; have hw := P.w_lt_t
  rcases avg4 hz0 (sub_nonneg.mpr h01) (sub_nonneg.mpr h12) (sub_nonneg.mpr h2) (by ring) hm
    with h | h | h | h
  · exact ⟨0, le_rfl, fun σ hσ => h.trans (tot_ge0 hπ hσ)⟩
  · exact ⟨P.R1, by unfold R1; linarith [P.hw], fun σ hσ => h.trans (tot_ge1 hπ hσ)⟩
  · exact ⟨P.R2, by unfold R2; linarith [P.hc0, P.hd0], fun σ hσ => h.trans (tot_ge2 hπ hσ)⟩
  · exact ⟨P.R3, by unfold R3; linarith [P.hd0], fun σ hσ => h.trans (tot_ge3 hπ hσ)⟩

end Par

/-! ## The buyer measure, the family value and the separation -/

namespace Par
variable (P : Par)

/-- The four buyer values `w, c, d, H`. -/
def vals : Fin 4 → ℝ := ![P.w, P.c, P.d, P.H]

lemma vals_nonneg (i : Fin 4) : 0 ≤ P.vals i := by
  fin_cases i <;> simp [vals]
  · exact P.hw
  · exact P.hc0.le
  · exact P.hd0.le
  · exact P.hH0.le

/-- The buyer with weight `π i` on the value `vals i`. -/
def buyer (π : Fin 4 → ℝ) : Measure ℝ :=
  ∑ i, ENNReal.ofReal (π i) • Measure.dirac (P.vals i)

lemma lint (π : Fin 4 → ℝ) (F : ℝ → ℝ≥0∞) :
    ∫⁻ v, F v ∂(P.buyer π) = ∑ i, ENNReal.ofReal (π i) * F (P.vals i) := by
  simp [buyer, lintegral_finset_sum_measure, lintegral_smul_measure, lintegral_dirac]

lemma lint_real {π : Fin 4 → ℝ} (hπ : ∀ i, 0 ≤ π i) (G : ℝ → ℝ)
    (hG : ∀ i, 0 ≤ G (P.vals i)) :
    ∫⁻ v, ENNReal.ofReal (G v) ∂(P.buyer π) = ENNReal.ofReal (∑ i, π i * G (P.vals i)) := by
  rw [lint, ENNReal.ofReal_sum_of_nonneg (fun i _ => mul_nonneg (hπ i) (hG i))]
  simp_rw [ENNReal.ofReal_mul (hπ _)]

lemma Wel_eq {π : Fin 4 → ℝ} (hπ : ∀ i, 0 ≤ π i) (σ : ℝ → Option ℝ) :
    Wel P.seller (P.buyer π) σ = ENNReal.ofReal (P.tot π σ) := by
  unfold Wel
  rw [P.lint_real hπ (fun v => P.seller.welfare v (σ v))
    (fun i => P.seller.welfare_nonneg (P.vals_nonneg i) _)]
  simp [Fin.sum_univ_four, vals, tot]

lemma Wfb_eq {π : Fin 4 → ℝ} (hπ : ∀ i, 0 ≤ π i) :
    Wfb P.seller (P.buyer π) = ENNReal.ofReal (P.B π) := by
  unfold Wfb
  rw [P.lint_real hπ (fun v => P.seller.firstBest v)
    (fun i => P.seller.firstBest_nonneg (P.vals_nonneg i))]
  simp [Fin.sum_univ_four, vals, B, fb_w, fb_c, fb_d, fb_H]

lemma M_pos : 0 < P.M := by
  unfold M
  have := mul_nonneg P.f2_nonneg P.hc0.le
  have := mul_nonneg P.f3_nonneg P.hd0.le
  linarith [P.f4_pos]

lemma B_pos {π : Fin 4 → ℝ} (hπ : ∀ i, 0 ≤ π i) (hs : ∑ i, π i = 1) : 0 < P.B π := by
  rw [Fin.sum_univ_four] at hs
  have hM := P.M_pos
  have e0 := mul_nonneg (hπ 0) (mul_nonneg P.F1_pos.le P.hw)
  have e1 := mul_nonneg (hπ 1) (mul_nonneg P.F1_pos.le P.hc0.le)
  have e2 := mul_nonneg (hπ 2) P.Ed_pos.le
  have e3 := mul_nonneg (hπ 3) (show 0 ≤ P.H - P.M by
    unfold M
    have := P.F1_lt_F2; have := P.F2_lt_F3; have := P.F3_lt_one; have := P.F1_pos
    nlinarith [P.hcd, P.hd1, P.hH, P.hc0])
  have : P.M ≤ P.B π := by
    unfold B
    nlinarith [hπ 0, hπ 1, hπ 2, hπ 3]
  linarith

/-- Each family member with probability weights is an admissible instance of the general
four-cost problem (`guarantee 4`). -/
lemma buyer_admissible {π : Fin 4 → ℝ} (hπ : ∀ i, 0 ≤ π i) (hs : ∑ i, π i = 1) :
    Bellam3.IsBuyer (P.buyer π) ∧ 0 < Wfb P.seller (P.buyer π) := by
  refine ⟨⟨⟨?_⟩, ?_, ?_⟩, ?_⟩
  · rw [← lintegral_one, ← ENNReal.ofReal_one]
    have := P.lint_real hπ (fun _ => 1) (fun _ => zero_le_one)
    simp only [mul_one, hs] at this
    simpa using this
  · rw [← lintegral_indicator_one measurableSet_Iio, P.lint]
    refine Finset.sum_eq_zero (fun i _ => ?_)
    rw [Set.indicator_of_notMem (by simpa using P.vals_nonneg i), mul_zero]
  · have := P.lint_real hπ (fun v => v) P.vals_nonneg
    rw [this]; exact ENNReal.ofReal_lt_top
  · rw [P.Wfb_eq hπ, ENNReal.ofReal_pos]; exact P.B_pos hπ hs

/-- **Family lower bound.** For every parameter and every buyer weight vector there is a
reserve `R ≥ 0` at which every best-response selection (in particular the adverse one)
achieves welfare at least `419/500` of first best. -/
theorem family_lower {π : Fin 4 → ℝ} (hπ : ∀ i, 0 ≤ π i) :
    ∃ R, 0 ≤ R ∧ ∀ σ : ℝ → Option ℝ, (∀ v, BestResponse P.seller R v (σ v)) →
      ENNReal.ofReal (419/500) * Wfb P.seller (P.buyer π) ≤ Wel P.seller (P.buyer π) σ := by
  obtain ⟨R, hR, h⟩ := P.exists_reserve hπ
  refine ⟨R, hR, fun σ hσ => ?_⟩
  rw [P.Wel_eq hπ, P.Wfb_eq hπ, ← ENNReal.ofReal_mul (by norm_num)]
  exact ENNReal.ofReal_le_ofReal (h σ hσ)

end Par

/-- The family value: the worst case over all parameters `0 ≤ w < c < d < 1 < H` and **all**
probability weights on the buyer values `w, c, d, H` of the best deterministic reserve, with
ties broken against welfare. Bellam's `ρ₄` uses particular (equalizing) weights, so it is at
least this value. -/
def famValue : ℝ≥0∞ :=
  ⨅ (P : Par) (π : Fin 4 → ℝ) (_ : ∀ i, 0 ≤ π i) (_ : ∑ i, π i = 1),
    ⨆ (R : ℝ) (_ : 0 ≤ R), ⨅ (σ : ℝ → Option ℝ) (_ : ∀ v, BestResponse P.seller R v (σ v)),
      Wel P.seller (P.buyer π) σ / Wfb P.seller (P.buyer π)

theorem famValue_ge : ENNReal.ofReal (419/500) ≤ famValue := by
  refine le_iInf fun P => le_iInf fun π => le_iInf fun hπ => le_iInf fun hs => ?_
  obtain ⟨R, hR, h⟩ := P.family_lower hπ
  have hpos := (P.buyer_admissible hπ hs).2
  have htop : Wfb P.seller (P.buyer π) ≠ ⊤ := by rw [P.Wfb_eq hπ]; exact ENNReal.ofReal_ne_top
  refine le_iSup₂_of_le R hR (le_iInf₂ fun σ hσ => ?_)
  rw [ENNReal.le_div_iff_mul_le (Or.inl hpos.ne') (Or.inl htop)]
  exact h σ hσ

/-- Every family instance is admissible, so the general guarantee is at most the family
value (`guarantee` ranges over a larger set of instances). -/
theorem guarantee_le_famValue : guarantee 4 ≤ famValue := by
  refine le_iInf fun P => le_iInf fun π => le_iInf fun hπ => le_iInf fun hs => ?_
  obtain ⟨hB, hpos⟩ := P.buyer_admissible hπ hs
  exact iInf_le_of_le P.seller (iInf_le_of_le (P.buyer π) (iInf_le_of_le hB
    (iInf_le_of_le hpos le_rfl)))

/-- **Strict separation at four costs.** The unrestricted four-cost guarantee is at most
`ρw < 419/500`, while the Appendix B family (any buyer weights) never drops below
`419/500`. -/
theorem separation :
    guarantee 4 ≤ ENNReal.ofReal W4.ρw ∧ ENNReal.ofReal W4.ρw < ENNReal.ofReal (419/500) ∧
      ENNReal.ofReal (419/500) ≤ famValue :=
  ⟨guarantee_four_le, (ENNReal.ofReal_lt_ofReal_iff (by norm_num)).mpr ρw_lt, famValue_ge⟩

theorem guarantee_lt_famValue : guarantee 4 < famValue :=
  lt_of_le_of_lt separation.1 (lt_of_lt_of_le separation.2.1 separation.2.2)

end BellamK.Fam
