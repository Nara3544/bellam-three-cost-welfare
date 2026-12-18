import Bern4Identity

/-!
# The randomized-reserve algebra of `four-cost/PROOF.md` §2 (normalized units)

Coordinates `a b g x` as in PROOF.md §1, with `p = pp a b g`, `W = WW x`, `C = CC a x`,
`D = DD a b x` and normalized mean cost `m = mm a b g x`. The reserve probabilities are
built from `nz m z = (ρ - λ m / z)⁺` (and `0` when `z ≤ 0`), where `λ = 81/500`,
`ρ = 419/500`. The main results are the high-type inequality (1) `Hs ≤ λ`, proved from
the certificate `Ppoly_nonneg` by the coefficient-dropping induction of PROOF.md, and
`Z₂ ≤ 1`.
-/

noncomputable section
namespace BellamK.P4

def lam : ℝ := 81/500
def rho : ℝ := 419/500

lemma rho_eq : rho = 1 - lam := by norm_num [rho, lam]

def nz (m z : ℝ) : ℝ := if 0 < z then max (rho - lam * m / z) 0 else 0

def Z0 (a b g x : ℝ) : ℝ := nz (mm a b g x) (pp a b g * WW x)
def Z1 (a b g x : ℝ) : ℝ := nz (mm a b g x) (pp a b g * CC a x)
def Z2 (a b g x : ℝ) : ℝ :=
  if 0 < pp a b g * DD a b x then
    max (rho - lam * mm a b g x / (pp a b g * DD a b x)
      + pp a b g * a * b * x / (pp a b g * DD a b x) * Z0 a b g x) 0
  else 0

/-- Left side of inequality (1), divided by nothing: `p x (a Z₀ + b Z₁ + g Z₂)`. -/
def Hs (a b g x : ℝ) : ℝ := pp a b g * x * (a * Z0 a b g x + b * Z1 a b g x + g * Z2 a b g x)

lemma nz_nonneg (m z : ℝ) : 0 ≤ nz m z := by
  unfold nz; split_ifs <;> simp

lemma nz_le_rho (m z : ℝ) (hm : 0 ≤ m) : nz m z ≤ rho := by
  unfold nz; split_ifs with h
  · refine max_le ?_ (by norm_num [rho])
    have : 0 ≤ lam * m / z := div_nonneg (mul_nonneg (by norm_num [lam]) hm) h.le
    linarith
  · norm_num [rho]

/-- Monotonicity of `nz` in the ratio `m / z`. -/
lemma nz_le {m z m' z' : ℝ} (h : 0 < z → 0 < z' ∧ m' / z' ≤ m / z) : nz m z ≤ nz m' z' := by
  by_cases hz : 0 < z
  · obtain ⟨hz', hr⟩ := h hz
    unfold nz
    rw [if_pos hz, if_pos hz']
    refine max_le_max ?_ le_rfl
    have : lam * m' / z' ≤ lam * m / z := by
      rw [mul_div_assoc, mul_div_assoc]
      exact mul_le_mul_of_nonneg_left hr (by norm_num [lam])
    linarith
  · have : nz m z = 0 := by unfold nz; rw [if_neg hz]
    rw [this]; exact nz_nonneg _ _

lemma nz_mono {m z m' z' : ℝ} (hm' : 0 ≤ m') (hmm : m' ≤ m) (hzz : z ≤ z') :
    nz m z ≤ nz m' z' := by
  refine nz_le (fun hz => ⟨lt_of_lt_of_le hz hzz, ?_⟩)
  calc m' / z' ≤ m' / z := div_le_div_of_nonneg_left hm' hz hzz
    _ ≤ m / z := div_le_div_of_nonneg_right hmm hz.le

/-- Loss bound for a type that trades every positive gain with probability `nz m z`. -/
lemma loss_nz {m z : ℝ} (hm : 0 ≤ m) (hz : 0 ≤ z) : z * (1 - nz m z) ≤ lam * (m + z) := by
  unfold nz
  split_ifs with h
  · rcases le_total (rho - lam * m / z) 0 with h' | h'
    · rw [max_eq_right h']
      have e : lam * m / z * z = lam * m := by field_simp
      have : rho * z ≤ lam * m / z * z := by nlinarith
      rw [rho_eq] at this; nlinarith
    · rw [max_eq_left h']
      have e : lam * m / z * z = lam * m := by field_simp
      rw [rho_eq]; nlinarith
  · have : z = 0 := le_antisymm (not_lt.mp h) hz
    subst this; simp; exact mul_nonneg (by norm_num [lam]) hm

/-! ## Coordinates -/

section coords
variable {a b g x : ℝ}

lemma mm_eq (a b g x : ℝ) : mm a b g x =
    a * ((1-b)*(1-g)) * CC a x + b * (1-g) * (CC a x + (1-a)*b*x) + g * (1 - pp a b g * x) := by
  simp only [mm, pp, CC]; ring

lemma pp_pos (ha : a < 1) (hb : b < 1) (hg : g < 1) : 0 < pp a b g := by
  unfold pp; have := sub_pos.mpr ha; have := sub_pos.mpr hb; have := sub_pos.mpr hg; positivity

lemma pp_nonneg (ha' : a ≤ 1) (hb' : b ≤ 1) (hg' : g ≤ 1) : 0 ≤ pp a b g := by
  unfold pp
  exact mul_nonneg (mul_nonneg (sub_nonneg.mpr ha') (sub_nonneg.mpr hb')) (sub_nonneg.mpr hg')

lemma pp_le_one (ha : 0 ≤ a) (ha' : a ≤ 1) (hb : 0 ≤ b) (hb' : b ≤ 1) (hg : 0 ≤ g)
    (hg' : g ≤ 1) : pp a b g ≤ 1 := by
  unfold pp
  have h1 : (1-a)*(1-b) ≤ 1 := by nlinarith
  nlinarith [mul_nonneg (sub_nonneg.mpr ha') (sub_nonneg.mpr hb')]

lemma CC_nonneg (ha : 0 ≤ a) (hx' : x ≤ 1) (hx : 0 ≤ x) : 0 ≤ CC a x := by
  unfold CC; nlinarith

lemma mm_nonneg (ha : 0 ≤ a) (ha' : a ≤ 1) (hb : 0 ≤ b) (hb' : b ≤ 1) (hg : 0 ≤ g)
    (hg' : g ≤ 1) (hx : 0 ≤ x) (hx' : x ≤ 1) : 0 ≤ mm a b g x := by
  rw [mm_eq]
  have hC := CC_nonneg ha hx' hx
  have hp := pp_le_one ha ha' hb hb' hg hg'
  have hp0 := pp_nonneg ha' hb' hg'
  have h1 : 0 ≤ 1 - pp a b g * x := by nlinarith
  have h2 : 0 ≤ (1-b)*(1-g) := mul_nonneg (sub_nonneg.mpr hb') (sub_nonneg.mpr hg')
  have h3 : 0 ≤ CC a x + (1-a)*b*x := by
    have := mul_nonneg (mul_nonneg (sub_nonneg.mpr ha') hb) hx; linarith
  have := mul_nonneg (mul_nonneg ha h2) hC
  have := mul_nonneg (mul_nonneg hb (sub_nonneg.mpr hg')) h3
  have := mul_nonneg hg h1
  linarith

end coords

/-! ## Inequality (1) when all three positive parts are active -/

lemma key_identity {a b g x : ℝ} (hp : pp a b g ≠ 0) (hW : WW x ≠ 0) (hC : CC a x ≠ 0)
    (hD : DD a b x ≠ 0) :
    (lam - pp a b g * x * (a * (rho - lam * mm a b g x / (pp a b g * WW x))
      + b * (rho - lam * mm a b g x / (pp a b g * CC a x))
      + g * (rho - lam * mm a b g x / (pp a b g * DD a b x)
        + pp a b g * a * b * x / (pp a b g * DD a b x)
          * (rho - lam * mm a b g x / (pp a b g * WW x))))) * (500 * WW x * CC a x * DD a b x)
    = Ppoly a b g x := by
  have e : mm a b g x = 1 - pp a b g - pp a b g * x * (a+b+g) := rfl
  have eW : WW x = 1 - x := rfl
  have eC : CC a x = 1 - x + a*x := rfl
  have eD : DD a b x = 1 - x + a*x + b*x := rfl
  have eD' : DD a b x = CC a x + b * x := by rw [eD, eC]
  unfold Ppoly
  rw [e]
  field_simp
  rw [eD', eC, eW]
  simp only [lam, rho]
  ring

section active
variable {a b g x : ℝ}

lemma active (ha : 0 ≤ a) (ha' : a ≤ 1) (hb : 0 ≤ b) (hb' : b ≤ 1) (hg : 0 ≤ g)
    (hg' : g ≤ 1) (hx : 0 ≤ x) (hx' : x ≤ 1) (hp : 0 < pp a b g)
    (hW : 0 < pp a b g * WW x) (hr : 0 < rho - lam * mm a b g x / (pp a b g * WW x)) :
    Hs a b g x ≤ lam := by
  have hm := mm_nonneg ha ha' hb hb' hg hg' hx hx'
  have hW' : 0 < WW x := pos_of_mul_pos_right hW hp.le
  have hCW : WW x ≤ CC a x := by unfold WW CC; nlinarith
  have hDC : CC a x ≤ DD a b x := by unfold CC DD; nlinarith
  have hC : 0 < CC a x := lt_of_lt_of_le hW' hCW
  have hD : 0 < DD a b x := lt_of_lt_of_le hC hDC
  have hpC : 0 < pp a b g * CC a x := mul_pos hp hC
  have hpD : 0 < pp a b g * DD a b x := mul_pos hp hD
  have q1 : mm a b g x / (pp a b g * CC a x) ≤ mm a b g x / (pp a b g * WW x) :=
    div_le_div_of_nonneg_left hm hW (mul_le_mul_of_nonneg_left hCW hp.le)
  have q2 : mm a b g x / (pp a b g * DD a b x) ≤ mm a b g x / (pp a b g * WW x) :=
    div_le_div_of_nonneg_left hm hW (mul_le_mul_of_nonneg_left (hCW.trans hDC) hp.le)
  have hl : (0:ℝ) < lam := by norm_num [lam]
  have r1 : 0 < rho - lam * mm a b g x / (pp a b g * CC a x) := by
    rw [mul_div_assoc] at hr ⊢; nlinarith
  have hex : 0 ≤ pp a b g * a * b * x / (pp a b g * DD a b x)
      * (rho - lam * mm a b g x / (pp a b g * WW x)) :=
    mul_nonneg (div_nonneg (by positivity) hpD.le) hr.le
  have r2 : 0 < rho - lam * mm a b g x / (pp a b g * DD a b x)
      + pp a b g * a * b * x / (pp a b g * DD a b x)
        * (rho - lam * mm a b g x / (pp a b g * WW x)) := by
    have : 0 < rho - lam * mm a b g x / (pp a b g * DD a b x) := by
      rw [mul_div_assoc] at hr ⊢; nlinarith
    linarith
  have z0 : Z0 a b g x = rho - lam * mm a b g x / (pp a b g * WW x) := by
    unfold Z0 nz; rw [if_pos hW, max_eq_left hr.le]
  have z1 : Z1 a b g x = rho - lam * mm a b g x / (pp a b g * CC a x) := by
    unfold Z1 nz; rw [if_pos hpC, max_eq_left r1.le]
  have z2 : Z2 a b g x = rho - lam * mm a b g x / (pp a b g * DD a b x)
      + pp a b g * a * b * x / (pp a b g * DD a b x)
        * (rho - lam * mm a b g x / (pp a b g * WW x)) := by
    unfold Z2; rw [if_pos hpD, z0, max_eq_left r2.le]
  have hk := key_identity hp.ne' hW'.ne' hC.ne' hD.ne'
  have hP := Ppoly_nonneg ha ha' hb hb' hg hg' hx hx'
  have hpos : 0 < 500 * WW x * CC a x * DD a b x := by positivity
  unfold Hs
  rw [z0, z1, z2]
  rw [← hk] at hP
  have := nonneg_of_mul_nonneg_left hP hpos
  linarith

end active

/-! ## Dropping the first coefficient when `Z₀ = 0` -/

section reduce
variable {a b g x : ℝ}

lemma Z0_cases (a b g x : ℝ) : Z0 a b g x = 0 ∨
    (0 < pp a b g * WW x ∧ 0 < rho - lam * mm a b g x / (pp a b g * WW x)) := by
  unfold Z0 nz
  by_cases h : 0 < pp a b g * WW x
  · rw [if_pos h]
    rcases le_or_gt (rho - lam * mm a b g x / (pp a b g * WW x)) 0 with h' | h'
    · left; exact max_eq_right h'
    · right; exact ⟨h, h'⟩
  · left; rw [if_neg h]

lemma Z2_of_Z0 (h : Z0 a b g x = 0) : Z2 a b g x = nz (mm a b g x) (pp a b g * DD a b x) := by
  unfold Z2 nz; rw [h, mul_zero, add_zero]

lemma gap_m (a b g x : ℝ) :
    mm a b g x - mm b g 0 ((1-a)*x) = a * pp b g 0 * CC a x := by
  simp only [mm, pp, CC]; ring
lemma gap_0 (a b g x : ℝ) :
    pp b g 0 * WW ((1-a)*x) - pp a b g * CC a x = a * pp b g 0 * CC a x := by
  simp only [pp, WW, CC]; ring
lemma gap_1 (a b g x : ℝ) :
    pp b g 0 * CC b ((1-a)*x) - pp a b g * DD a b x = a * pp b g 0 * CC a x := by
  simp only [pp, CC, DD]; ring
lemma px_eq (a b g x : ℝ) : pp b g 0 * ((1-a)*x) = pp a b g * x := by
  simp only [pp]; ring

lemma step (ha : 0 ≤ a) (ha1 : a < 1) (hb : 0 ≤ b) (hb1 : b < 1) (hg : 0 ≤ g) (hg1 : g < 1)
    (hx : 0 ≤ x) (hx' : x ≤ 1) (hrest : Hs b g 0 ((1-a)*x) ≤ lam) : Hs a b g x ≤ lam := by
  rcases Z0_cases a b g x with h0 | ⟨hW, hr⟩
  · have hx2 : 0 ≤ (1-a)*x := mul_nonneg (by linarith) hx
    have hx2' : (1-a)*x ≤ 1 := by nlinarith
    have hm' := mm_nonneg hb hb1.le hg hg1.le le_rfl zero_le_one hx2 hx2'
    have hgap : 0 ≤ a * pp b g 0 * CC a x :=
      mul_nonneg (mul_nonneg ha (pp_nonneg hb1.le hg1.le zero_le_one)) (CC_nonneg ha hx' hx)
    have e1 : Z1 a b g x ≤ Z0 b g 0 ((1-a)*x) := by
      unfold Z1 Z0
      exact nz_mono hm' (by linarith [gap_m a b g x]) (by linarith [gap_0 a b g x])
    have e2 : Z2 a b g x ≤ Z1 b g 0 ((1-a)*x) := by
      rw [Z2_of_Z0 h0]; unfold Z1
      exact nz_mono hm' (by linarith [gap_m a b g x]) (by linarith [gap_1 a b g x])
    have hpx : 0 ≤ pp a b g * x := mul_nonneg (pp_nonneg ha1.le hb1.le hg1.le) hx
    refine le_trans ?_ hrest
    unfold Hs
    rw [h0, px_eq]
    have : b * Z1 a b g x + g * Z2 a b g x ≤ b * Z0 b g 0 ((1-a)*x) + g * Z1 b g 0 ((1-a)*x) :=
      add_le_add (mul_le_mul_of_nonneg_left e1 hb) (mul_le_mul_of_nonneg_left e2 hg)
    nlinarith
  · exact active ha ha1.le hb hb1.le hg hg1.le hx hx' (pp_pos ha1 hb1 hg1) hW hr

lemma Hs_zero (y : ℝ) : Hs 0 0 0 y = 0 := by simp [Hs]

/-- Inequality (1) of PROOF.md: `p x (a Z₀ + b Z₁ + g Z₂) ≤ λ` on `[0,1)³ × [0,1]`. -/
theorem ineq_one (ha : 0 ≤ a) (ha1 : a < 1) (hb : 0 ≤ b) (hb1 : b < 1) (hg : 0 ≤ g)
    (hg1 : g < 1) (hx : 0 ≤ x) (hx' : x ≤ 1) : Hs a b g x ≤ lam := by
  have hl : (0:ℝ) ≤ lam := by norm_num [lam]
  have r1 : ∀ u y : ℝ, 0 ≤ u → u < 1 → 0 ≤ y → y ≤ 1 → Hs u 0 0 y ≤ lam := by
    intro u y hu hu1 hy hy'
    exact step hu hu1 le_rfl zero_lt_one le_rfl zero_lt_one hy hy' (by rw [Hs_zero]; exact hl)
  have r2 : ∀ u v y : ℝ, 0 ≤ u → u < 1 → 0 ≤ v → v < 1 → 0 ≤ y → y ≤ 1 → Hs u v 0 y ≤ lam := by
    intro u v y hu hu1 hv hv1 hy hy'
    exact step hu hu1 hv hv1 le_rfl zero_lt_one hy hy'
      (r1 v _ hv hv1 (mul_nonneg (by linarith) hy) (by nlinarith))
  exact step ha ha1 hb hb1 hg hg1 hx hx'
    (r2 b g _ hb hb1 hg hg1 (mul_nonneg (by linarith) hx) (by nlinarith))

end reduce

/-! ## The probabilities are ordered and `Z₂ ≤ 1` -/

section order
variable {a b g x : ℝ}

lemma Z0_nonneg : 0 ≤ Z0 a b g x := nz_nonneg _ _

lemma Z0_le_Z1 (ha : 0 ≤ a) (ha' : a ≤ 1) (hb : 0 ≤ b) (hb' : b ≤ 1) (hg : 0 ≤ g)
    (hg' : g ≤ 1) (hx : 0 ≤ x) (hx' : x ≤ 1) : Z0 a b g x ≤ Z1 a b g x := by
  unfold Z0 Z1
  refine nz_mono (mm_nonneg ha ha' hb hb' hg hg' hx hx') le_rfl ?_
  exact mul_le_mul_of_nonneg_left (by unfold WW CC; nlinarith) (pp_nonneg ha' hb' hg')

lemma nz_le_Z2 (ha : 0 ≤ a) (hb : 0 ≤ b) (hx : 0 ≤ x) (ha' : a ≤ 1) (hb' : b ≤ 1)
    (hg' : g ≤ 1) : nz (mm a b g x) (pp a b g * DD a b x) ≤ Z2 a b g x := by
  unfold nz Z2
  split_ifs with h
  · refine max_le_max ?_ le_rfl
    have : 0 ≤ pp a b g * a * b * x / (pp a b g * DD a b x) * Z0 a b g x :=
      mul_nonneg (div_nonneg (by have := pp_nonneg ha' hb' hg'; positivity) h.le) Z0_nonneg
    linarith
  · exact le_rfl

lemma Z1_le_Z2 (ha : 0 ≤ a) (ha' : a ≤ 1) (hb : 0 ≤ b) (hb' : b ≤ 1) (hg : 0 ≤ g)
    (hg' : g ≤ 1) (hx : 0 ≤ x) (hx' : x ≤ 1) : Z1 a b g x ≤ Z2 a b g x := by
  refine le_trans ?_ (nz_le_Z2 ha hb hx ha' hb' hg')
  unfold Z1
  refine nz_mono (mm_nonneg ha ha' hb hb' hg hg' hx hx') le_rfl ?_
  exact mul_le_mul_of_nonneg_left (by unfold CC DD; nlinarith) (pp_nonneg ha' hb' hg')

set_option maxHeartbeats 1000000 in
/-- PROOF.md, consequence of (2): `p a b x Z₀ ≤ λ (m + p D)`. -/
lemma shade_bound (ha : 0 ≤ a) (ha1 : a < 1) (hb : 0 ≤ b) (hb1 : b < 1) (hg : 0 ≤ g)
    (hg1 : g < 1) (hx : 0 ≤ x) (hx' : x ≤ 1) :
    pp a b g * a * b * x * Z0 a b g x ≤ lam * (mm a b g x + pp a b g * DD a b x) := by
  have hl : (0:ℝ) < lam := by norm_num [lam]
  have hm := mm_nonneg ha ha1.le hb hb1.le hg hg1.le hx hx'
  have hp := pp_pos ha1 hb1 hg1
  have hD : 0 ≤ DD a b x := by unfold DD; nlinarith
  rcases Z0_cases a b g x with h0 | ⟨hW, hr⟩
  · rw [h0, mul_zero]; have := mul_nonneg hp.le hD; nlinarith
  set p' := pp b g 0 with hp'
  set C := CC a x with hCdef
  set J := C + (1-a)*b*x with hJ
  set t := C - a*b*x with ht
  have hp'pos : 0 < p' := pp_pos hb1 hg1 zero_lt_one
  have epp : pp a b g = (1-a) * p' := by simp only [hp', pp]; ring
  have hW' : 0 < WW x := pos_of_mul_pos_right hW hp.le
  have htW : WW x ≤ t := by simp only [ht, hCdef, WW, CC]; nlinarith [mul_nonneg ha (mul_nonneg (sub_nonneg.mpr hb1.le) hx)]
  have htpos : 0 < t := lt_of_lt_of_le hW' htW
  have hJt : t ≤ J := by simp only [hJ, ht]; nlinarith [mul_nonneg hb hx]
  have hJpos : 0 < J := lt_of_lt_of_le htpos hJt
  set x2 := b * x / J with hx2
  have hx2J : x2 * J = b * x := by rw [hx2]; field_simp
  have hx2n : 0 ≤ x2 := div_nonneg (mul_nonneg hb hx) hJpos.le
  have hx2l : x2 ≤ 1 := by
    rw [hx2, div_le_one hJpos]; simp only [hJ, hCdef, CC] at *; nlinarith [mul_nonneg ha (mul_nonneg hb hx)]
  -- inequality (1) for the two-cost state `(a, 0, 0, x2)`
  have h1 := ineq_one ha ha1 le_rfl zero_lt_one le_rfl zero_lt_one hx2n hx2l
  have eH : Hs a 0 0 x2 = (1-a) * x2 * (a * Z0 a 0 0 x2) := by simp [Hs, pp]
  -- comparison `Z₀ ≤ Z₀(a,0,0,x2)` through the ratio `m / z`
  have em2 : mm a 0 0 x2 = a * C / J := by
    have : mm a 0 0 x2 = a - (1-a) * a * x2 := by simp only [mm, pp]; ring
    rw [this, eq_div_iff hJpos.ne']
    have : (a - (1-a)*a*x2) * J = a * J - (1-a)*a*(x2*J) := by ring
    rw [this, hx2J, hJ]; ring
  have ez2 : pp a 0 0 * WW x2 = (1-a) * t / J := by
    have : pp a 0 0 * WW x2 = (1-a) * (1 - x2) := by simp only [pp, WW]; ring
    rw [this, eq_div_iff hJpos.ne']
    have : (1-a) * (1-x2) * J = (1-a) * (J - x2*J) := by ring
    rw [this, hx2J, hJ, ht]; ring
  have hz2 : 0 < pp a 0 0 * WW x2 := by rw [ez2]; exact div_pos (mul_pos (by linarith) htpos) hJpos
  have hmC : a * p' * C ≤ mm a b g x := by
    have e := mm_eq a b g x
    have ep : p' = (1-b)*(1-g) := by simp only [hp', pp]; ring
    have k1 : 0 ≤ b * (1-g) * (CC a x + (1-a)*b*x) :=
      mul_nonneg (mul_nonneg hb (sub_nonneg.mpr hg1.le)) (by rw [← hCdef, ← hJ]; exact hJpos.le)
    have k2 : 0 ≤ g * (1 - pp a b g * x) :=
      mul_nonneg hg (by nlinarith [pp_le_one ha ha1.le hb hb1.le hg hg1.le])
    rw [ep, hCdef]; linarith
  have e2 : mm a 0 0 x2 / (pp a 0 0 * WW x2) = a * C / ((1-a) * t) := by
    rw [em2, ez2]; field_simp
  have hC0 : 0 ≤ C := CC_nonneg ha hx' hx
  have hratio : mm a 0 0 x2 / (pp a 0 0 * WW x2) ≤ mm a b g x / (pp a b g * WW x) := by
    rw [e2, div_le_div_iff₀ (mul_pos (by linarith) htpos) hW, epp]
    have h1' : 0 ≤ 1 - a := by linarith
    have k := mul_le_mul_of_nonneg_left (mul_le_mul hmC htW hW'.le hm) h1'
    calc a * C * ((1 - a) * p' * WW x) = (1-a) * (a * p' * C * WW x) := by ring
      _ ≤ (1-a) * (mm a b g x * t) := k
      _ = mm a b g x * ((1 - a) * t) := by ring
  have hZ : Z0 a b g x ≤ Z0 a 0 0 x2 := by
    unfold Z0; exact nz_le (fun _ => ⟨hz2, hratio⟩)
  have hZs : 0 ≤ Z0 a 0 0 x2 := nz_nonneg _ _
  have hpab : 0 ≤ pp a b g * a * b * x := by positivity
  have step1 : pp a b g * a * b * x * Z0 a b g x ≤ pp a b g * a * b * x * Z0 a 0 0 x2 :=
    mul_le_mul_of_nonneg_left hZ hpab
  have e3 : pp a b g * a * b * x * Z0 a 0 0 x2 = p' * J * Hs a 0 0 x2 := by
    rw [eH, epp]
    have : (1-a) * p' * a * b * x * Z0 a 0 0 x2 = p' * (1-a) * a * (b * x) * Z0 a 0 0 x2 := by ring
    rw [this, ← hx2J]; ring
  have e4 : p' * J = a * p' * C + pp a b g * DD a b x := by
    rw [epp]; simp only [hJ, hCdef, DD, CC]; ring
  have hpJ : 0 ≤ p' * J := mul_nonneg hp'pos.le hJpos.le
  calc pp a b g * a * b * x * Z0 a b g x ≤ p' * J * Hs a 0 0 x2 := step1.trans_eq e3
    _ ≤ p' * J * lam := mul_le_mul_of_nonneg_left h1 hpJ
    _ ≤ lam * (mm a b g x + pp a b g * DD a b x) := by rw [mul_comm (p' * J), e4]; nlinarith

lemma Z2_le_one (ha : 0 ≤ a) (ha1 : a < 1) (hb : 0 ≤ b) (hb1 : b < 1) (hg : 0 ≤ g)
    (hg1 : g < 1) (hx : 0 ≤ x) (hx' : x ≤ 1) : Z2 a b g x ≤ 1 := by
  have hs := shade_bound ha ha1 hb hb1 hg hg1 hx hx'
  unfold Z2
  split_ifs with h
  · refine max_le ?_ zero_le_one
    have e : rho - lam * mm a b g x / (pp a b g * DD a b x)
        + pp a b g * a * b * x / (pp a b g * DD a b x) * Z0 a b g x
        = rho + (pp a b g * a * b * x * Z0 a b g x - lam * mm a b g x) / (pp a b g * DD a b x) := by
      field_simp; ring
    rw [e]
    have : (pp a b g * a * b * x * Z0 a b g x - lam * mm a b g x) / (pp a b g * DD a b x) ≤ lam := by
      rw [div_le_iff₀ h]; linarith
    rw [rho_eq]; linarith
  · exact zero_le_one

/-! ## Expected losses of the four buyer types, each at most `λ` times first best -/

lemma loss_d (ha : 0 ≤ a) (ha' : a ≤ 1) (hb : 0 ≤ b) (hb' : b ≤ 1) (hg : 0 ≤ g)
    (hg' : g ≤ 1) (hx : 0 ≤ x) (hx' : x ≤ 1) (hD : 0 < pp a b g * DD a b x) :
    pp a b g * a * b * x * Z0 a b g x + pp a b g * DD a b x * (1 - Z2 a b g x)
      ≤ lam * (mm a b g x + pp a b g * DD a b x) := by
  have hraw : rho - lam * mm a b g x / (pp a b g * DD a b x)
      + pp a b g * a * b * x / (pp a b g * DD a b x) * Z0 a b g x ≤ Z2 a b g x := by
    unfold Z2; rw [if_pos hD]; exact le_max_left _ _
  have e : pp a b g * DD a b x * (rho - lam * mm a b g x / (pp a b g * DD a b x)
      + pp a b g * a * b * x / (pp a b g * DD a b x) * Z0 a b g x)
      = rho * (pp a b g * DD a b x) - lam * mm a b g x + pp a b g * a * b * x * Z0 a b g x := by
    have h1 : pp a b g ≠ 0 := left_ne_zero_of_mul hD.ne'
    have h2 : DD a b x ≠ 0 := right_ne_zero_of_mul hD.ne'
    field_simp
  have := mul_le_mul_of_nonneg_left hraw hD.le
  rw [e] at this
  rw [rho_eq] at this
  nlinarith

end order

end BellamK.P4
