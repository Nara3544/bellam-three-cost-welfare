import Bern4Boxes
import Bern4Defs

/-! The polynomial (P) of `four-cost/PROOF.md` §1 and its nonnegativity on `[0,1]^4`. -/

noncomputable section
namespace BellamK.P4
open Bellam3

set_option synthInstance.maxHeartbeats 8000000
set_option synthInstance.maxSize 4096
set_option maxRecDepth 50000
set_option maxHeartbeats 50000000

lemma ev_box0 (a b g x : ℝ) : ev a b g x box0 = 4320 * Ppoly a b g x := by
  simp only [ev, box0, F5, F4, F3, Ppoly, pp, WW, CC, DD, mm, AddMonoidHom.coe_mk,
    ZeroHom.coe_mk, Int.coe_castAddHom, Int.cast_ofNat, Int.cast_neg, Int.cast_zero]
  ring

/-- (P) is nonnegative on the closed unit cube. -/
theorem Ppoly_nonneg {a b g x : ℝ} (ha : 0 ≤ a) (ha' : a ≤ 1) (hb : 0 ≤ b) (hb' : b ≤ 1)
    (hg : 0 ≤ g) (hg' : g ≤ 1) (hx : 0 ≤ x) (hx' : x ≤ 1) : 0 ≤ Ppoly a b g x := by
  have h := box0_pos a b g x ha ha' hb hb' hg hg' hx hx'
  rw [ev_box0] at h
  linarith

end BellamK.P4
