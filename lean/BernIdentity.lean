import BernBase
import BellamCore
noncomputable section
namespace Bellam3
set_option synthInstance.maxHeartbeats 8000000
set_option synthInstance.maxSize 4096
set_option maxRecDepth 10000
set_option maxHeartbeats 4800000

set_option maxHeartbeats 50000000
set_option maxRecDepth 50000

set_option maxRecDepth 32768
set_option maxHeartbeats 50000000
lemma eq0 (a b x t : ℝ) :
    ev a b x t box0 = 3240 * Gpoly 0 a b x t := by
  simp [ev, box0, F5, F3, F4, Gpoly]
  ring
#print axioms eq0

lemma eq17 (a b x t : ℝ) :
    ev a b x t box17 = 3240 * Gpoly (17/3) a b x t := by
  simp [ev, box17, F5, F3, F4, Gpoly]
  ring
#print axioms eq17

lemma mix_eq (a b x t K : ℝ) :
    mix box0 box17 a b x t (3*K/17) = 3240 * Gpoly K a b x t := by
  rw [mix,eq0,eq17]
  unfold Gpoly
  dsimp only
  ring

lemma active_of_boxes {K : ℝ} (hk : 0 ≤ K) (hk' : K ≤ 17/3)
    (hd : Diagonal K) (hbxs : Good box0 box17) : Gcert K := by
  intro a b x t ha ha' hb hb' hx hx' ht ht'
  have hr : 0 ≤ 3*K/17 := by positivity
  have hr' : 3*K/17 ≤ 1 := by linarith
  have h := hbxs a b x t (3*K/17) ha.le ha'.le hb.le hb'.le hx.le hx'.le ht.le ht' hr hr'
  rw [mix_eq,mix_eq] at h
  exact nonneg_of_mul_nonneg_right
    (h (mul_nonneg (by norm_num) (hd a b x ha ha' hb hb' hx hx'))) (by norm_num)

#print axioms active_of_boxes

end Bellam3

