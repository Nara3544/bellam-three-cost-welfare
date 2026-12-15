import BernBoxes
import BernIdentity

/-!
Bellam, *Improved Welfare Bounds for Buyer-Offering with a Reserve in Bilateral Trade*,
arXiv:2612.03036v2, Appendix B.2. This file proves the three analytic premises of
Proposition 11, for the exact extremal-family supremum in that appendix. It does not
formalize the paper's economic reduction (including Proposition 11 itself).
-/
noncomputable section
namespace Bellam3

set_option synthInstance.maxHeartbeats 8000000
set_option synthInstance.maxSize 4096
set_option maxRecDepth 10000
set_option maxHeartbeats 4800000


theorem gcert_star : Gcert Kstar := active_of_boxes Kstar_nonneg Kstar_upper diagonal all_boxes

theorem prop11_premises :
    (∀ A B c : ℝ, Seller A B c → N A B c Lstar 1 ≤ 1) ∧ Nine Lstar ∧ Ten Lstar :=
  prop11_of_active gcert_star

#print axioms gcert_star
#print axioms prop11_premises

/- The candidate is in (0,1), and is exactly the lower endpoint of
   loss parameters passing the displayed analytic test. This does not
   use, or formalize, the economic sufficiency of that test. -/
lemma family_nonempty : Family.Nonempty := by
  refine ⟨(24:ℝ)/161,3/5,3/4,2/3,2,?_,?_,?_,?_⟩
  · constructor <;> norm_num
  · norm_num [h]
  · norm_num [g]
  · norm_num [loss, mean, g]

theorem Lstar_half : Lstar ≤ 1/2 := by
  apply csSup_le family_nonempty
  rintro _ ⟨A,B,c,v,p,he,hg,rfl⟩
  have hv : 1 < v := he ▸ one_lt_h p
  have h1 := sub_pos.mpr p.ab
  have h2 := sub_pos.mpr p.b
  have h3 := sub_pos.mpr (p.c1.trans hv)
  have h4 := sub_pos.mpr hv
  have h5 := p.m0
  have h6 := p.a
  have h7 := p.c0
  have h8 := zero_lt_one.trans hv
  have hn1 : 0 ≤ (B-A)*(v-c)*(mean A B c/(A*g A B c v)) := by positivity
  have hn2 : 0 ≤ (1-B)*(v-1)*(mean A B c/(A*c)) := by positivity
  unfold loss
  rw [div_le_iff₀ (family_den p hv hg)]
  linarith only [mul_pos h6 h8, mul_pos h1 h7, h2, hn1, hn2]

def rho3 := sInf ((fun z : ℝ => 1-z) '' Family)

theorem rho3_eq : rho3 = 1-Lstar := by
  let W := (fun z : ℝ => 1-z) '' Family
  have hb : BddBelow W := by
    refine ⟨1-Lstar,?_⟩
    rintro _ ⟨z,hz,rfl⟩
    exact sub_le_sub_left (le_csSup family_bdd hz) _
  apply le_antisymm
  · rw [le_sub_comm]
    apply csSup_le family_nonempty
    intro z hz
    rw [le_sub_comm]
    exact csInf_le hb ⟨z,hz,rfl⟩
  · apply le_csInf (family_nonempty.image _)
    rintro _ ⟨z,hz,rfl⟩
    exact sub_le_sub_left (le_csSup family_bdd hz) _

lemma raw_le_T {A m L x : ℝ} (hx : 0 < x) : 1-L-L*m/(A*x) ≤ T A m L x := by
  rw [T, if_pos hx]
  exact le_max_right _ _

theorem nine_forces_star {L : ℝ} (h9 : Nine L) : Lstar ≤ L := by
  apply csSup_le family_nonempty
  rintro _ ⟨A,B,c,v,p,he,hg,rfl⟩
  have hv : 1 < v := he ▸ one_lt_h p
  have h := h9 A B c v p hv he.symm.le
  rw [N, if_pos (p.g_le (p.c1.trans hv).le), h_g₂ p he, N, if_pos le_rfl] at h
  have h1 := mul_le_mul_of_nonneg_left (raw_le_T (A:=A) (m:=mean A B c) (L:=L) hg)
    (mul_pos (sub_pos.mpr p.ab) (sub_pos.mpr (p.c1.trans hv))).le
  have h2 := mul_le_mul_of_nonneg_left (raw_le_T (A:=A) (m:=mean A B c) (L:=L) p.c0)
    (mul_pos (sub_pos.mpr p.b) (sub_pos.mpr hv)).le
  unfold loss
  rw [div_le_iff₀ (family_den p hv hg)]
  rw [mul_div_assoc L] at h1 h2
  linarith only [h,h1,h2]

theorem sharp_analytic_test :
    0 < 1-rho3 ∧ 1-rho3 < 1 ∧
    (∀ A B c : ℝ, Seller A B c → N A B c (1-rho3) 1 ≤ 1) ∧
    Nine (1-rho3) ∧ Ten (1-rho3) ∧
    (∀ L : ℝ, Nine L → 1-rho3 ≤ L) := by
  rw [rho3_eq, sub_sub_cancel]
  exact ⟨Lstar_pos, by linarith [Lstar_half], prop11_premises.1, prop11_premises.2.1,
    prop11_premises.2.2, fun _ => nine_forces_star⟩

#print axioms sharp_analytic_test

end Bellam3

