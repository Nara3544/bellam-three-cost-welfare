import Mathlib.Data.Real.Basic
import Mathlib.Data.Real.Archimedean
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.LinearCombination

noncomputable section
namespace Bellam3

set_option maxHeartbeats 1600000

/-!
Bellam, arXiv:2612.03036v2, Appendix B.2.
Here L is lambda; T denotes the left branch of the reserve mass.
Everything is a real, with exact rational constants only.
-/

structure Seller (A B c : ℝ) : Prop where
  a : 0 < A
  ab : A < B
  b : B < 1
  c0 : 0 < c
  c1 : c < 1

def mean (A B c : ℝ) := (B-A)*c + 1-B
def g (A B c u : ℝ) := u - (u-c)*B/A
def g₂ (B v : ℝ) := v - (v-1)/B
def g₁ (A v : ℝ) := v - (v-1)/A
def h (B c : ℝ) := (1-c*B)/(1-B)
def T (A m L x : ℝ) :=
  if 0 < x then max 0 (1-L-L*m/(A*x)) else 0
def psi (A B c L u : ℝ) :=
  1-L - (L*mean A B c - (B-A)*(u-c)*T A (mean A B c) L (g A B c u))/(B*u-(B-A)*c)
def N (A B c L y : ℝ) :=
  if y ≤ c then T A (mean A B c) L y
  else max (T A (mean A B c) L c) (sSup (psi A B c L '' Set.Ioc c y))

def Nine (L : ℝ) : Prop :=
  ∀ A B c v : ℝ, Seller A B c → 1 < v → v ≤ h B c →
    (B-A)*(v-c)*N A B c L (g A B c v) + (1-B)*(v-1)*N A B c L (g₂ B v) ≤ L*v

def Ten (L : ℝ) : Prop :=
  ∀ A B c v : ℝ, Seller A B c → h B c < v →
    ((B-A)*(v-c)+(1-B)*(v-1))*N A B c L (g₁ A v) ≤ L*v

variable {A B c L m u v x y : ℝ}

lemma Seller.b0 (p : Seller A B c) : 0 < B := p.a.trans p.ab
lemma Seller.m0 (p : Seller A B c) : 0 < mean A B c := by
  unfold mean
  linarith [mul_pos (sub_pos.mpr p.ab) p.c0, p.b]
lemma Seller.den (p : Seller A B c) (hu : c ≤ u) : 0 < B*u-(B-A)*c := by
  linarith [mul_nonneg p.b0.le (sub_nonneg.mpr hu), mul_pos p.a p.c0]
lemma Seller.g_le (p : Seller A B c) (hu : c ≤ u) : g A B c u ≤ c := by
  unfold g
  rw [sub_le_comm, le_div_iff₀ p.a]
  exact mul_le_mul_of_nonneg_left p.ab.le (sub_nonneg.mpr hu)
lemma g_num (hA : 0 < A) (B c u : ℝ) : A*g A B c u = A*u-B*(u-c) := by
  unfold g
  field_simp

lemma T_nonneg (A m L x : ℝ) : 0 ≤ T A m L x := by
  unfold T
  split
  · exact le_max_left _ _
  · exact le_rfl
lemma T_le_one (ha : 0 < A) (hm : 0 ≤ m) (hl : 0 ≤ L) (x : ℝ) :
    T A m L x ≤ 1 := by
  unfold T
  split
  · apply max_le (by norm_num)
    linarith [show 0 ≤ L*m/(A*x) by positivity]
  · norm_num

/- Harmful shading in the interior is bounded via an exact polynomial certificate.
   The identity is homogeneous, with X = A*u-B*(u-c) = A*g(u). -/
theorem shading_sos (ha : 0 < A) (hab : A < B) (hu : c ≤ u) (hx : x = A*u-B*(u-c)) (hx0 : 0 ≤ x) :
    6 * (B-A)*(u-c)*x ≤ B*u*x + (B-A)^2*c*(u-c) := by
  have e : A*B*(B*u*x - 6*(B-A)*(u-c)*x + (B-A)^2*c*(u-c)) =
      (B*x - (B-A)^2*(u-c))^2 + (B-A)^3*A*(u-c)^2 +
      B*(u-c)*x*(B-3*(B-A))^2 := by
    rw [hx]
    ring
  have hb := ha.trans hab
  have hd := sub_pos.mpr hab
  have ht := sub_nonneg.mpr hu
  have hn : 0 ≤ A*B*(B*u*x - 6*(B-A)*(u-c)*x + (B-A)^2*c*(u-c)) := by
    rw [e]
    positivity
  have hn' := nonneg_of_mul_nonneg_right hn (mul_pos ha hb)
  linarith

theorem shading_bound (ha : 0 < A) (hab : A < B) (hb1 : B ≤ 1) (hc : 0 < c) (hl : 1 ≤ 7*L) (hu : c ≤ u) :
    (B-A)*(u-c)*T A (mean A B c) L (g A B c u) ≤ L*(B*u) := by
  have hL : 0 < L := by linarith
  have hb := ha.trans hab
  have hu0 := hc.trans_le hu
  have hd := sub_pos.mpr hab
  have ht := sub_nonneg.mpr hu
  have hw : 0 ≤ (B-A)*(u-c) := mul_nonneg hd.le ht
  unfold T
  split
  · rename_i hg
    have hx := mul_pos ha hg
    have hr := shading_sos ha hab hu (g_num ha B c u) hx.le
    rw [mul_max_of_nonneg _ _ hw]
    apply max_le (by rw [mul_zero]; positivity)
    apply le_of_mul_le_mul_right _ hx
    rw [mul_assoc _ (1-L-_) _, sub_mul (1-L) _ _, div_mul_cancel₀ _ hx.ne']
    have h1 := mul_le_mul_of_nonneg_left hr hL.le
    have h2 := mul_le_mul_of_nonneg_right hl (mul_nonneg hw hx.le)
    have h3 := mul_nonneg (mul_nonneg hL.le hw) (sub_nonneg.mpr hb1)
    unfold mean
    linarith only [h1, h2, h3]
  · rw [mul_zero]
    positivity

theorem psi_le_one (p : Seller A B c) (hl : 1 ≤ 7*L) (hu : c ≤ u) :
    psi A B c L u ≤ 1 := by
  unfold psi
  rw [sub_le_comm, le_div_iff₀ (p.den hu)]
  have hb := shading_bound p.a p.ab p.b.le p.c0 hl hu
  have hn := mul_nonneg (show 0 ≤ L by linarith) (sub_nonneg.mpr p.b.le)
  unfold mean at *
  linarith only [hb, hn]

theorem N_le_one (p : Seller A B c) (hl : 1 ≤ 7*L) (y : ℝ) :
    N A B c L y ≤ 1 := by
  have ht := T_le_one p.a p.m0.le (show 0 ≤ L by linarith)
  unfold N
  split
  · exact ht y
  · rename_i hcy
    apply max_le (ht c)
    apply csSup_le
    · exact ⟨_, y, ⟨lt_of_not_ge hcy, le_refl y⟩, rfl⟩
    · rintro _ ⟨u, hu, rfl⟩
      exact psi_le_one p hl (le_of_lt hu.1)

/- Equation (10) follows from the boundary case of (9) at an adjusted cost d. -/
lemma T_mono (ha : 0 < A) (hl : 0 ≤ L) {m' : ℝ} (hm : 0 ≤ m') (hmm : m' ≤ m)
    (hxy : x ≤ y) : T A m L x ≤ T A m' L y := by
  by_cases hx : 0 < x
  · have hy := lt_of_lt_of_le hx hxy
    rw [T, if_pos hx, T, if_pos hy]
    apply max_le_max le_rfl
    apply sub_le_sub_left
    exact (div_le_div_of_nonneg_left (mul_nonneg hl hm) (mul_pos ha hx)
             (mul_le_mul_of_nonneg_left hxy ha.le)).trans
          (div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left hmm hl) (mul_pos ha hx).le)
  · rw [T, if_neg hx]
    exact T_nonneg _ _ _ _

lemma one_lt_h (p : Seller A B c) : 1 < h B c := by
  unfold h
  rw [lt_div_iff₀ (sub_pos.mpr p.b)]
  linarith [mul_pos (sub_pos.mpr p.c1) p.b0]

lemma shift_cost (p : Seller A B c) (hv : h B c < v) : g₂ B v < c := by
  unfold h at hv
  rw [div_lt_iff₀ (sub_pos.mpr p.b)] at hv
  unfold g₂
  rw [sub_lt_comm, lt_div_iff₀ p.b0]
  linarith only [hv]

lemma shift_x (p : Seller A B c) (hv : 1 < v) : g₁ A v < g₂ B v := by
  unfold g₁ g₂
  exact sub_lt_sub_left (div_lt_div_of_pos_left (sub_pos.mpr hv) p.a p.ab) _

lemma shift_eq (p : Seller A B c) (v : ℝ) : h B (g₂ B v) = v := by
  unfold h g₂
  have hb := p.b0
  have hk := sub_pos.mpr p.b
  field_simp
  ring

lemma shift_g (p : Seller A B c) (v : ℝ) : g A B (g₂ B v) v = g₁ A v := by
  unfold g g₂ g₁
  rw [sub_sub_cancel, div_mul_cancel₀ _ p.b0.ne']

def Boundary (L : ℝ) : Prop :=
  ∀ A B c v : ℝ, Seller A B c → 1 < v → h B c = v →
    (B-A)*(v-c)*N A B c L (g A B c v) + (1-B)*(v-1)*N A B c L (g₂ B v) ≤ L*v

lemma Nine.boundary (h9 : Nine L) : Boundary L := by
  intro A B c v p hv heq
  exact h9 A B c v p hv heq.symm.le

theorem Boundary.ten (hh : Boundary L) (hl : 0 ≤ L) : Ten L := by
  intro A B c v p hv
  have hv1 := (one_lt_h p).trans hv
  have hv0 := zero_lt_one.trans hv1
  have hd := shift_cost p hv
  have hx := shift_x p hv1
  have hc := hx.trans hd
  rw [N, if_pos hc.le]
  by_cases hpos : 0 < g₁ A v
  · have q : Seller A B (g₂ B v) := ⟨p.a,p.ab,p.b,hpos.trans hx,hd.trans p.c1⟩
    have main := hh A B (g₂ B v) v q hv1 (shift_eq p v)
    rw [shift_g p v, N, if_pos hx.le, N, if_pos (le_refl _)] at main
    have hm : mean A B (g₂ B v) ≤ mean A B c := by
      unfold mean
      linarith only [mul_le_mul_of_nonneg_left hd.le (sub_pos.mpr p.ab).le]
    have hs := T_mono p.a hl q.m0.le hm (le_refl (g₁ A v))
    have ht := T_mono p.a hl q.m0.le hm hx.le
    have hd0 := (sub_pos.mpr p.ab).le
    rw [add_mul]
    apply le_trans _ main
    apply add_le_add
    · exact mul_le_mul (mul_le_mul_of_nonneg_left (sub_le_sub_left hd.le v) hd0) hs
        (T_nonneg _ _ _ _) (mul_nonneg hd0 (sub_pos.mpr (q.c1.trans hv1)).le)
    · exact mul_le_mul_of_nonneg_left ht
        (mul_nonneg (sub_pos.mpr p.b).le (sub_pos.mpr hv1).le)
  · rw [T, if_neg hpos, mul_zero]
    exact mul_nonneg hl hv0.le

theorem Nine.ten (h9 : Nine L) (hl : 0 ≤ L) : Ten L := h9.boundary.ten hl

/- The extremal family is specified as a supremum, not by a rounded decimal. -/
def loss (A B c v : ℝ) :=
  ((B-A)*(v-c)+(1-B)*(v-1)) /
    (v + (B-A)*(v-c)*(1 + mean A B c/(A*g A B c v)) +
      (1-B)*(v-1)*(1 + mean A B c/(A*c)))

def Family : Set ℝ :=
  {z | ∃ A B c v : ℝ, Seller A B c ∧ h B c = v ∧ 0 < g A B c v ∧ z = loss A B c v}

def Lstar := sSup Family

lemma family_den (p : Seller A B c) (hv : 1 < v) (hg : 0 < g A B c v) :
    0 < v + (B-A)*(v-c)*(1 + mean A B c/(A*g A B c v)) +
      (1-B)*(v-1)*(1 + mean A B c/(A*c)) := by
  have h1 := sub_pos.mpr p.ab
  have h2 := sub_pos.mpr p.b
  have h3 := sub_pos.mpr (p.c1.trans hv)
  have h4 := sub_pos.mpr hv
  have h5 := p.m0
  have h6 := p.a
  have h7 := p.c0
  have h8 := zero_lt_one.trans hv
  positivity

lemma family_bdd : BddAbove Family := by
  refine ⟨1, ?_⟩
  rintro _ ⟨A, B, c, v, p, he, hg, rfl⟩
  have hv : 1 < v := he ▸ one_lt_h p
  unfold loss
  rw [div_le_iff₀ (family_den p hv hg)]
  have h1 := sub_pos.mpr p.ab
  have h2 := sub_pos.mpr p.b
  have h3 := sub_pos.mpr (p.c1.trans hv)
  have h4 := sub_pos.mpr hv
  have h5 := p.m0
  have h6 := p.a
  have h7 := p.c0
  have hn1 : 0 ≤ (B-A)*(v-c)*(mean A B c/(A*g A B c v)) := by positivity
  have hn2 : 0 ≤ (1-B)*(v-1)*(mean A B c/(A*c)) := by positivity
  linarith only [hv, hn1, hn2]

lemma Lstar_lower : (24:ℝ)/161 ≤ Lstar := by
  apply le_csSup family_bdd
  refine ⟨3/5,3/4,2/3,2,?_,?_,?_,?_⟩
  · constructor <;> norm_num
  · norm_num [h]
  · norm_num [g]
  · norm_num [loss, mean, g]

lemma Lstar_seventh : 1 ≤ 7*Lstar := by linarith [Lstar_lower]

lemma Lstar_le (p : Seller A B c) (he : h B c = v) (hg : 0 < g A B c v) :
    loss A B c v ≤ Lstar :=
  le_csSup family_bdd ⟨A,B,c,v,p,he,hg,rfl⟩

lemma h_g₂ (p : Seller A B c) (he : h B c = v) : g₂ B v = c := by
  rw [← he]
  unfold h g₂
  have hb := p.b0
  have hk := sub_pos.mpr p.b
  field_simp
  ring

lemma right_shading (p : Seller A B c) (hl : 1 ≤ 7*L) (hv : 1 < v) :
    (1-B)*(v-1)*T A (mean A B c) L (g₂ B v) ≤ L*v := by
  have hr := shading_bound p.b0 p.b (le_refl 1) zero_lt_one hl hv.le
  have he : g B 1 1 v = g₂ B v := by simp [g, g₂]
  have hm : mean B 1 1 = 1-B := by unfold mean; ring
  rw [he, hm, one_mul] at hr
  apply le_trans _ hr
  apply mul_le_mul_of_nonneg_left _ (mul_nonneg (sub_pos.mpr p.b).le (sub_pos.mpr hv).le)
  by_cases hx : 0 < g₂ B v
  · rw [T, if_pos hx, T, if_pos hx]
    apply max_le_max le_rfl
    apply sub_le_sub_left
    have h0 : 0 ≤ L := by linarith
    have hm' : 1-B ≤ mean A B c := by
      unfold mean
      linarith [mul_pos (sub_pos.mpr p.ab) p.c0]
    exact (div_le_div_of_nonneg_left (mul_nonneg h0 (sub_pos.mpr p.b).le)
      (mul_pos p.a hx) (mul_le_mul_of_nonneg_right p.ab.le hx.le)).trans
        (div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left hm' h0)
          (mul_pos p.a hx).le)
  · rw [T, if_neg hx, T, if_neg hx]

lemma T_pos_eq (ht : 0 < T A m L x) : 0 < x ∧ T A m L x = 1-L-L*m/(A*x) := by
  unfold T at *
  split at ht
  · rename_i hx
    rw [if_pos hx]
    refine ⟨hx, max_eq_right ?_⟩
    by_contra! hneg
    rw [max_eq_left hneg.le] at ht
    exact lt_irrefl _ ht
  · exact False.elim (lt_irrefl _ ht)

theorem boundary_of_star (hs : Lstar ≤ L) : Boundary L := by
  intro A B c v p hv he
  have hl : 1 ≤ 7*L := by linarith [Lstar_seventh]
  have hg := p.g_le (p.c1.trans hv).le
  have hy := h_g₂ p he
  rw [N, if_pos hg, N, if_pos hy.le]
  by_cases ht : 0 < T A (mean A B c) L (g A B c v)
  · have ht' := ht.trans_le (T_mono p.a (show 0 ≤ L by linarith) p.m0.le le_rfl hg)
    obtain ⟨hg0,hx⟩ := T_pos_eq ht
    have hq := (Lstar_le p he hg0).trans hs
    unfold loss at hq
    rw [div_le_iff₀ (family_den p hv hg0)] at hq
    rw [hy, hx, (T_pos_eq ht').2, mul_div_assoc, mul_div_assoc L (mean A B c) (A*c)]
    linarith only [hq]
  · have hz := le_antisymm (le_of_not_gt ht) (T_nonneg _ _ _ _)
    rw [hz, mul_zero, zero_add]
    exact right_shading p hl hv

def Interior (L : ℝ) : Prop :=
  ∀ A B c v : ℝ, Seller A B c → 1 < v → v < h B c →
    (B-A)*(v-c)*N A B c L (g A B c v) + (1-B)*(v-1)*N A B c L (g₂ B v) ≤ L*v

theorem n_at_one : ∀ A B c : ℝ, Seller A B c → N A B c Lstar 1 ≤ 1 :=
  fun _ _ _ p => N_le_one p Lstar_seventh 1

theorem boundary_star : Boundary Lstar := boundary_of_star le_rfl

theorem ten_star : Ten Lstar := boundary_star.ten (by linarith [Lstar_lower])

theorem nine_of_interior (hi : Interior Lstar) : Nine Lstar := by
  intro A B c v p hv hvh
  rcases lt_or_eq_of_le hvh with hlt | he
  · exact hi A B c v p hv hlt
  · exact boundary_star A B c v p hv he.symm

#print axioms n_at_one
#print axioms boundary_star
#print axioms ten_star
#print axioms nine_of_interior

/- Scaled branches and polynomial certificate statements. -/
def n (A m K x : ℝ) := if 0 < x then max 0 (K - m/(A*x)) else 0

def scaled (A B d K M s : ℝ) :=
  K - (M - (B-A)*(s-d)*n A M K (g A B d s))/(B*s-(B-A)*d)

def Ipoly (K a b V z : ℝ) :=
  let M := b*(1-(1-b)*V)+a*(1-b)*(1-V)*(1-(1-a)*z)
  (1-a)*(1-V)*(1-z)*(1+a*z-K*b*(1-b)*V*(1+2*a*z))+M*b*V*(1-(1-a)*z)

def Gpoly (K a b x t : ℝ) :=
  let p := (1-a)*(1-b)
  let y := x*t
  let M := 1-p-p*(a*x+b*y)
  let X := 1-x
  let D := 1+a*x-y
  let T := 1-x+a*y
  let E := 1-x+a*x
  (1-K*p*(a*x+b*y))*X*D*T + M*(a*x*D*T+b*y*X*E) - K*p*b*y*a*(x-y)*X*T

def Icert (K : ℝ) : Prop :=
  ∀ a b V z : ℝ, 0 < a → a < 1 → 0 < b → b < 1 → 0 < V → V < 1 → 0 ≤ z → z < 1 →
  0 ≤ Ipoly K a b V z
def Gcert (K : ℝ) : Prop :=
  ∀ a b x t : ℝ, 0 < a → a < 1 → 0 < b → b < 1 → 0 < x → x < 1 → 0 < t → t ≤ 1 →
  0 ≤ Gpoly K a b x t
def MainScaled (K : ℝ) : Prop :=
  ∀ A B d s e M : ℝ, Seller A B d → d ≤ s → s < 1 → e = 1-B+B*s → M = (B-A)*d+(1-B)*e →
    (B-A)*(1-d)*n A M K (g A B d 1) + (1-B)*(1-e)*max 0 (scaled A B d K M s) ≤ 1

lemma n_shading {A B m c u K : ℝ} (ha : 0 < A) (hab : A < B) (_hb : B ≤ 1)
    (hc : 0 < c) (hu : c ≤ u) (hm : (B-A)*c ≤ m) (hK : K ≤ 6) :
    (B-A)*(u-c)*n A m K (g A B c u) ≤ B*u := by
  have hb := ha.trans hab
  have hu0 := hc.trans_le hu
  have hw : 0 ≤ (B-A)*(u-c) := mul_nonneg (sub_pos.mpr hab).le (sub_nonneg.mpr hu)
  unfold n
  split
  · rename_i hg
    have hx := mul_pos ha hg
    have hr := shading_sos ha hab hu (g_num ha B c u) hx.le
    rw [mul_max_of_nonneg _ _ hw]
    apply max_le (by rw [mul_zero]; positivity)
    apply le_of_mul_le_mul_right _ hx
    rw [mul_assoc _ (K-_) _, sub_mul K _ _, div_mul_cancel₀ _ hx.ne']
    linarith only [hr, mul_le_mul_of_nonneg_right hK (mul_nonneg hw hx.le),
      mul_le_mul_of_nonneg_left hm hw]
  · rw [mul_zero]
    positivity

/- Upper bounds for each point of the supremum; no claim of an endpoint maximizer. -/
variable {K M M' d s e : ℝ}
lemma n_nonneg (A m K x : ℝ) : 0 ≤ n A m K x := by
  unfold n
  split
  · exact le_max_left _ _
  · exact le_rfl

lemma n_anti (ha : 0 < A) (hm : M' ≤ M) (K x : ℝ) : n A M K x ≤ n A M' K x := by
  by_cases hx : 0 < x
  · rw [n, if_pos hx, n, if_pos hx]
    exact max_le_max le_rfl (sub_le_sub_left
      (div_le_div_of_nonneg_right hm (mul_pos ha hx).le) _)
  · rw [n, if_neg hx, n, if_neg hx]

lemma scaled_anti (p : Seller A B d) (hs : d ≤ s) (hm : M' ≤ M) (K : ℝ) :
    scaled A B d K M s ≤ scaled A B d K M' s := by
  unfold scaled
  apply sub_le_sub_left
  apply div_le_div_of_nonneg_right _ (p.den hs).le
  exact sub_le_sub hm (mul_le_mul_of_nonneg_left (n_anti p.a hm K _)
      (mul_nonneg (sub_pos.mpr p.ab).le (sub_nonneg.mpr hs)))

theorem scaled_interior (main : MainScaled K) (p : Seller A B d)
    (hs : d ≤ s) (hs1 : s < 1) (he : 1-B+B*s ≤ e) (he1 : e < 1)
    (hm : M = (B-A)*d+(1-B)*e) :
    (B-A)*(1-d)*n A M K (g A B d 1) +
      (1-B)*(1-e)*max 0 (scaled A B d K M s) ≤ 1 := by
  let e' := 1-B+B*s
  let M' := (B-A)*d+(1-B)*e'
  have he' : e' ≤ e := he
  have hm' : M' ≤ M := by
    rw [hm]
    exact add_le_add le_rfl (mul_le_mul_of_nonneg_left he' (sub_pos.mpr p.b).le)
  apply le_trans _ (main A B d s e' M' p hs hs1 rfl rfl)
  apply add_le_add
  · exact mul_le_mul_of_nonneg_left (n_anti p.a hm' K _)
      (mul_nonneg (sub_pos.mpr p.ab).le (sub_pos.mpr p.c1).le)
  · have hb := (sub_pos.mpr p.b).le
    exact mul_le_mul (mul_le_mul_of_nonneg_left (sub_le_sub_left he' _) hb)
      (max_le_max le_rfl (scaled_anti p hs hm' K)) (le_max_left _ _)
      (mul_nonneg hb (sub_pos.mpr (he'.trans_lt he1)).le)

lemma g_scale (ha : 0 < A) (hv : 0 < v) (B c u : ℝ) :
    g A B (c/v) (u/v) = g A B c u / v := by
  unfold g
  field_simp


lemma T_scale (ha : 0 < A) (hl : 0 < L) (hv : 0 < v) (m x : ℝ) :
    T A m L x = L*n A (m/v) ((1-L)/L) (x/v) := by
  by_cases hx : 0 < x
  · rw [T, if_pos hx, n, if_pos (div_pos hx hv), mul_max_of_nonneg _ _ hl.le, mul_zero]
    congr 1
    field_simp

  · rw [T, if_neg hx, n, if_neg (not_lt.mpr (div_nonpos_of_nonpos_of_nonneg
          (le_of_not_gt hx) hv.le)), mul_zero]

lemma psi_scale (p : Seller A B c) (hl : 0 < L) (hv : 0 < v) (hu : c ≤ u) :
    psi A B c L u = L*scaled A B (c/v) ((1-L)/L) (mean A B c/v) (u/v) := by
  unfold psi scaled
  rw [T_scale p.a hl hv, g_scale p.a hv]
  have hd : B*(u/v)-(B-A)*(c/v) = (B*u-(B-A)*c)/v := by ring
  rw [hd]
  have hd' := p.den hu
  field_simp


lemma psi_at_c (p : Seller A B c) (L : ℝ) :
   T A (mean A B c) L c = max 0 (psi A B c L c) := by
  unfold psi
  rw [T, if_pos p.c0, sub_self, mul_zero, zero_mul, sub_zero,
      show B*c-(B-A)*c = A*c by ring]

theorem local_point (main : MainScaled ((1-L)/L)) (p : Seller A B c)
    (hl : 0 < L) (hv : 1 < v) (hu : c ≤ u) (hub : u ≤ g₂ B v) :
    (B-A)*(v-c)*T A (mean A B c) L (g A B c v) +
    (1-B)*(v-1)*max 0 (psi A B c L u) ≤ L*v := by
  have hv0 := zero_lt_one.trans hv
  have q : Seller A B (c/v) :=
    ⟨p.a,p.ab,p.b,div_pos p.c0 hv0,(div_lt_one hv0).mpr (p.c1.trans hv)⟩
  have hu' := div_le_div_of_nonneg_right hu hv0.le
  unfold g₂ at hub
  rw [le_sub_comm, div_le_iff₀ p.b0] at hub
  have huv : u < v := by
    apply lt_of_sub_pos
    exact pos_of_mul_pos_left (lt_of_lt_of_le (sub_pos.mpr hv) hub) p.b0.le
  have he : 1-B+B*(u/v) ≤ 1/v := by
    field_simp
    linarith only [hub]
  have hm : mean A B c/v = (B-A)*(c/v)+(1-B)*(1/v) := by unfold mean; ring
  have st := scaled_interior main q hu' ((div_lt_one hv0).mpr huv) he
    ((div_lt_one hv0).mpr hv) hm
  have g1 : g A B (c/v) 1 = g A B c v /v := by
    simpa only [div_self hv0.ne'] using g_scale p.a hv0 B c v
  rw [g1] at st
  rw [T_scale p.a hl hv0, psi_scale p hl hv0 hu,
      ← mul_zero L, ← mul_max_of_nonneg _ _ hl.le]
  have st' := mul_le_mul_of_nonneg_left st (mul_pos hl hv0).le
  rw [mul_one] at st'
  apply le_trans _ st'
  apply le_of_eq
  field_simp


lemma sup_charge {Y Z : ℝ} (hy : c < y) (hz : 0 < Z)
    (hs : ∀ u : ℝ, c ≤ u → u ≤ y → Y+Z*max 0 (psi A B c L u) ≤ L*v)
    (p : Seller A B c) : Y+Z*N A B c L y ≤ L*v := by
  have ht : N A B c L y ≤ (L*v-Y)/Z := by
    rw [N, if_neg (not_le.mpr hy), psi_at_c p L]
    apply max_le
    · rw [le_div_iff₀ hz]
      linarith only [hs c le_rfl hy.le]
    · apply csSup_le
      · exact ⟨_,y,⟨hy,le_rfl⟩,rfl⟩
      · rintro _ ⟨u, hu, rfl⟩
        apply le_trans (le_max_right (0:ℝ) _)
        rw [le_div_iff₀ hz]
        linarith only [hs u hu.1.le hu.2]
  rw [le_div_iff₀ hz] at ht
  linarith only [ht]

theorem interior_of_scaled (main : MainScaled ((1-L)/L)) (hl : 0 < L) : Interior L := by
  intro A B c v p hv hvh
  have hy : c < g₂ B v := by
    unfold h at hvh
    rw [lt_div_iff₀ (sub_pos.mpr p.b)] at hvh
    unfold g₂
    rw [lt_sub_comm, div_lt_iff₀ p.b0]
    linarith only [hvh]
  rw [N, if_pos (p.g_le (p.c1.trans hv).le)]
  exact sup_charge hy (mul_pos (sub_pos.mpr p.b) (sub_pos.mpr hv))
    (fun _ hu hub => local_point main p hl hv hu hub) p

#print axioms interior_of_scaled

lemma ms_n_nonneg (A M K x : ℝ) : 0 ≤ n A M K x := by
  unfold n
  split
  · exact le_max_left _ _
  · exact le_rfl

lemma ms_n_pos {w : ℝ} (h : 0 < n A M K w) :
    0 < w ∧ n A M K w = K - M/(A*w) := by
  unfold n at h ⊢
  split
  · rename_i hw
    rw [if_pos hw] at h
    exact ⟨hw, max_eq_right (le_of_lt ((lt_max_iff.mp h).resolve_left (lt_irrefl _)))⟩
  · rename_i hw
    rw [if_neg hw] at h
    exact False.elim (lt_irrefl _ h)

lemma ms_inactive_id {a b V z m k : ℝ}
    (ha : 0 < 1-a) (hb : 0 < 1-b) (hs : 0 < 1-V) (hz : 0 < 1-z) (hd : 0 < 1+a*z) :
    let p := (1-a)*(1-b)
    let u := 1-V
    let W := 1-z
    let D := 1+a*z
    (1-b*(1-b)*V*(k - (m-p*a*u*z*(k-m/(p*(u*W))))/(p*u*D))) *
      ((1-a)*u*W*D) =
       (1-a)*u*W*(D-k*b*(1-b)*V*(1+2*a*z))+m*b*V*(1-(1-a)*z) := by
  dsimp only
  field_simp
  ring

lemma ms_active_id {a b x y m k p : ℝ}
    (hp : 0 < p) (hx : 0 < 1-x) (ht : 0 < 1-x+a*y) (hd : 0 < 1+a*x-y) :
    let X := 1-x
    let D := 1+a*x-y
    let U := 1-x+a*y
    let E := 1-x+a*x
    (1-(p*a*x*(k-m/(p*X)) +
     p*b*y*(k-(m-p*a*(x-y)*(k-m/(p*U)))/(p*D))))*(X*D*U) =
    (1-k*p*(a*x+b*y))*X*D*U + m*(a*x*D*U+b*y*X*E) - k*p*b*y*a*(x-y)*X*U := by
  dsimp only
  field_simp
  ring

lemma ms_inactive (ci : Icert K) (p : Seller A B d)
    (hds : d ≤ s) (hs1 : s < 1) (he : e = 1-B+B*s)
    (hM : M = (B-A)*d+(1-B)*e) (hn : 0 < n A M K (g A B d s)) :
    (1-B)*(1-e)*scaled A B d K M s ≤ 1 := by
  obtain ⟨hw,hval⟩ := ms_n_pos hn
  have hA := p.a
  have hB := p.a.trans p.ab
  have hs := p.c0.trans_le hds
  let a := 1-A/B
  let b := 1-B
  let V := 1-s
  let z := (s-d)*B/(A*s)
  have ha0 : 0 < a := sub_pos.mpr ((div_lt_one hB).mpr p.ab)
  have ha1 : a < 1 := sub_lt_self _ (div_pos hA hB)
  have hb0 : 0 < b := sub_pos.mpr p.b
  have hb1 : b < 1 := sub_lt_self _ hB
  have hv0 : 0 < V := sub_pos.mpr hs1
  have hv1 : V < 1 := sub_lt_self _ hs
  have hz0 : 0 ≤ z := div_nonneg (mul_nonneg (sub_nonneg.mpr hds) hB.le) (mul_pos hA hs).le
  have hz1 : z < 1 := by
    unfold g at hw
    rw [sub_pos, div_lt_iff₀ hA] at hw
    exact (div_lt_one (mul_pos hA hs)).mpr (by rwa [mul_comm A s])
  have hd : 0 < 1+a*z := by positivity
  have EA : A = (1-a)*(1-b) := by unfold a b; field_simp; ring
  have EB : B = 1-b := by unfold b; ring
  have ES : s = 1-V := by unfold V; ring
  have Ed : d = (1-V)*(1-(1-a)*z) := by
    unfold V a z
    field_simp
    ring
  have Eg : g A B d s = (1-V)*(1-z) := by
    unfold g V z
    field_simp
    ring
  have E1 : (1-B)*(1-e) = b*(1-b)*V := by rw [he,EB,ES]; ring
  have E2 : (B-A)*(s-d) = ((1-a)*(1-b))*a*(1-V)*z := by rw [EA,EB,ES,Ed]; ring
  have E3 : B*s-(B-A)*d = ((1-a)*(1-b))*(1-V)*(1+a*z) := by rw [EA,EB,ES,Ed]; ring
  have EM : M = b*(1-(1-b)*V)+a*(1-b)*(1-V)*(1-(1-a)*z) := by
    rw [hM,he,EA,EB,ES,Ed]
    ring
  have bound := ci a b V z ha0 ha1 hb0 hb1 hv0 hv1 hz0 hz1
  have iden := ms_inactive_id (k:=K) (m:=M)
    (sub_pos.mpr ha1) (sub_pos.mpr hb1) (sub_pos.mpr hv1) (sub_pos.mpr hz1) hd
  dsimp only at iden
  have factor := mul_pos (mul_pos (mul_pos (sub_pos.mpr ha1)
    (sub_pos.mpr hv1)) (sub_pos.mpr hz1)) hd
  apply le_of_sub_nonneg
  apply nonneg_of_mul_nonneg_left _ factor
  unfold scaled
  rw [hval, E1, E2, E3, Eg, EA, iden, EM]
  exact bound

lemma ms_active (cg : Gcert K) (p : Seller A B d)
    (hds : d ≤ s) (hs1 : s < 1) (he : e = 1-B+B*s)
    (hM : M = (B-A)*d+(1-B)*e) (hM0 : 0 ≤ M) (hn : 0 < n A M K (g A B d 1)) :
    (B-A)*(1-d)*n A M K (g A B d 1)+(1-B)*(1-e)*scaled A B d K M s ≤ 1 := by
  obtain ⟨hw,hval⟩ := ms_n_pos hn
  have hA := p.a
  have hB := p.a.trans p.ab
  have hwle : g A B d 1 ≤ g A B d s := by
    have num : A*(g A B d s-g A B d 1) = (B-A)*(1-s) := by
      unfold g
      field_simp
      ring
    exact le_of_sub_nonneg (nonneg_of_mul_nonneg_right
      (num.symm ▸ (mul_pos (sub_pos.mpr p.ab) (sub_pos.mpr hs1)).le) hA)
  have hws := hw.trans_le hwle
  have hsval : n A M K (g A B d s) = K-M/(A*(g A B d s)) := by
    unfold n
    rw [if_pos hws]
    apply max_eq_right
    have hle := div_le_div_of_nonneg_left hM0 (mul_pos hA hw)
      (mul_le_mul_of_nonneg_left hwle hA.le)
    linarith only [hval,hn,hle]
  let a := 1-A/B
  let b := 1-B
  let x := (1-d)*B/A
  let t := (1-s)/(1-d)
  let y := x*t
  have ha0 : 0 < a := sub_pos.mpr ((div_lt_one hB).mpr p.ab)
  have ha1 : a < 1 := sub_lt_self _ (div_pos hA hB)
  have hb0 : 0 < b := sub_pos.mpr p.b
  have hb1 : b < 1 := sub_lt_self _ hB
  have h1d := sub_pos.mpr p.c1
  have h1s := sub_pos.mpr hs1
  have hx0 : 0 < x := div_pos (mul_pos h1d hB) hA
  have hx1 : x < 1 := sub_pos.mp hw
  have ht0 : 0 < t := div_pos h1s h1d
  have ht1 : t ≤ 1 := (div_le_one h1d).mpr (by linarith only [hds])
  have hyx : y ≤ x := mul_le_of_le_one_right hx0.le ht1
  have htd : 0 < 1+a*x-y := by linarith only [hyx,hx1,mul_pos ha0 hx0]
  have htu : 0 < 1-x+a*y := by
    have hy0 : 0 < y := mul_pos hx0 ht0
    exact add_pos (sub_pos.mpr hx1) (mul_pos ha0 hy0)
  have EA : A = (1-a)*(1-b) := by unfold a b; field_simp; ring
  have EB : B = 1-b := by unfold b; ring
  have Ed : d = 1-(1-a)*x := by unfold a x; field_simp; ring
  have ES : s = 1-(1-a)*y := by unfold y t a x; field_simp; ring
  have Eg : g A B d s = 1-x+a*y := by
    unfold g y t a x
    field_simp
    ring
  have E1 : (B-A)*(1-d) = A*a*x := by rw [EA,EB,Ed]; ring
  have E2 : (1-B)*(1-e) = A*b*y := by rw [he,EA,EB,ES]; ring
  have E3 : (B-A)*(s-d) = A*a*(x-y) := by rw [EA,EB,Ed,ES]; ring
  have E4 : B*s-(B-A)*d = A*(1+a*x-y) := by rw [EA,EB,ES,Ed]; ring
  have EM : M = 1-A-A*(a*x+b*y) := by rw [hM,he,EA,EB,ES,Ed]; ring
  have bound := cg a b x t ha0 ha1 hb0 hb1 hx0 hx1 ht0 ht1
  have iden := ms_active_id (k:=K) (m:=M) (b:=b) hA (sub_pos.mpr hx1) htu htd
  dsimp only at iden
  have factor := mul_pos (mul_pos (sub_pos.mpr hx1) htd) htu
  apply le_of_sub_nonneg
  apply nonneg_of_mul_nonneg_left _ factor
  unfold scaled
  rw [hval, hsval, E1, E2, E3, E4, Eg]
  have Eg1 : g A B d 1 = 1-x := rfl
  rw [Eg1]
  rw [iden, EM, EA]
  exact bound

lemma ms_both_zero (p : Seller A B d) (hds : d ≤ s) (hs1 : s < 1)
    (he : e = 1-B+B*s) (hM : M = (B-A)*d+(1-B)*e)
    (hz : n A M K (g A B d s) = 0) (hK6 : K ≤ 6) :
    (1-B)*(1-e)*scaled A B d K M s ≤ 1 := by
  have hB := p.a.trans p.ab
  have hs := p.c0.trans_le hds
  have hq := sub_pos.mpr p.ab
  have hb := sub_pos.mpr p.b
  have he0 : 0 < e := by rw [he]; exact add_pos hb (mul_pos hB hs)
  have he1 : e ≤ 1 := by
    rw [he]
    linarith only [mul_nonneg hB.le (sub_nonneg.mpr hs1.le)]
  have hmle : (1-B)*e ≤ M := by
    rw [hM]
    exact le_add_of_nonneg_left (mul_pos hq p.c0).le
  have hd : 0 < B*s-(B-A)*d := by
    linarith only [mul_pos p.a p.c0,mul_nonneg hB.le (sub_nonneg.mpr hds)]
  have hdd : B*s-(B-A)*d ≤ B*s := sub_le_self _ (mul_pos hq p.c0).le
  have neg := div_le_div_of_nonneg_left (mul_pos hb he0).le hd hdd
  have ne2 := div_le_div_of_nonneg_right hmle hd.le
  have top := n_shading hB p.b le_rfl he0 he1 (le_refl ((1-B)*e)) hK6
  have C : g B 1 e 1 = s := by unfold g; rw [he]; field_simp; ring
  rw [C, mul_one] at top
  apply le_trans _ top
  apply mul_le_mul_of_nonneg_left _ (mul_nonneg hb.le (sub_nonneg.mpr he1))
  unfold scaled n
  rw [if_pos hs]
  apply le_max_of_le_right
  change K - (M - (B-A)*(s-d)*n A M K (g A B d s))/(B*s-(B-A)*d) ≤ _
  rw [hz, mul_zero, sub_zero]
  exact sub_le_sub_left (neg.trans ne2) _

theorem main_scaled {K : ℝ} (_hK0 : 0 ≤ K) (hK : K ≤ 17/3)
    (ci : Icert K) (cg : Gcert K) : MainScaled K := by
  intro A B d s e M p hds hs1 he hM
  have hK6 : K ≤ 6 := by linarith only [hK]
  have hB := p.a.trans p.ab
  have he0 : 0 < e := by
    rw [he]
    exact add_pos (sub_pos.mpr p.b) (mul_pos hB (p.c0.trans_le hds))
  have hm : (B-A)*d ≤ M := by
    rw [hM]
    exact le_add_of_nonneg_right (mul_pos (sub_pos.mpr p.b) he0).le
  have hM0 := (mul_pos (sub_pos.mpr p.ab) p.c0).le.trans hm
  rcases le_total (scaled A B d K M s) 0 with hs0 | hs0
  · rw [max_eq_left hs0,mul_zero,add_zero]
    have top := n_shading p.a p.ab p.b.le p.c0 p.c1.le hm hK6
    rw [mul_one] at top
    exact top.trans p.b.le
  rw [max_eq_right hs0]
  rcases (ms_n_nonneg A M K (g A B d 1)).eq_or_lt with hn | hn
  · rw [← hn,mul_zero,zero_add]
    rcases (ms_n_nonneg A M K (g A B d s)).eq_or_lt with hns | hns
    · exact ms_both_zero p hds hs1 he hM hns.symm hK6
    · exact ms_inactive ci p hds hs1 he hM hns
  · exact ms_active cg p hds hs1 he hM hM0 hn

def Kstar := (1-Lstar)/Lstar

lemma plus_witness : (6825:ℝ)/45478 ≤ Lstar := by
  apply le_csSup family_bdd
  refine ⟨5/8,3/4,52/87,64/29,?_,?_,?_,?_⟩
  · constructor <;> norm_num
  · norm_num [h]
  · norm_num [g]
  · norm_num [loss, mean, g]

lemma Lstar_pos : 0 < Lstar := by linarith [Lstar_lower]
lemma Kstar_nonneg : 0 ≤ Kstar := by
  have hne : Family.Nonempty := by
    refine ⟨(24:ℝ)/161, 3/5,3/4,2/3,2,?_,?_,?_,?_⟩
    · constructor <;> norm_num
    · norm_num [h]
    · norm_num [g]
    · norm_num [loss, mean, g]
  have hone : Lstar ≤ 1 := by
    unfold Lstar
    apply csSup_le hne
    rintro _ ⟨A, B, c, v, p, he, hg, rfl⟩
    have hv : 1 < v := he ▸ one_lt_h p
    unfold loss
    rw [div_le_iff₀ (family_den p hv hg)]
    have h1 := sub_pos.mpr p.ab
    have h2 := sub_pos.mpr p.b
    have h3 := sub_pos.mpr (p.c1.trans hv)
    have h4 := sub_pos.mpr hv
    have h5 := p.m0
    have h6 := p.a
    have h7 := p.c0
    have hn1 : 0 ≤ (B-A)*(v-c)*(mean A B c/(A*g A B c v)) := by positivity
    have hn2 : 0 ≤ (1-B)*(v-1)*(mean A B c/(A*c)) := by positivity
    linarith only [hv, hn1, hn2]
  exact div_nonneg (sub_nonneg.mpr hone) Lstar_pos.le

lemma Kstar_upper : Kstar ≤ 17/3 := by
  unfold Kstar
  rw [div_le_iff₀ Lstar_pos]
  linarith [plus_witness]

def Diagonal (K : ℝ) : Prop :=
  ∀ a b x : ℝ, 0 < a → a < 1 → 0 < b → b < 1 → 0 < x → x < 1 → 0 ≤ Gpoly K a b x 1

lemma G_diag_identity {a b x K p m : ℝ} (hx : 0 < 1-x) (hd : 0 < 1-x+a*x)
    (hp : p = (1-a)*(1-b)) (hm : m = 1-p-p*(a*x+b*x)) :
    Gpoly K a b x 1 =
      (1-K*p*(a*x+b*x) + m*(a*x/(1-x)+b*x/(1-x+a*x))) * ((1-x)*(1-x+a*x)^2) := by
  unfold Gpoly
  dsimp only
  rw [hm,hp]
  field_simp
  ring

lemma scaled_h (p : Seller A B d) (_hd : d < e) (he : 0 < e) (he' : e = 1-B+B*d) :
    h B (d/e) = 1/e := by
  have hb := sub_pos.mpr p.b
  unfold h
  field_simp
  linarith only [he']

lemma diagonal_of_family {a b x p d e M : ℝ} (ha : 0 < a) (ha1 : a < 1) (hb : 0 < b)
    (hb1 : b < 1) (hx : 0 < x) (hx1 : x < 1)
    (hp : p = (1-a)*(1-b)) (hd : d = 1-x+a*x) (he : e = 1-p*x)
    (hm : M = 1-p-p*(a*x+b*x)) :
    0 ≤ 1-Kstar*p*(a*x+b*x) + M*(a*x/(1-x)+b*x/d) := by
  have hp0 : 0 < p := hp ▸ mul_pos (sub_pos.mpr ha1) (sub_pos.mpr hb1)
  have hD : 0 < d := hd ▸ add_pos (sub_pos.mpr hx1) (mul_pos ha hx)
  have hd1 : d < 1 := by rw [hd]; nlinarith only [mul_pos (sub_pos.mpr ha1) hx]
  have he' : e = 1-(1-b)+(1-b)*d := by rw [he,hp,hd]; ring
  have hde : d < e := by rw [he']; linarith only [mul_pos hb (sub_pos.mpr hd1)]
  have he0 := hD.trans hde
  have hpB : p < 1-b := by rw [hp]; linarith only [mul_pos ha (sub_pos.mpr hb1)]
  have hB1 := sub_lt_self (1:ℝ) hb
  have S : Seller p (1-b) d := ⟨hp0,hpB,hB1,hD,hd1⟩
  have S' : Seller p (1-b) (d/e) :=
    ⟨hp0,hpB,hB1,div_pos hD he0,(div_lt_one he0).mpr hde⟩
  have hscale := scaled_h S hde he0 he'
  have hv : 1 < 1/e := hscale ▸ one_lt_h S'
  have hg : g p (1-b) (d/e) (1/e) = (1-x)/e := by
    rw [g_scale hp0 he0]
    congr 1
    unfold g
    field_simp
    rw [hp,hd]
    ring
  have hg0 : 0 < g p (1-b) (d/e) (1/e) := by rw [hg]; exact div_pos (sub_pos.mpr hx1) he0
  have hh := Lstar_le S' hscale hg0
  unfold loss at hh
  rw [div_le_iff₀ (family_den S' hv hg0)] at hh
  have hm' : mean p (1-b) (d/e) = M/e := by
    unfold mean
    field_simp
    rw [he,hm,hp,hd]
    ring
  have hm1 : ((1-b)-p)*(1/e-d/e) = p*a*x/e := by
    field_simp
    rw [hp,hd]
    ring
  have hm2 : (1-(1-b))*(1/e-1) = p*b*x/e := by
    field_simp
    rw [he]
    ring
  have hu : 0 < 1-x := sub_pos.mpr hx1
  rw [hm', hm1, hm2, hg] at hh
  have hL := Lstar_pos
  unfold Kstar
  apply nonneg_of_mul_nonneg_left _ hL
  apply nonneg_of_mul_nonneg_left _ (show 0 < 1/e by positivity)
  have E : (1 - (1-Lstar)/Lstar*p*(a*x+b*x) + M*(a*x/(1-x)+b*x/d))*Lstar*(1/e) =
       Lstar*(1/e + p*a*x/e*(1 + M/e/(p*((1-x)/e))) + p*b*x/e*(1+M/e/(p*(d/e)))) -
         (p*a*x/e+p*b*x/e) := by
    field_simp
    ring
  rw [E]
  exact sub_nonneg.mpr hh

theorem diagonal : Diagonal Kstar := by
  intro a b x ha ha1 hb hb1 hx hx1
  have hx' := sub_pos.mpr hx1
  have hd := add_pos hx' (mul_pos ha hx)
  let p := (1-a)*(1-b)
  let m := 1-p-p*(a*x+b*x)
  rw [G_diag_identity (p:=p) (m:=m) hx' hd rfl rfl]
  exact mul_nonneg (diagonal_of_family ha ha1 hb hb1 hx hx1 rfl rfl rfl rfl)
    (mul_nonneg hx'.le (sq_nonneg _))

theorem prop11_of_certificates (ci : Icert Kstar) (cg : Gcert Kstar) :
    (∀ A B c : ℝ, Seller A B c → N A B c Lstar 1 ≤ 1) ∧ Nine Lstar ∧ Ten Lstar :=
  ⟨n_at_one, nine_of_interior (interior_of_scaled
    (main_scaled Kstar_nonneg Kstar_upper ci cg) Lstar_pos), ten_star⟩

#print axioms diagonal
#print axioms prop11_of_certificates

/- An elementary sum-of-squares proof of the inactive certificate.
   It holds on 0 ≤ a,b,V,z ≤ 1 and for all K ≤ 6. -/
def ms_quadr (b k : ℝ) :=
    1+k+b^2*(1+4*k)+4*k^2*b*(1-b)-6*b*(1-b)*(1+2*k)+(1+2*k)*(3*b/2-1/8)

lemma ms_quadr_nonneg {k : ℝ} (b : ℝ) (hk0 : 0 ≤ k) (hk1 : k ≤ 1) :
    0 ≤ ms_quadr b k := by
  let A := -4*k^2+16*k+7
  let B := 4*k^2-9*k-9/2
  have hj := sub_nonneg.mpr hk1
  have hA : 0 < A := by unfold A; nlinarith [mul_nonneg hk0 hj]
  have iden : 16*A*ms_quadr b k =
      4*(2*A*b+B)^2 + 17*(1-k)^4 + 52*k*(1-k)^3 +
        10*k^2*(1-k)^2 + 172*k^3*(1-k) + 133*k^4 := by
    unfold ms_quadr A B
    ring
  apply nonneg_of_mul_nonneg_right _ (show 0 < 16*A by positivity)
  rw [iden]
  positivity

lemma ms_amgm {b H S V : ℝ} (hb : 0 ≤ b) (hH : 0 ≤ H) (hS : 0 ≤ S) (hV : 0 ≤ V) :
    0 ≤ S^2 + b^3*H^2*V^2 - H*S*V*(3*b/2-1/8) := by
  by_cases h : b ≤ 1/16
  · have hneg : 3*b/2-1/8 ≤ 0 := by linarith
    exact sub_nonneg.mpr (le_trans
      (mul_nonpos_of_nonneg_of_nonpos (show 0 ≤ H*S*V by positivity) hneg)
      (by positivity))
  · have hz : 0 ≤ b-1/16 := sub_nonneg.mpr (le_of_not_ge h)
    have e : S^2 + b^3*H^2*V^2 - H*S*V*(3*b/2-1/8) =
        (S-H*V*(3*b/4-1/16))^2 + H^2*V^2*(b-1/4)^2*(b-1/16) := by ring
    rw [e]
    positivity

lemma ms_gap {a z : ℝ} (ha : 0 ≤ a) (hz : 0 ≤ z) (hz1 : z ≤ 1) :
    0 ≤ 1-(1-a)*z-(1-a)*(1-z)*(1+2*(a*z))^2 ∧
    0 ≤ a*(1-(1-a)*z)^2-4*((1-a)*(1-z))*(a*z)^2 := by
  have ht := sub_nonneg.mpr hz1
  have hd : 0 ≤ 1-z+a*z := by positivity
  constructor
  · have e : 1-(1-a)*z-(1-a)*(1-z)*(1+2*(a*z))^2 =
        a*((2*z-1)^2+4*a*z*(1-z)*(1-z+a*z)) := by ring
    rw [e]
    positivity
  · have e : a*(1-(1-a)*z)^2-4*((1-a)*(1-z))*(a*z)^2 =
        a*(1-z-a*z)^2+4*(a*z)*(1-z)*a*(1-z+a*z) := by ring
    rw [e]
    positivity

lemma ms_ipoly_decomp (K a b V z : ℝ) :
    let k := a*z
    let X := (1-a)*(1-z)
    let H := 1+2*k
    let S := 1-V
    let T := 1-(1-a)*z
    Ipoly K a b V z =
       X*S*V*ms_quadr b k +
       X*(S^2+b^3*H^2*V^2-H*S*V*(3*b/2-1/8)) +
       X*(k*S^2 + (6-K)*b*(1-b)*H*S*V + 4*k^2*b^2*S*V) +
       (T-X*H^2)*b^2*V*(S+b*V) +
       (a*T^2-4*X*k^2)*(1-b)*S*b*V := by
  dsimp only [Ipoly,ms_quadr]
  ring

theorem ms_ipoly_nonneg_six {K : ℝ} (hk : K ≤ 6) : Icert K := by
  intro a b V z ha ha1 hb hb1 hV hV1 hz hz1
  have h1a := sub_pos.mpr ha1
  have h1b := sub_pos.mpr hb1
  have h1V := sub_pos.mpr hV1
  have h1z := sub_pos.mpr hz1
  have hk6 := sub_nonneg.mpr hk
  have h0 := mul_nonneg ha.le hz
  have h1 := (mul_le_of_le_one_right ha.le hz1.le).trans ha1.le
  have hq := ms_quadr_nonneg b h0 h1
  have ham := ms_amgm hb.le (show 0 ≤ 1+2*(a*z) by positivity) h1V.le hV.le
  obtain ⟨hgap1,hgap2⟩ := ms_gap ha.le hz hz1.le
  rw [ms_ipoly_decomp]
  positivity

theorem ipoly_nonneg {K : ℝ} (hk : K ≤ 17/3) : Icert K :=
  ms_ipoly_nonneg_six (by linarith only [hk])

theorem prop11_of_active (cg : Gcert Kstar) :
    (∀ A B c : ℝ, Seller A B c → N A B c Lstar 1 ≤ 1) ∧ Nine Lstar ∧ Ten Lstar :=
  prop11_of_certificates (ipoly_nonneg Kstar_upper) cg

#print axioms prop11_of_active

end Bellam3

