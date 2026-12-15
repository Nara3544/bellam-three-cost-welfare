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

set_option synthInstance.maxHeartbeats 8000000
set_option synthInstance.maxSize 4096
set_option maxRecDepth 10000
set_option maxHeartbeats 4800000

abbrev Q3 (A : Type) := A × A × A × A
def F3 {A : Type} [AddCommMonoid A] (t : ℝ) (f : A →+ ℝ) : Q3 A →+ ℝ where
  toFun x := 1*f x.1*(1-t)^3*t^0 +
    3*f x.2.1*(1-t)^2*t^1 +
    3*f x.2.2.1*(1-t)^1*t^2 +
    1*f x.2.2.2*(1-t)^0*t^3
  map_zero' := by simp
  map_add' := by intro x y; simp; ring

def L3 {A : Type} [AddCommMonoid A] (x : Q3 A) : Q3 A :=
  (8 • x.1,
   4 • x.1 + 4 • x.2.1,
   2 • x.1 + 4 • x.2.1 + 2 • x.2.2.1,
   x.1 + 3 • x.2.1 + 3 • x.2.2.1 + x.2.2.2)

def R3 {A : Type} [AddCommMonoid A] (x : Q3 A) : Q3 A :=
  (x.1 + 3 • x.2.1 + 3 • x.2.2.1 + x.2.2.2,
   2 • x.2.1 + 4 • x.2.2.1 + 2 • x.2.2.2,
   4 • x.2.2.1 + 4 • x.2.2.2,
   8 • x.2.2.2)

theorem left3 {A : Type} [AddCommMonoid A] (t : ℝ) (f : A →+ ℝ) (x : Q3 A) :
    F3 t f (L3 x) = 8 * F3 (t/2) f x := by
  simp [F3, L3, map_nsmul, nsmul_eq_mul]
  ring

theorem right3 {A : Type} [AddCommMonoid A] (t : ℝ) (f : A →+ ℝ) (x : Q3 A) :
    F3 t f (R3 x) = 8 * F3 ((1+t)/2) f x := by
  simp [F3, R3, map_nsmul, nsmul_eq_mul]
  ring

def Qmap3 {A B : Type} (φ : A → B) (x : Q3 A) : Q3 B :=
  (φ x.1, φ x.2.1, φ x.2.2.1, φ x.2.2.2)

lemma Fmap3 {A B : Type} [AddCommMonoid A] [AddCommMonoid B] (t : ℝ)
    (φ : A → B) (f : A →+ ℝ) (g : B →+ ℝ) (r : ℝ) (h : ∀ y, g (φ y) = r * f y) (x : Q3 A) :
    F3 t g (Qmap3 φ x) = r * F3 t f x := by
  simp [F3, Qmap3, h]
  ring

def all3 {A : Type} (test : A → Bool) (x : Q3 A) : Bool :=
  test x.1 && test x.2.1 && test x.2.2.1 && test x.2.2.2

lemma all3_ok {A : Type} [AddCommMonoid A] {t : ℝ} (ht : 0 ≤ t) (ht1 : t ≤ 1)
    (test : A → Bool) (f : A →+ ℝ) (h : ∀ y, test y = true → 0 ≤ f y) (x : Q3 A)
    (hx : all3 test x = true) : 0 ≤ F3 t f x := by
  simp only [all3, Bool.and_eq_true] at hx
  have ht' := sub_nonneg.mpr ht1
  have h0 := h x.1 hx.1.1.1
  have h1 := h x.2.1 hx.1.1.2
  have h2 := h x.2.2.1 hx.1.2
  have h3 := h x.2.2.2 hx.2
  simp only [F3, AddMonoidHom.coe_mk, ZeroHom.coe_mk]
  positivity

lemma all3_ge {A : Type} [AddCommMonoid A] {t : ℝ} (ht : 0 ≤ t) (ht1 : t ≤ 1)
    (test : A → Bool) (f g : A →+ ℝ) (h : ∀ y, test y = true → g y ≤ f y) (x : Q3 A)
    (hx : all3 test x = true) : F3 t g x ≤ F3 t f x := by
  have ht' := all3_ok ht ht1 test (f-g) (fun y hy => sub_nonneg.mpr (h y hy)) x hx
  simp [F3] at ht' ⊢
  linarith only [ht']

abbrev Q4 (A : Type) := A × A × A × A × A
def F4 {A : Type} [AddCommMonoid A] (t : ℝ) (f : A →+ ℝ) : Q4 A →+ ℝ where
  toFun x := 1*f x.1*(1-t)^4*t^0 +
    4*f x.2.1*(1-t)^3*t^1 +
    6*f x.2.2.1*(1-t)^2*t^2 +
    4*f x.2.2.2.1*(1-t)^1*t^3 +
    1*f x.2.2.2.2*(1-t)^0*t^4
  map_zero' := by simp
  map_add' := by intro x y; simp; ring

def L4 {A : Type} [AddCommMonoid A] (x : Q4 A) : Q4 A :=
  (16 • x.1,
   8 • x.1 + 8 • x.2.1,
   4 • x.1 + 8 • x.2.1 + 4 • x.2.2.1,
   2 • x.1 + 6 • x.2.1 + 6 • x.2.2.1 + 2 • x.2.2.2.1,
   x.1 + 4 • x.2.1 + 6 • x.2.2.1 + 4 • x.2.2.2.1 + x.2.2.2.2)

def R4 {A : Type} [AddCommMonoid A] (x : Q4 A) : Q4 A :=
  (x.1 + 4 • x.2.1 + 6 • x.2.2.1 + 4 • x.2.2.2.1 + x.2.2.2.2,
   2 • x.2.1 + 6 • x.2.2.1 + 6 • x.2.2.2.1 + 2 • x.2.2.2.2,
   4 • x.2.2.1 + 8 • x.2.2.2.1 + 4 • x.2.2.2.2,
   8 • x.2.2.2.1 + 8 • x.2.2.2.2,
   16 • x.2.2.2.2)

theorem left4 {A : Type} [AddCommMonoid A] (t : ℝ) (f : A →+ ℝ) (x : Q4 A) :
    F4 t f (L4 x) = 16 * F4 (t/2) f x := by
  simp [F4, L4, map_nsmul, nsmul_eq_mul]
  ring

theorem right4 {A : Type} [AddCommMonoid A] (t : ℝ) (f : A →+ ℝ) (x : Q4 A) :
    F4 t f (R4 x) = 16 * F4 ((1+t)/2) f x := by
  simp [F4, R4, map_nsmul, nsmul_eq_mul]
  ring

def Qmap4 {A B : Type} (φ : A → B) (x : Q4 A) : Q4 B :=
  (φ x.1, φ x.2.1, φ x.2.2.1, φ x.2.2.2.1, φ x.2.2.2.2)

lemma Fmap4 {A B : Type} [AddCommMonoid A] [AddCommMonoid B] (t : ℝ)
    (φ : A → B) (f : A →+ ℝ) (g : B →+ ℝ) (r : ℝ) (h : ∀ y, g (φ y) = r * f y) (x : Q4 A) :
    F4 t g (Qmap4 φ x) = r * F4 t f x := by
  simp [F4, Qmap4, h]
  ring

def all4 {A : Type} (test : A → Bool) (x : Q4 A) : Bool :=
  test x.1 && test x.2.1 && test x.2.2.1 && test x.2.2.2.1 && test x.2.2.2.2

lemma all4_ok {A : Type} [AddCommMonoid A] {t : ℝ} (ht : 0 ≤ t) (ht1 : t ≤ 1)
    (test : A → Bool) (f : A →+ ℝ) (h : ∀ y, test y = true → 0 ≤ f y) (x : Q4 A)
    (hx : all4 test x = true) : 0 ≤ F4 t f x := by
  simp only [all4, Bool.and_eq_true] at hx
  have ht' := sub_nonneg.mpr ht1
  have h0 := h x.1 hx.1.1.1.1
  have h1 := h x.2.1 hx.1.1.1.2
  have h2 := h x.2.2.1 hx.1.1.2
  have h3 := h x.2.2.2.1 hx.1.2
  have h4 := h x.2.2.2.2 hx.2
  simp only [F4, AddMonoidHom.coe_mk, ZeroHom.coe_mk]
  positivity

lemma all4_ge {A : Type} [AddCommMonoid A] {t : ℝ} (ht : 0 ≤ t) (ht1 : t ≤ 1)
    (test : A → Bool) (f g : A →+ ℝ) (h : ∀ y, test y = true → g y ≤ f y) (x : Q4 A)
    (hx : all4 test x = true) : F4 t g x ≤ F4 t f x := by
  have ht' := all4_ok ht ht1 test (f-g) (fun y hy => sub_nonneg.mpr (h y hy)) x hx
  simp [F4] at ht' ⊢
  linarith only [ht']

abbrev Q5 (A : Type) := A × A × A × A × A × A
def F5 {A : Type} [AddCommMonoid A] (t : ℝ) (f : A →+ ℝ) : Q5 A →+ ℝ where
  toFun x := 1*f x.1*(1-t)^5*t^0 +
    5*f x.2.1*(1-t)^4*t^1 +
    10*f x.2.2.1*(1-t)^3*t^2 +
    10*f x.2.2.2.1*(1-t)^2*t^3 +
    5*f x.2.2.2.2.1*(1-t)^1*t^4 +
    1*f x.2.2.2.2.2*(1-t)^0*t^5
  map_zero' := by simp
  map_add' := by intro x y; simp; ring

def L5 {A : Type} [AddCommMonoid A] (x : Q5 A) : Q5 A :=
  (32 • x.1,
   16 • x.1 + 16 • x.2.1,
   8 • x.1 + 16 • x.2.1 + 8 • x.2.2.1,
   4 • x.1 + 12 • x.2.1 + 12 • x.2.2.1 + 4 • x.2.2.2.1,
   2 • x.1 + 8 • x.2.1 + 12 • x.2.2.1 + 8 • x.2.2.2.1 + 2 • x.2.2.2.2.1,
   x.1 + 5 • x.2.1 + 10 • x.2.2.1 + 10 • x.2.2.2.1 + 5 • x.2.2.2.2.1 + x.2.2.2.2.2)

def R5 {A : Type} [AddCommMonoid A] (x : Q5 A) : Q5 A :=
  (x.1 + 5 • x.2.1 + 10 • x.2.2.1 + 10 • x.2.2.2.1 + 5 • x.2.2.2.2.1 + x.2.2.2.2.2,
   2 • x.2.1 + 8 • x.2.2.1 + 12 • x.2.2.2.1 + 8 • x.2.2.2.2.1 + 2 • x.2.2.2.2.2,
   4 • x.2.2.1 + 12 • x.2.2.2.1 + 12 • x.2.2.2.2.1 + 4 • x.2.2.2.2.2,
   8 • x.2.2.2.1 + 16 • x.2.2.2.2.1 + 8 • x.2.2.2.2.2,
   16 • x.2.2.2.2.1 + 16 • x.2.2.2.2.2,
   32 • x.2.2.2.2.2)

theorem left5 {A : Type} [AddCommMonoid A] (t : ℝ) (f : A →+ ℝ) (x : Q5 A) :
    F5 t f (L5 x) = 32 * F5 (t/2) f x := by
  simp [F5, L5, map_nsmul, nsmul_eq_mul]
  ring

theorem right5 {A : Type} [AddCommMonoid A] (t : ℝ) (f : A →+ ℝ) (x : Q5 A) :
    F5 t f (R5 x) = 32 * F5 ((1+t)/2) f x := by
  simp [F5, R5, map_nsmul, nsmul_eq_mul]
  ring

def Qmap5 {A B : Type} (φ : A → B) (x : Q5 A) : Q5 B :=
  (φ x.1, φ x.2.1, φ x.2.2.1, φ x.2.2.2.1, φ x.2.2.2.2.1, φ x.2.2.2.2.2)

lemma Fmap5 {A B : Type} [AddCommMonoid A] [AddCommMonoid B] (t : ℝ)
    (φ : A → B) (f : A →+ ℝ) (g : B →+ ℝ) (r : ℝ) (h : ∀ y, g (φ y) = r * f y) (x : Q5 A) :
    F5 t g (Qmap5 φ x) = r * F5 t f x := by
  simp [F5, Qmap5, h]
  ring

def all5 {A : Type} (test : A → Bool) (x : Q5 A) : Bool :=
  test x.1 && test x.2.1 && test x.2.2.1 && test x.2.2.2.1 && test x.2.2.2.2.1 && test x.2.2.2.2.2

lemma all5_ok {A : Type} [AddCommMonoid A] {t : ℝ} (ht : 0 ≤ t) (ht1 : t ≤ 1)
    (test : A → Bool) (f : A →+ ℝ) (h : ∀ y, test y = true → 0 ≤ f y) (x : Q5 A)
    (hx : all5 test x = true) : 0 ≤ F5 t f x := by
  simp only [all5, Bool.and_eq_true] at hx
  have ht' := sub_nonneg.mpr ht1
  have h0 := h x.1 hx.1.1.1.1.1
  have h1 := h x.2.1 hx.1.1.1.1.2
  have h2 := h x.2.2.1 hx.1.1.1.2
  have h3 := h x.2.2.2.1 hx.1.1.2
  have h4 := h x.2.2.2.2.1 hx.1.2
  have h5 := h x.2.2.2.2.2 hx.2
  simp only [F5, AddMonoidHom.coe_mk, ZeroHom.coe_mk]
  positivity

lemma all5_ge {A : Type} [AddCommMonoid A] {t : ℝ} (ht : 0 ≤ t) (ht1 : t ≤ 1)
    (test : A → Bool) (f g : A →+ ℝ) (h : ∀ y, test y = true → g y ≤ f y) (x : Q5 A)
    (hx : all5 test x = true) : F5 t g x ≤ F5 t f x := by
  have ht' := all5_ok ht ht1 test (f-g) (fun y hy => sub_nonneg.mpr (h y hy)) x hx
  simp [F5] at ht' ⊢
  linarith only [ht']

/- A 6 × 4 × 5 × 4 integer tensor. The numeric effect of each bisection is
   exact: 2^n times the original polynomial on the corresponding half. -/
abbrev Box := Q5 (Q3 (Q4 (Q3 ℤ)))
def ev (a b x t : ℝ) : Box →+ ℝ :=
  F5 a (F3 b (F4 x (F3 t (Int.castAddHom ℝ))))

def lastLeast (z : Q3 ℤ) : Bool :=
  decide (z.2.2.2 ≤ z.1) && decide (z.2.2.2 ≤ z.2.1) && decide (z.2.2.2 ≤ z.2.2.1)

lemma lastLeast_ok {t : ℝ} (ht : 0 ≤ t) (ht1 : t ≤ 1)
    (z : Q3 ℤ) (h : lastLeast z = true) :
    F3 1 (Int.castAddHom ℝ) z ≤ F3 t (Int.castAddHom ℝ) z := by
  simp only [lastLeast, Bool.and_eq_true, decide_eq_true_eq] at h
  have h1 : 0 ≤ (z.1 : ℝ) - z.2.2.2 := sub_nonneg.mpr (Int.cast_le.mpr h.1.1)
  have h2 : 0 ≤ (z.2.1 : ℝ) - z.2.2.2 := sub_nonneg.mpr (Int.cast_le.mpr h.1.2)
  have h3 : 0 ≤ (z.2.2.1 : ℝ) - z.2.2.2 := sub_nonneg.mpr (Int.cast_le.mpr h.2)
  have ht' := sub_nonneg.mpr ht1
  have h1' := mul_nonneg h1 (pow_nonneg ht' 3)
  have h2' := mul_nonneg h2 (mul_nonneg (sq_nonneg (1-t)) ht)
  have h3' := mul_nonneg h3 (mul_nonneg ht' (sq_nonneg t))
  simp [F3]
  linarith only [h1',h2',h3']

def boxOk (B : Box) := all5 (all3 (all4 (all3 (fun z : ℤ => decide (0 ≤ z))))) B
def boxGE (B : Box) := all5 (all3 (all4 lastLeast)) B

lemma boxOk_ok {a b x t : ℝ} (ha : 0 ≤ a) (ha' : a ≤ 1) (hb : 0 ≤ b)
    (hb' : b ≤ 1) (hx : 0 ≤ x) (hx' : x ≤ 1) (ht : 0 ≤ t) (ht' : t ≤ 1)
    (B : Box) (h : boxOk B = true) : 0 ≤ ev a b x t B := by
  exact all5_ok ha ha' _ _ (all3_ok hb hb' _ _ (all4_ok hx hx' _ _
    (all3_ok ht ht' (fun z : ℤ => decide (0 ≤ z)) (Int.castAddHom ℝ) (fun z hz => by simpa using hz)))) B h

lemma boxGE_ok {a b x t : ℝ} (ha : 0 ≤ a) (ha' : a ≤ 1) (hb : 0 ≤ b)
    (hb' : b ≤ 1) (hx : 0 ≤ x) (hx' : x ≤ 1) (ht : 0 ≤ t) (ht' : t ≤ 1)
    (B : Box) (h : boxGE B = true) : ev a b x 1 B ≤ ev a b x t B := by
  exact all5_ge ha ha' _ _ _ (all3_ge hb hb' _ _ _ (all4_ge hx hx' _ _ _
    (lastLeast_ok ht ht'))) B h

def mix (B C : Box) (a b x t r : ℝ) : ℝ :=
  (1-r)*ev a b x t B + r*ev a b x t C

def Good (B C : Box) : Prop :=
  ∀ a b x t r : ℝ, 0 ≤ a → a ≤ 1 → 0 ≤ b → b ≤ 1 → 0 ≤ x → x ≤ 1 →
  0 ≤ t → t ≤ 1 → 0 ≤ r → r ≤ 1 → 0 ≤ mix B C a b x 1 r → 0 ≤ mix B C a b x t r

lemma positive_leaf {B C : Box} (hB : boxOk B = true) (hC : boxOk C = true) :
    Good B C := by
  intro a b x t r ha ha' hb hb' hx hx' ht ht' hr hr' _
  exact add_nonneg
    (mul_nonneg (sub_nonneg.mpr hr') (boxOk_ok ha ha' hb hb' hx hx' ht ht' B hB))
    (mul_nonneg hr (boxOk_ok ha ha' hb hb' hx hx' ht ht' C hC))

lemma endpoint_leaf {B C : Box} (hB : boxGE B = true) (hC : boxGE C = true) :
    Good B C := by
  intro a b x t r ha ha' hb hb' hx hx' ht ht' hr hr' he
  exact he.trans (add_le_add
    (mul_le_mul_of_nonneg_left (boxGE_ok ha ha' hb hb' hx hx' ht ht' B hB) (sub_nonneg.mpr hr'))
    (mul_le_mul_of_nonneg_left (boxGE_ok ha ha' hb hb' hx hx' ht ht' C hC) hr))

def La : Box → Box := L5

lemma ev_La (a b x t : ℝ) (B : Box) :
    ev a b x t (La B) = 32 * ev (a/2) b x t B := by
  unfold ev La
  exact left5 a _ B

lemma mix_La (a b x t r : ℝ) (B C : Box) :
    mix (La B) (La C) a b x t r = 32 * mix B C (a/2) b x t r := by
  unfold mix
  rw [ev_La,ev_La]
  ring

def Ra : Box → Box := R5

lemma ev_Ra (a b x t : ℝ) (B : Box) :
    ev a b x t (Ra B) = 32 * ev ((1+a)/2) b x t B := by
  unfold ev Ra
  exact right5 a _ B

lemma mix_Ra (a b x t r : ℝ) (B C : Box) :
    mix (Ra B) (Ra C) a b x t r = 32 * mix B C ((1+a)/2) b x t r := by
  unfold mix
  rw [ev_Ra,ev_Ra]
  ring

lemma split_a {B C : Box} (left : Good (La B) (La C)) (right : Good (Ra B) (Ra C)) :
    Good B C := by
  intro a b x t r ha ha' hb hb' hx hx' ht ht' hr hr' he
  rcases le_total a (1/2) with hl | hl
  · have hi := left (2*a) b x t r (by linarith) (by linarith) hb hb' hx hx' ht ht' hr hr'
    rw [mix_La, mix_La, show 2*a/2 = a by ring] at hi
    exact nonneg_of_mul_nonneg_right (hi (mul_nonneg (by norm_num) he)) (by norm_num)
  · have hi := right (2*a-1) b x t r (by linarith) (by linarith) hb hb' hx hx' ht ht' hr hr'
    rw [mix_Ra, mix_Ra, show (1+(2*a-1))/2 = a by ring] at hi
    exact nonneg_of_mul_nonneg_right (hi (mul_nonneg (by norm_num) he)) (by norm_num)

def Lb : Box → Box := Qmap5 (L3)

lemma ev_Lb (a b x t : ℝ) (B : Box) :
    ev a b x t (Lb B) = 8 * ev a (b/2) x t B := by
  unfold ev Lb
  exact Fmap5 a _ _ _ 8 (left3 b _) B

lemma mix_Lb (a b x t r : ℝ) (B C : Box) :
    mix (Lb B) (Lb C) a b x t r = 8 * mix B C a (b/2) x t r := by
  unfold mix
  rw [ev_Lb,ev_Lb]
  ring

def Rb : Box → Box := Qmap5 (R3)

lemma ev_Rb (a b x t : ℝ) (B : Box) :
    ev a b x t (Rb B) = 8 * ev a ((1+b)/2) x t B := by
  unfold ev Rb
  exact Fmap5 a _ _ _ 8 (right3 b _) B

lemma mix_Rb (a b x t r : ℝ) (B C : Box) :
    mix (Rb B) (Rb C) a b x t r = 8 * mix B C a ((1+b)/2) x t r := by
  unfold mix
  rw [ev_Rb,ev_Rb]
  ring

lemma split_b {B C : Box} (left : Good (Lb B) (Lb C)) (right : Good (Rb B) (Rb C)) :
    Good B C := by
  intro a b x t r ha ha' hb hb' hx hx' ht ht' hr hr' he
  rcases le_total b (1/2) with hl | hl
  · have hi := left a (2*b) x t r ha ha' (by linarith) (by linarith) hx hx' ht ht' hr hr'
    rw [mix_Lb, mix_Lb, show 2*b/2 = b by ring] at hi
    exact nonneg_of_mul_nonneg_right (hi (mul_nonneg (by norm_num) he)) (by norm_num)
  · have hi := right a (2*b-1) x t r ha ha' (by linarith) (by linarith) hx hx' ht ht' hr hr'
    rw [mix_Rb, mix_Rb, show (1+(2*b-1))/2 = b by ring] at hi
    exact nonneg_of_mul_nonneg_right (hi (mul_nonneg (by norm_num) he)) (by norm_num)

def Lx : Box → Box := Qmap5 (Qmap3 (L4))

lemma ev_Lx (a b x t : ℝ) (B : Box) :
    ev a b x t (Lx B) = 16 * ev a b (x/2) t B := by
  unfold ev Lx
  exact Fmap5 a _ _ _ 16 (Fmap3 b _ _ _ 16 (left4 x _)) B

lemma mix_Lx (a b x t r : ℝ) (B C : Box) :
    mix (Lx B) (Lx C) a b x t r = 16 * mix B C a b (x/2) t r := by
  unfold mix
  rw [ev_Lx,ev_Lx]
  ring

def Rx : Box → Box := Qmap5 (Qmap3 (R4))

lemma ev_Rx (a b x t : ℝ) (B : Box) :
    ev a b x t (Rx B) = 16 * ev a b ((1+x)/2) t B := by
  unfold ev Rx
  exact Fmap5 a _ _ _ 16 (Fmap3 b _ _ _ 16 (right4 x _)) B

lemma mix_Rx (a b x t r : ℝ) (B C : Box) :
    mix (Rx B) (Rx C) a b x t r = 16 * mix B C a b ((1+x)/2) t r := by
  unfold mix
  rw [ev_Rx,ev_Rx]
  ring

lemma split_x {B C : Box} (left : Good (Lx B) (Lx C)) (right : Good (Rx B) (Rx C)) :
    Good B C := by
  intro a b x t r ha ha' hb hb' hx hx' ht ht' hr hr' he
  rcases le_total x (1/2) with hl | hl
  · have hi := left a b (2*x) t r ha ha' hb hb' (by linarith) (by linarith) ht ht' hr hr'
    rw [mix_Lx, mix_Lx, show 2*x/2 = x by ring] at hi
    exact nonneg_of_mul_nonneg_right (hi (mul_nonneg (by norm_num) he)) (by norm_num)
  · have hi := right a b (2*x-1) t r ha ha' hb hb' (by linarith) (by linarith) ht ht' hr hr'
    rw [mix_Rx, mix_Rx, show (1+(2*x-1))/2 = x by ring] at hi
    exact nonneg_of_mul_nonneg_right (hi (mul_nonneg (by norm_num) he)) (by norm_num)

def Lt : Box → Box := Qmap5 (Qmap3 (Qmap4 (L3)))

lemma ev_Lt (a b x t : ℝ) (B : Box) :
    ev a b x t (Lt B) = 8 * ev a b x (t/2) B := by
  unfold ev Lt
  exact Fmap5 a _ _ _ 8 (Fmap3 b _ _ _ 8 (Fmap4 x _ _ _ 8 (left3 t _))) B

lemma mix_Lt (a b x t r : ℝ) (B C : Box) :
    mix (Lt B) (Lt C) a b x t r = 8 * mix B C a b x (t/2) r := by
  unfold mix
  rw [ev_Lt,ev_Lt]
  ring

def Rt : Box → Box := Qmap5 (Qmap3 (Qmap4 (R3)))

lemma ev_Rt (a b x t : ℝ) (B : Box) :
    ev a b x t (Rt B) = 8 * ev a b x ((1+t)/2) B := by
  unfold ev Rt
  exact Fmap5 a _ _ _ 8 (Fmap3 b _ _ _ 8 (Fmap4 x _ _ _ 8 (right3 t _))) B

lemma mix_Rt (a b x t r : ℝ) (B C : Box) :
    mix (Rt B) (Rt C) a b x t r = 8 * mix B C a b x ((1+t)/2) r := by
  unfold mix
  rw [ev_Rt,ev_Rt]
  ring

lemma split_t {B C : Box} (left : Good (Lt B) (Lt C)) (right : Good (Rt B) (Rt C)) :
    Good B C := by
  intro a b x t r ha ha' hb hb' hx hx' ht ht' hr hr' he
  have right' : ∀ z : ℝ, 1/2 ≤ z → z ≤ 1 → 0 ≤ mix B C a b x z r := by
    intro z hz hz'
    have hi := right a b x (2*z-1) r ha ha' hb hb' hx hx' (by linarith) (by linarith) hr hr'
    rw [mix_Rt, mix_Rt, show (1+(2*z-1))/2 = z by ring, show (1+(1:ℝ))/2 = 1 by ring] at hi
    exact nonneg_of_mul_nonneg_right (hi (mul_nonneg (by norm_num) he)) (by norm_num)
  rcases le_total t (1/2) with hl | hl
  · have hi := left a b x (2*t) r ha ha' hb hb' hx hx' (by linarith) (by linarith) hr hr'
    rw [mix_Lt, mix_Lt, show 2*t/2 = t by ring] at hi
    exact nonneg_of_mul_nonneg_right (hi (mul_nonneg (by norm_num) (right' (1/2) le_rfl (by norm_num)))) (by norm_num)
  · exact right' t hl ht'
def box0 : Box := ((((3240, 3240, 3240, 3240),
  (1620, 1350, 1080, 810),
  (540, 360, 180, 0),
  (0, 0, 0, 0),
  (0, 0, 0, 0)),
 ((3240, 3240, 3240, 3240),
  (1620, 1350, 1080, 810),
  (540, 360, 180, 0),
  (0, 0, 0, 0),
  (0, 0, 0, 0)),
 ((3240, 3240, 3240, 3240),
  (1620, 1440, 1260, 1080),
  (540, 420, 240, 0),
  (0, 0, 0, 0),
  (0, 0, 0, 0)),
 ((3240, 3240, 3240, 3240),
  (1620, 1620, 1620, 1620),
  (540, 540, 540, 540),
  (0, 0, 0, 0),
  (0, 0, 0, 0))),
(((3240, 3240, 3240, 3240),
  (1782, 1566, 1350, 1134),
  (648, 540, 396, 216),
  (0, 54, 54, 0),
  (0, 0, 0, 0)),
 ((3240, 3240, 3240, 3240),
  (1836, 1638, 1440, 1242),
  (720, 588, 420, 216),
  (54, 72, 54, 0),
  (0, 0, 0, 0)),
 ((3240, 3240, 3240, 3240),
  (1890, 1782, 1674, 1566),
  (792, 720, 564, 324),
  (108, 126, 90, 0),
  (0, 0, 0, 0)),
 ((3240, 3240, 3240, 3240),
  (1944, 1998, 2052, 2106),
  (864, 936, 972, 972),
  (162, 216, 216, 162),
  (0, 0, 0, 0))),
(((3240, 3240, 3240, 3240),
  (2025, 1863, 1701, 1539),
  (810, 774, 666, 486),
  (0, 135, 162, 81),
  (0, 0, 0, 0)),
 ((3240, 3240, 3240, 3240),
  (2106, 1980, 1854, 1728),
  (954, 900, 774, 576),
  (135, 216, 198, 81),
  (0, 36, 0, 0)),
 ((3240, 3240, 3240, 3240),
  (2187, 2151, 2115, 2079),
  (1098, 1116, 1026, 828),
  (270, 369, 333, 162),
  (0, 72, 36, 0)),
 ((3240, 3240, 3240, 3240),
  (2268, 2376, 2484, 2592),
  (1242, 1422, 1530, 1566),
  (405, 594, 648, 567),
  (0, 108, 108, 0))),
(((3240, 3240, 3240, 3240),
  (2349, 2241, 2133, 2025),
  (1134, 1188, 1134, 972),
  (81, 324, 378, 243),
  (0, 0, 0, 0)),
 ((3240, 3240, 3240, 3240),
  (2430, 2376, 2322, 2268),
  (1314, 1380, 1338, 1188),
  (297, 513, 531, 351),
  (0, 144, 72, 0)),
 ((3240, 3240, 3240, 3240),
  (2511, 2547, 2583, 2619),
  (1494, 1650, 1674, 1566),
  (513, 792, 828, 621),
  (0, 288, 252, 108)),
 ((3240, 3240, 3240, 3240),
  (2592, 2754, 2916, 3078),
  (1674, 1998, 2214, 2322),
  (729, 1161, 1350, 1296),
  (0, 432, 540, 324))),
(((3240, 3240, 3240, 3240),
  (2754, 2700, 2646, 2592),
  (1728, 1908, 1944, 1836),
  (486, 972, 1134, 972),
  (0, 216, 216, 0)),
 ((3240, 3240, 3240, 3240),
  (2808, 2826, 2844, 2862),
  (1872, 2112, 2208, 2160),
  (702, 1224, 1404, 1242),
  (0, 504, 504, 216)),
 ((3240, 3240, 3240, 3240),
  (2862, 2970, 3078, 3186),
  (2016, 2364, 2556, 2592),
  (918, 1548, 1800, 1674),
  (0, 792, 936, 648)),
 ((3240, 3240, 3240, 3240),
  (2916, 3132, 3348, 3564),
  (2160, 2664, 3024, 3240),
  (1134, 1944, 2376, 2430),
  (0, 1080, 1512, 1296))),
(((3240, 3240, 3240, 3240),
  (3240, 3240, 3240, 3240),
  (2700, 3060, 3240, 3240),
  (1620, 2700, 3240, 3240),
  (0, 2160, 3240, 3240)),
 ((3240, 3240, 3240, 3240),
  (3240, 3330, 3420, 3510),
  (2700, 3180, 3480, 3600),
  (1620, 2790, 3420, 3510),
  (0, 2160, 3240, 3240)),
 ((3240, 3240, 3240, 3240),
  (3240, 3420, 3600, 3780),
  (2700, 3300, 3720, 3960),
  (1620, 2880, 3600, 3780),
  (0, 2160, 3240, 3240)),
 ((3240, 3240, 3240, 3240),
  (3240, 3510, 3780, 4050),
  (2700, 3420, 3960, 4320),
  (1620, 2970, 3780, 4050),
  (0, 2160, 3240, 3240))))
def box17 : Box := ((((3240, 3240, 3240, 3240),
  (1620, 1350, 1080, 810),
  (540, 360, 180, 0),
  (0, 0, 0, 0),
  (0, 0, 0, 0)),
 ((3240, 3240, 3240, 3240),
  (1620, 840, 60, -720),
  (540, 20, -160, 0),
  (0, 0, 0, 0),
  (0, 0, 0, 0)),
 ((3240, 3240, 3240, 3240),
  (1620, 930, 240, -450),
  (540, 80, -100, 0),
  (0, 0, 0, 0),
  (0, 0, 0, 0)),
 ((3240, 3240, 3240, 3240),
  (1620, 1620, 1620, 1620),
  (540, 540, 540, 540),
  (0, 0, 0, 0),
  (0, 0, 0, 0))),
(((3240, 3240, 3240, 3240),
  (864, 648, 432, 216),
  (36, 132, 192, 216),
  (0, 54, 54, 0),
  (0, 0, 0, 0)),
 ((3240, 3240, 3240, 3240),
  (1224, 618, 12, -594),
  (312, -92, -260, -192),
  (54, 72, -48, 0),
  (0, 0, 0, 0)),
 ((3240, 3240, 3240, 3240),
  (1584, 1068, 552, 36),
  (588, 176, -48, -84),
  (108, 126, -12, 0),
  (0, 0, 0, 0)),
 ((3240, 3240, 3240, 3240),
  (1944, 1998, 2052, 2106),
  (864, 936, 972, 972),
  (162, 216, 216, 162),
  (0, 0, 0, 0))),
(((3240, 3240, 3240, 3240),
  (648, 486, 324, 162),
  (-414, -246, -150, -126),
  (0, -18, 9, 81),
  (0, 0, 0, 0)),
 ((3240, 3240, 3240, 3240),
  (1188, 756, 324, -108),
  (138, -188, -382, -444),
  (135, 114, -159, -72),
  (0, 36, 0, 0)),
 ((3240, 3240, 3240, 3240),
  (1728, 1386, 1044, 702),
  (690, 368, 142, 12),
  (270, 318, 27, 9),
  (0, 72, 36, 0)),
 ((3240, 3240, 3240, 3240),
  (2268, 2376, 2484, 2592),
  (1242, 1422, 1530, 1566),
  (405, 594, 648, 567),
  (0, 108, 108, 0))),
(((3240, 3240, 3240, 3240),
  (972, 864, 756, 648),
  (-396, -240, -192, -252),
  (81, -135, -234, -216),
  (0, 0, 0, 0)),
 ((3240, 3240, 3240, 3240),
  (1512, 1254, 996, 738),
  (294, 88, -90, -240),
  (297, 207, -234, -261),
  (0, 144, 72, 0)),
 ((3240, 3240, 3240, 3240),
  (2052, 1884, 1716, 1548),
  (984, 834, 688, 546),
  (513, 639, 267, 162),
  (0, 288, 252, 108)),
 ((3240, 3240, 3240, 3240),
  (2592, 2754, 2916, 3078),
  (1674, 1998, 2214, 2322),
  (729, 1161, 1350, 1296),
  (0, 432, 540, 324))),
(((3240, 3240, 3240, 3240),
  (1836, 1782, 1728, 1674),
  (504, 684, 720, 612),
  (486, 360, 216, 54),
  (0, 216, 216, 0)),
 ((3240, 3240, 3240, 3240),
  (2196, 2112, 2028, 1944),
  (1056, 1092, 1052, 936),
  (702, 816, 486, 324),
  (0, 504, 504, 216)),
 ((3240, 3240, 3240, 3240),
  (2556, 2562, 2568, 2574),
  (1608, 1752, 1808, 1776),
  (918, 1344, 1188, 1062),
  (0, 792, 936, 648)),
 ((3240, 3240, 3240, 3240),
  (2916, 3132, 3348, 3564),
  (2160, 2664, 3024, 3240),
  (1134, 1944, 2376, 2430),
  (0, 1080, 1512, 1296))),
(((3240, 3240, 3240, 3240),
  (3240, 3240, 3240, 3240),
  (2700, 3060, 3240, 3240),
  (1620, 2700, 3240, 3240),
  (0, 2160, 3240, 3240)),
 ((3240, 3240, 3240, 3240),
  (3240, 3330, 3420, 3510),
  (2700, 3180, 3480, 3600),
  (1620, 2790, 3420, 3510),
  (0, 2160, 3240, 3240)),
 ((3240, 3240, 3240, 3240),
  (3240, 3420, 3600, 3780),
  (2700, 3300, 3720, 3960),
  (1620, 2880, 3600, 3780),
  (0, 2160, 3240, 3240)),
 ((3240, 3240, 3240, 3240),
  (3240, 3510, 3780, 4050),
  (2700, 3420, 3960, 4320),
  (1620, 2970, 3780, 4050),
  (0, 2160, 3240, 3240))))

end Bellam3

