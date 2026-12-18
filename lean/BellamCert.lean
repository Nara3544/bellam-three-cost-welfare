import BellamReserve

/-!
# Certificates for every seller with at most three cost points

* `cert_mk3`, `cert_mk2`, `cert_mk1`: certificates for the normalized
  three-, two- and one-point sellers. The three-point one uses the verified
  premises `prop11_premises` (inequalities (9), (10) and `N(1) ≤ 1`) as
  theorems, not as assumptions.
* `cert_sameDist`, `cert_affine`: certificates transfer along equal cost laws
  and along the normalization `x ↦ k + s x` (shift by the least cost, scale).
* `cert_all`: every `Seller3` has a certificate for `Lstar`.
-/

open MeasureTheory Set Filter Topology Function
open scoped ENNReal

namespace Bellam3

/-! ## Integrating the loss bounds -/

lemma lint_four (ν : Measure ℝ) {a1 a2 a3 a4 : ℝ} (h1 : 0 ≤ a1) (h2 : 0 ≤ a2) (h3 : 0 ≤ a3)
    (h4 : 0 ≤ a4) (v y2 y3 y4 : ℝ) :
    ∫⁻ R, ENNReal.ofReal ((if v ≤ R then a1 else 0) + (if R ≤ y2 then a2 else 0) +
      (if R ≤ y3 then a3 else 0) + (if R ≤ y4 then a4 else 0)) ∂ν =
    ENNReal.ofReal a1 * ν (Ici v) + ENNReal.ofReal a2 * ν (Iic y2) +
      ENNReal.ofReal a3 * ν (Iic y3) + ENNReal.ofReal a4 * ν (Iic y4) := by
  have e : ∀ R, ENNReal.ofReal ((if v ≤ R then a1 else 0) + (if R ≤ y2 then a2 else 0) +
      (if R ≤ y3 then a3 else 0) + (if R ≤ y4 then a4 else 0)) =
      ENNReal.ofReal (if v ≤ R then a1 else 0) + ENNReal.ofReal (if R ≤ y2 then a2 else 0) +
      ENNReal.ofReal (if R ≤ y3 then a3 else 0) + ENNReal.ofReal (if R ≤ y4 then a4 else 0) := by
    intro R
    have t1 := ind_nonneg (P := v ≤ R) h1
    have t2 := ind_nonneg (P := R ≤ y2) h2
    have t3 := ind_nonneg (P := R ≤ y3) h3
    have t4 := ind_nonneg (P := R ≤ y4) h4
    rw [ENNReal.ofReal_add (by positivity) t4, ENNReal.ofReal_add (by positivity) t3,
      ENNReal.ofReal_add t1 t2]
  simp_rw [e]
  rw [lintegral_add_left (((meas_ge _ _).add (meas_le _ _)).add (meas_le _ _)),
    lintegral_add_left ((meas_ge _ _).add (meas_le _ _)), lintegral_add_left (meas_ge _ _),
    lint_ge, lint_le, lint_le, lint_le]

lemma lint_two (ν : Measure ℝ) {a1 a2 : ℝ} (h1 : 0 ≤ a1) (h2 : 0 ≤ a2) (v y2 : ℝ) :
    ∫⁻ R, ENNReal.ofReal ((if v ≤ R then a1 else 0) + (if R ≤ y2 then a2 else 0)) ∂ν =
    ENNReal.ofReal a1 * ν (Ici v) + ENNReal.ofReal a2 * ν (Iic y2) := by
  have e : ∀ R, ENNReal.ofReal ((if v ≤ R then a1 else 0) + (if R ≤ y2 then a2 else 0)) =
      ENNReal.ofReal (if v ≤ R then a1 else 0) + ENNReal.ofReal (if R ≤ y2 then a2 else 0) :=
    fun R => ENNReal.ofReal_add (ind_nonneg h1) (ind_nonneg h2)
  simp_rw [e]
  rw [lintegral_add_left (meas_ge _ _), lint_ge, lint_le]

lemma ofReal_loss {fb w l : ℝ} (h : fb - w ≤ l) :
    ENNReal.ofReal fb ≤ ENNReal.ofReal w + ENNReal.ofReal l :=
  (ENNReal.ofReal_le_ofReal (by linarith)).trans ENNReal.ofReal_add_le

/-! ## The normalized three-point seller -/

section three
variable {A B c : ℝ} (p : Seller A B c)
include p

lemma lb3R_measurable : Measurable fun q : ℝ × ℝ => lb3R A B c q.1 q.2 := by
  have mα : Measurable (α3 A B c) := by
    unfold α3
    exact Measurable.ite measurableSet_Iic (by fun_prop)
      (Measurable.ite measurableSet_Iic (by fun_prop) measurable_const)
  have mβ : Measurable (β3 A B c) := by
    unfold β3; exact Measurable.ite measurableSet_Ioc (by fun_prop) measurable_const
  have mγ : Measurable (γ3 B c) := by
    unfold γ3; exact Measurable.ite measurableSet_Ioc (by fun_prop) measurable_const
  have mδ : Measurable (δ3 A B c) := by
    unfold δ3; exact Measurable.ite measurableSet_Ioi (by fun_prop) measurable_const
  have mg : Measurable (g A B c) := by unfold g; fun_prop
  have mg₂ : Measurable (g₂ B) := by unfold g₂; fun_prop
  have mg₁ : Measurable (g₁ A) := by unfold g₁; fun_prop
  unfold lb3R
  refine (((Measurable.ite (measurableSet_le measurable_fst measurable_snd)
    (mα.comp measurable_fst) measurable_const).add (Measurable.ite
    (measurableSet_le measurable_snd (mg.comp measurable_fst)) (mβ.comp measurable_fst)
    measurable_const)).add (Measurable.ite (measurableSet_le measurable_snd
    (mg₂.comp measurable_fst)) (mγ.comp measurable_fst) measurable_const)).add
    (Measurable.ite (measurableSet_le measurable_snd (mg₁.comp measurable_fst))
    (mδ.comp measurable_fst) measurable_const)

/-- The certificate for the normalized three-point seller at `L = Lstar`. -/
theorem cert_mk3 : Nonempty (Certificate (mk3 A B c p) Lstar) := by
  obtain ⟨-, h9, h10⟩ := prop11_premises
  have hl := Lstar_seventh
  have hL : 0 ≤ Lstar := by linarith
  let Law := mkResLaw (F0 := N A B c Lstar) (fun _ _ hxy => N_mono p hl hxy)
    (fun x hx => by rw [N_eq_T (hx.trans p.c0.le)]; unfold T; rw [if_neg (not_lt.mpr hx)])
    (fun x => N_le_one p hl x)
  haveI := Law.prob
  refine ⟨{
    ν := Law.ν, prob := Law.prob, K := Icc 0 1, hK := measurableSet_Icc,
    hνK := Law.hsupp, hK0 := fun R hR => hR.1,
    lb := fun q => ENNReal.ofReal (lb3R A B c q.1 q.2),
    hlb := ENNReal.measurable_ofReal.comp (lb3R_measurable p),
    loss := fun v hv R hR a hb => ofReal_loss (mk3_loss p hv hR.1 hR.2 hb),
    avg := fun v hv => ?_ }⟩
  show ∫⁻ R, ENNReal.ofReal (lb3R A B c v R) ∂Law.ν ≤ _
  unfold lb3R
  rw [lint_four Law.ν (α3_nonneg p hv) (β3_nonneg p) (γ3_nonneg p) (δ3_nonneg p),
    Law.hIci, Law.hIic, Law.hIic, Law.hIic]
  have e1 := Law.hP1 v
  have n1 : 0 ≤ α3 A B c v * (1 - Law.P v) := mul_nonneg (α3_nonneg p hv) (by linarith)
  have n2 : 0 ≤ β3 A B c v * Law.Q (g A B c v) := mul_nonneg (β3_nonneg p) (Law.hQ0 _)
  have n3 : 0 ≤ γ3 B c v * Law.Q (g₂ B v) := mul_nonneg (γ3_nonneg p) (Law.hQ0 _)
  have n4 : 0 ≤ δ3 A B c v * Law.Q (g₁ A v) := mul_nonneg (δ3_nonneg p) (Law.hQ0 _)
  rw [← ENNReal.ofReal_mul (α3_nonneg p hv), ← ENNReal.ofReal_mul (β3_nonneg p),
    ← ENNReal.ofReal_mul (γ3_nonneg p), ← ENNReal.ofReal_mul (δ3_nonneg p),
    ← ENNReal.ofReal_add n1 n2, ← ENNReal.ofReal_add (add_nonneg n1 n2) n3,
    ← ENNReal.ofReal_add (add_nonneg (add_nonneg n1 n2) n3) n4]
  exact ENNReal.ofReal_le_ofReal (mk3_expect p hl h9 h10 Law.P Law.Q Law.hP Law.hQ hv)

end three

/-! ## The normalized two-point seller -/

section two
variable {C : ℝ} (h0 : 0 < C) (h1 : C < 1)
include h0 h1

lemma lb2R_measurable : Measurable fun q : ℝ × ℝ => lb2R C q.1 q.2 := by
  have mα : Measurable (α2 C) := by
    unfold α2; exact Measurable.ite measurableSet_Iic (by fun_prop) measurable_const
  have mδ : Measurable (δ2 C) := by
    unfold δ2; exact Measurable.ite measurableSet_Ioi (by fun_prop) measurable_const
  have mg₁ : Measurable (g₁ C) := by unfold g₁; fun_prop
  unfold lb2R
  exact (Measurable.ite (measurableSet_le measurable_fst measurable_snd)
    (mα.comp measurable_fst) measurable_const).add (Measurable.ite
    (measurableSet_le measurable_snd (mg₁.comp measurable_fst)) (mδ.comp measurable_fst)
    measurable_const)

theorem cert_mk2 : Nonempty (Certificate (mk2 C h0 h1) Lstar) := by
  have hl := Lstar_seventh
  have hL : 0 ≤ Lstar := by linarith
  have hm : (0:ℝ) ≤ 1 - C := by linarith
  let Law := mkResLaw (F0 := T C (1 - C) Lstar) (fun _ _ hxy => T_mono h0 hL hm le_rfl hxy)
    (fun x hx => by unfold T; rw [if_neg (not_lt.mpr hx)])
    (fun x => T_le_one h0 hm hL x)
  haveI := Law.prob
  refine ⟨{
    ν := Law.ν, prob := Law.prob, K := Icc 0 1, hK := measurableSet_Icc,
    hνK := Law.hsupp, hK0 := fun R hR => hR.1,
    lb := fun q => ENNReal.ofReal (lb2R C q.1 q.2),
    hlb := ENNReal.measurable_ofReal.comp (lb2R_measurable h0 h1),
    loss := fun v hv R hR a hb => ofReal_loss (mk2_loss h0 h1 hv hR.1 hR.2 hb),
    avg := fun v hv => ?_ }⟩
  show ∫⁻ R, ENNReal.ofReal (lb2R C v R) ∂Law.ν ≤ _
  unfold lb2R
  rw [lint_two Law.ν (α2_nonneg h0 h1 hv) (δ2_nonneg h0 h1), Law.hIci, Law.hIic]
  have e1 := Law.hP1 v
  rw [← ENNReal.ofReal_mul (α2_nonneg h0 h1 hv), ← ENNReal.ofReal_mul (δ2_nonneg h0 h1),
    ← ENNReal.ofReal_add (mul_nonneg (α2_nonneg h0 h1 hv) (by linarith))
      (mul_nonneg (δ2_nonneg h0 h1) (Law.hQ0 _))]
  exact ENNReal.ofReal_le_ofReal (mk2_expect h0 h1 hl Law.P Law.Q Law.hP Law.hQ hv)

end two

/-! ## The one-point seller -/

theorem cert_mk1 (L : ℝ) (hL : 0 ≤ L) : Nonempty (Certificate mk1 L) := by
  refine ⟨{
    ν := Measure.dirac 0, prob := inferInstance, K := {0},
    hK := measurableSet_singleton 0, hνK := by simp, hK0 := fun R hR => by rw [hR],
    lb := fun _ => 0, hlb := measurable_const,
    loss := fun v hv R hR a hb => ?_, avg := fun v hv => by simp }⟩
  rw [mem_singleton_iff] at hR; subst hR
  rw [add_zero]
  exact ENNReal.ofReal_le_ofReal (mk1_loss hv hb)

/-! ## Transfers -/

theorem cert_sameDist {S T : Seller3} {L : ℝ} (h : SameDist S T) (C : Certificate S L) :
    Nonempty (Certificate T L) :=
  ⟨{
    ν := C.ν, prob := C.prob, K := C.K, hK := C.hK, hνK := C.hνK, hK0 := C.hK0,
    lb := C.lb, hlb := C.hlb,
    loss := fun v hv R hR a hb => by
      rw [← h.firstBest, ← h.welfare]; exact C.loss v hv R hR a (h.bestResponse.mpr hb),
    avg := fun v hv => by rw [← h.firstBest]; exact C.avg v hv }⟩

theorem cert_affine {S : Seller3} {L k s : ℝ} (hk : 0 ≤ k) (hs : 0 < s) (hL : 0 ≤ L)
    (C : Certificate S L) : Nonempty (Certificate (affine k s hk hs S) L) := by
  haveI := C.prob
  have hmap : Measurable fun R : ℝ => k + s * R := by fun_prop
  have hinv : ∀ u : ℝ, (k + s * u - k) / s = u := fun u => by field_simp; ring
  let lb' : ℝ × ℝ → ℝ≥0∞ := fun q =>
    if k ≤ q.1 then ENNReal.ofReal s * C.lb ((q.1 - k) / s, (q.2 - k) / s) else 0
  have hlb' : Measurable lb' :=
    Measurable.ite (measurableSet_le measurable_const measurable_fst)
      (measurable_const.mul (C.hlb.comp (by fun_prop))) measurable_const
  have hK' : MeasurableSet {R' : ℝ | (R' - k) / s ∈ C.K} :=
    (by fun_prop : Measurable fun R' : ℝ => (R' - k) / s) C.hK
  refine ⟨{
    ν := C.ν.map (fun R => k + s * R),
    prob := Measure.isProbabilityMeasure_map hmap.aemeasurable,
    K := {R' | (R' - k) / s ∈ C.K}, hK := hK',
    hνK := ?_, hK0 := ?_, lb := lb', hlb := hlb', loss := ?_, avg := ?_ }⟩
  · rw [Measure.map_apply hmap hK'.compl]
    have : (fun R => k + s * R) ⁻¹' {R' : ℝ | (R' - k) / s ∈ C.K}ᶜ = C.Kᶜ := by
      ext R; simp [hinv, mul_div_cancel_left₀ _ hs.ne']
    rw [this]; exact C.hνK
  · intro R' hR'
    have h1 := C.hK0 _ hR'
    have : 0 ≤ R' - k := by
      have := mul_nonneg h1 hs.le; rwa [div_mul_cancel₀ _ hs.ne'] at this
    linarith
  · intro v hv R' hR' a hb
    by_cases hkv : k ≤ v
    · obtain ⟨u, rfl⟩ : ∃ u, v = k + s * u := ⟨(v - k) / s, by field_simp; ring⟩
      obtain ⟨R, rfl⟩ : ∃ R, R' = k + s * R := ⟨(R' - k) / s, by field_simp; ring⟩
      obtain ⟨a0, rfl⟩ : ∃ a0 : Option ℝ, a = a0.map (fun p => k + s * p) :=
        ⟨a.map (fun p => (p - k) / s), by
          cases a with
          | none => rfl
          | some p => simp only [Option.map_some, Option.some.injEq]; field_simp; ring⟩
      have hu : 0 ≤ u := by
        have : 0 ≤ s * u := by linarith
        exact nonneg_of_mul_nonneg_right (by linarith) hs
      have hR : R ∈ C.K := by
        have := hR'; simp only [mem_setOf_eq, hinv] at this; exact this
      have h0 := C.loss u hu R hR a0 (affine_bestResponse hk hs S hb)
      show _ ≤ _ + lb' (k + s * u, k + s * R)
      simp only [lb', if_pos hkv, hinv]
      rw [affine_firstBest, affine_welfare,
        ENNReal.ofReal_add hk (mul_nonneg hs.le (S.firstBest_nonneg hu)),
        ENNReal.ofReal_add hk (mul_nonneg hs.le (S.welfare_nonneg hu a0)),
        ENNReal.ofReal_mul hs.le, ENNReal.ofReal_mul hs.le, add_assoc, ← mul_add]
      gcongr
    · have hlow : ∀ i, v ≤ (affine k s hk hs S).c i := fun i => by
        show v ≤ k + s * S.c i
        have := mul_nonneg hs.le (S.c_nonneg i); linarith
      show _ ≤ _ + lb' (v, R')
      simp only [lb', if_neg hkv, add_zero]
      exact ENNReal.ofReal_le_ofReal (firstBest_le_welfare_of_low _ hlow hb)
  · intro v hv
    rw [lintegral_map (f := fun R => lb' (v, R)) (hlb'.comp measurable_prodMk_left) hmap]
    by_cases hkv : k ≤ v
    · obtain ⟨u, rfl⟩ : ∃ u, v = k + s * u := ⟨(v - k) / s, by field_simp; ring⟩
      have hu : 0 ≤ u := by
        have : 0 ≤ s * u := by linarith
        exact nonneg_of_mul_nonneg_right (by linarith) hs
      simp only [lb', if_pos hkv, hinv]
      rw [lintegral_const_mul' _ _ ENNReal.ofReal_ne_top, affine_firstBest]
      calc ENNReal.ofReal s * ∫⁻ R, C.lb (u, R) ∂C.ν
          ≤ ENNReal.ofReal s * ENNReal.ofReal (L * S.firstBest u) := by gcongr; exact C.avg u hu
        _ = ENNReal.ofReal (s * (L * S.firstBest u)) := (ENNReal.ofReal_mul hs.le).symm
        _ ≤ ENNReal.ofReal (L * (k + s * S.firstBest u)) := by
            apply ENNReal.ofReal_le_ofReal; nlinarith [S.firstBest_nonneg hu]
    · simp only [lb', if_neg hkv, lintegral_zero, zero_le]

/-! ## Classification of sellers with at most three cost points -/

theorem cert_one_atom {S : Seller3} {x : ℝ} (hx : 0 ≤ x) (hE : ∀ φ, S.E φ = φ x) :
    Nonempty (Certificate S Lstar) := by
  have hL : 0 ≤ Lstar := by linarith [Lstar_seventh]
  obtain ⟨C1⟩ := cert_mk1 Lstar hL
  obtain ⟨C2⟩ := cert_affine hx one_pos hL C1
  apply cert_sameDist _ C2
  intro φ
  rw [affine_E, hE, mk1_E]; simp

theorem cert_two_atom {S : Seller3} {a b x y : ℝ} (hx : 0 ≤ x) (hxy : x < y) (ha : 0 < a)
    (hb : 0 < b) (hab : a + b = 1) (hE : ∀ φ, S.E φ = a * φ x + b * φ y) :
    Nonempty (Certificate S Lstar) := by
  have hL : 0 ≤ Lstar := by linarith [Lstar_seventh]
  have ha1 : a < 1 := by linarith
  obtain ⟨C1⟩ := cert_mk2 ha ha1
  obtain ⟨C2⟩ := cert_affine hx (sub_pos.mpr hxy) hL C1
  apply cert_sameDist _ C2
  intro φ
  rw [affine_E, hE, mk2_E]
  have : x + (y - x) * 1 = y := by ring
  simp only [mul_zero, add_zero, this]
  rw [show 1 - a = b by linarith]

theorem cert_three_atom {S : Seller3} {a b d x y z : ℝ} (hx : 0 ≤ x) (hxy : x < y) (hyz : y < z)
    (ha : 0 < a) (hb : 0 < b) (hd : 0 < d) (habd : a + b + d = 1)
    (hE : ∀ φ, S.E φ = a * φ x + b * φ y + d * φ z) : Nonempty (Certificate S Lstar) := by
  have hL : 0 ≤ Lstar := by linarith [Lstar_seventh]
  have hs : 0 < z - x := by linarith
  have p : Seller a (a + b) ((y - x) / (z - x)) :=
    ⟨ha, by linarith, by linarith, div_pos (by linarith) hs,
      (div_lt_one hs).mpr (by linarith)⟩
  obtain ⟨C1⟩ := cert_mk3 p
  obtain ⟨C2⟩ := cert_affine hx hs hL C1
  apply cert_sameDist _ C2
  intro φ
  rw [affine_E, hE, mk3_E]
  have e1 : x + (z - x) * ((y - x) / (z - x)) = y := by field_simp; ring
  have e2 : x + (z - x) * 1 = z := by ring
  simp only [mul_zero, add_zero, e1, e2]
  rw [show a + b - a = b by ring, show 1 - (a + b) = d by linarith]

theorem cert_two_terms {S : Seller3} {a b x y : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (hab : a + b = 1)
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hE : ∀ φ, S.E φ = a * φ x + b * φ y) :
    Nonempty (Certificate S Lstar) := by
  rcases ha.eq_or_lt with rfl | ha'
  · exact cert_one_atom hy (fun φ => by rw [hE]; rw [show b = 1 by linarith]; ring)
  rcases hb.eq_or_lt with rfl | hb'
  · exact cert_one_atom hx (fun φ => by rw [hE]; rw [show a = 1 by linarith]; ring)
  rcases lt_trichotomy x y with hxy | rfl | hxy
  · exact cert_two_atom hx hxy ha' hb' hab hE
  · exact cert_one_atom hx (fun φ => by rw [hE, ← add_mul, hab, one_mul])
  · exact cert_two_atom hy hxy hb' ha' (by linarith) (fun φ => by rw [hE]; ring)

theorem cert_three_terms {S : Seller3} {a b d x y z : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (hd : 0 ≤ d)
    (habd : a + b + d = 1) (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z)
    (hE : ∀ φ, S.E φ = a * φ x + b * φ y + d * φ z) : Nonempty (Certificate S Lstar) := by
  rcases ha.eq_or_lt with rfl | ha'
  · exact cert_two_terms hb hd (by linarith) hy hz (fun φ => by rw [hE]; ring)
  rcases hb.eq_or_lt with rfl | hb'
  · exact cert_two_terms ha hd (by linarith) hx hz (fun φ => by rw [hE]; ring)
  rcases hd.eq_or_lt with rfl | hd'
  · exact cert_two_terms ha hb (by linarith) hx hy (fun φ => by rw [hE]; ring)
  -- merge equal points
  by_cases exy : x = y
  · rw [← exy] at hE
    exact cert_two_terms (a := a + b) (b := d) (by positivity) hd habd hx hz
      (fun φ => by rw [hE]; ring)
  by_cases exz : x = z
  · rw [← exz] at hE
    exact cert_two_terms (a := a + d) (b := b) (by positivity) hb (by linarith) hx hy
      (fun φ => by rw [hE]; ring)
  by_cases eyz : y = z
  · rw [← eyz] at hE
    exact cert_two_terms (a := a) (b := b + d) ha (by positivity) (by linarith) hx hy
      (fun φ => by rw [hE]; ring)
  -- three distinct points with positive mass: sort them
  rcases lt_or_gt_of_ne exy with hxy | hxy <;> rcases lt_or_gt_of_ne exz with hxz | hxz <;>
    rcases lt_or_gt_of_ne eyz with hyz | hyz
  · exact cert_three_atom hx hxy hyz ha' hb' hd' habd hE
  · exact cert_three_atom hx hxz hyz ha' hd' hb' (by linarith) (fun φ => by rw [hE]; ring)
  · exact absurd (hxy.trans hyz) (not_lt.mpr hxz.le)
  · exact cert_three_atom hz hxz hxy hd' ha' hb' (by linarith) (fun φ => by rw [hE]; ring)
  · exact cert_three_atom hy hxy hxz hb' ha' hd' (by linarith) (fun φ => by rw [hE]; ring)
  · exact absurd (hxz.trans hyz) (not_lt.mpr hxy.le)
  · exact cert_three_atom hy hyz hxz hb' hd' ha' (by linarith) (fun φ => by rw [hE]; ring)
  · exact cert_three_atom hz hyz hxy hd' hb' ha' (by linarith) (fun φ => by rw [hE]; ring)

/-- Every seller with at most three cost points has a certificate for `Lstar`. -/
theorem cert_all (S : Seller3) : Nonempty (Certificate S Lstar) := by
  have hE : ∀ φ, S.E φ = S.f 0 * φ (S.c 0) + S.f 1 * φ (S.c 1) + S.f 2 * φ (S.c 2) := by
    intro φ; simp [Seller3.E, Fin.sum_univ_three]
  have hs := S.f_sum
  simp only [Fin.sum_univ_three] at hs
  exact cert_three_terms (S.f_nonneg 0) (S.f_nonneg 1) (S.f_nonneg 2) hs
    (S.c_nonneg 0) (S.c_nonneg 1) (S.c_nonneg 2) hE

end Bellam3
