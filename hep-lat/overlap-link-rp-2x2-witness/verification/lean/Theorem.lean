import Null
import Peak
import Positive -- the control; nothing below uses it
import Violation

/-! # Theorem 1 of the paper: the overlap fermion's measure is not link-reflection positive, at any coupling -/

open Complex Matrix MeasureTheory Finset Filter
open scoped ComplexConjugate ContDiff Real Topology

namespace Overlap

/-- The space links of the paper's two fields A₁ and A₂ on the half t = 1, …, 4: e^{0.2 i} at t = 2 for the one, at t = 3 for the other. -/
noncomputable def A (i : Fin 2) (t : Fin 8) : Circle := if t.val = 5 + i.val then Circle.exp 0.2 else 1

/-- The space links `B i j` at which the number was computed are the paper's [θA_i, Φ, A_j]: A_j on the half t = 1, …, 4 and the mirror image of A_i
on the other. -/
theorem B_eq (i j : Fin 2) (t : Fin 8) : B i j t = if 4 ≤ t.val then A j t else (θ (1, A i)).2 t := by
  fin_cases i <;> fin_cases j <;> fin_cases t <;> rfl

/-- A peak of height 1 at A i, made of the space links at t = 1, …, 4. -/
noncomputable def w (i : Fin 2) (U : Config) : ℝ := ∏ t ∈ ({4, 5, 6, 7} : Finset (Fin 8)), (1 + (((A i t)⁻¹ * U.2 t : Circle) : ℂ).re) / 2

/-- **The observable**: the difference of the n-th powers of the two peaks, a polynomial in the cosines and sines of four space links. -/
noncomputable def F (n : ℕ) (U : Config) : ℂ := ((w 0 U ^ n - w 1 U ^ n : ℝ) : ℂ)

theorem F_cont (n : ℕ) : Continuous (F n) := by
  have c : ∀ i, Continuous (w i) := fun i => by unfold w; fun_prop
  exact Complex.continuous_ofReal.comp (((c 0).pow n).sub ((c 1).pow n))

/-- It reads the space links at t = 1, …, 4 and nothing else. -/
theorem F_space (n : ℕ) (U V : Config) (h : ∀ t ∈ ({4, 5, 6, 7} : Finset (Fin 8)), U.2 t = V.2 t) : F n U = F n V := by
  have e : ∀ i, w i U = w i V := fun i => prod_congr rfl fun t ht => by rw [h t ht]
  rw [F, F, e, e]

theorem F_half (n : ℕ) : InHalf (F n) := fun U V _ h => F_space n U V h

theorem F_gauge (n : ℕ) : GaugeInvariant (F n) := by
  intro g U
  have e : (gauge g U).2 = U.2 := funext fun t => by show g t * U.2 t * (g t)⁻¹ = U.2 t; rw [mul_comm (g t), mul_inv_cancel_right]
  have e' : ∀ i, w i (gauge g U) = w i U := fun i => by rw [w, w, e]
  rw [F, F, e', e']

/-- A peak on one side of the reflection plane times a peak on the other is a peak of all eight space links. -/
theorem w_mul (i j : Fin 2) (U : Config) : w i (θ U) * w j U = p ((B i j)⁻¹ * U.2) := by
  have q : ∀ f : Fin 8 → ℝ, ∏ t ∈ ({4, 5, 6, 7} : Finset (Fin 8)), f t = f 4 * f 5 * f 6 * f 7 := fun f => by
    rw [prod_insert (by decide), prod_insert (by decide), prod_insert (by decide), prod_singleton]; ring
  have a : ∀ t : Fin 8, (θ U).2 t = U.2 (7 - t) := fun _ => rfl
  rw [w, w, q, q, p, Fin.prod_univ_eight]
  simp only [a, Pi.mul_apply, Pi.inv_apply]
  have s4 : (7 - 4 : Fin 8) = 3 := rfl
  have s5 : (7 - 5 : Fin 8) = 2 := rfl
  have s6 : (7 - 6 : Fin 8) = 1 := rfl
  have s7 : (7 - 7 : Fin 8) = 0 := rfl
  have l : A i 4 = B i j 3 ∧ A i 5 = B i j 2 ∧ A i 6 = B i j 1 ∧ A i 7 = B i j 0 := by
    fin_cases i <;> fin_cases j <;> exact ⟨rfl, rfl, rfl, rfl⟩
  have r : A j 4 = B i j 4 ∧ A j 5 = B i j 5 ∧ A j 6 = B i j 6 ∧ A j 7 = B i j 7 := by
    fin_cases i <;> fin_cases j <;> exact ⟨rfl, rfl, rfl, rfl⟩
  rw [s4, s5, s6, s7, l.1, l.2.1, l.2.2.1, l.2.2.2, r.1, r.2.1, r.2.2.1, r.2.2.2]; ring

/-- The two peaks with their signs. -/
theorem F_mul (n : ℕ) (U : Config) : conj (F n (θ U)) * F n U
    = ((p ((B 0 0)⁻¹ * U.2) ^ n + p ((B 1 1)⁻¹ * U.2) ^ n - p ((B 0 1)⁻¹ * U.2) ^ n - p ((B 1 0)⁻¹ * U.2) ^ n : ℝ) : ℂ) := by
  rw [F, F, conj_ofReal, ← ofReal_mul]; congr 1
  simp only [← w_mul, mul_pow]; ring

/-- In the angles of the links the observable is smooth, in fact real-analytic (`ω`). -/
theorem F_smooth (n : ℕ) : ContDiff ℝ ω fun a : (Fin 8 → ℝ) × (Fin 8 → ℝ) => F n (fun t => Circle.exp (a.1 t), fun t => Circle.exp (a.2 t)) := by
  have c : ∀ i, ContDiff ℝ ω fun a : (Fin 8 → ℝ) × (Fin 8 → ℝ) => w i (fun t => Circle.exp (a.1 t), fun t => Circle.exp (a.2 t)) := by
    intro i
    simp only [w, Circle.coe_mul, Circle.coe_exp]
    refine contDiff_prod fun t _ => ?_
    have e₀ : ContDiff ℝ ω fun a : (Fin 8 → ℝ) × (Fin 8 → ℝ) => a.2 t := by fun_prop
    have e : ContDiff ℝ ω fun a : (Fin 8 → ℝ) × (Fin 8 → ℝ) => cexp ((a.2 t : ℂ) * I) :=
      ((Complex.ofRealCLM.contDiff.comp e₀).mul contDiff_const).cexp
    exact (contDiff_const.add (Complex.reCLM.contDiff.comp (contDiff_const.mul e))).div_const 2
  exact Complex.ofRealCLM.contDiff.comp (((c 0).pow n).sub ((c 1).pow n))

theorem k_real (W : Links) : k W = ((k W).re : ℂ) := Complex.ext rfl (by simp [(k_range W).1])

/-- The integral over all links of a function of the space links. -/
theorem integral_real (β : ℝ) {G : Links → ℝ} (Gc : Continuous G) :
    ∫ U : Config, (G U.2 : ℂ) * ((D U).det * Real.exp (-β * S U)) ∂haar = ((∫ W, G W * g β W ∂hr Links : ℝ) : ℂ) := by
  rw [integral_fields β (fun W => (G W : ℂ)) (Complex.continuous_ofReal.comp Gc), ← integral_complex_ofReal]
  refine integral_congr_ae (ae_of_all _ fun W => ?_)
  show (G W : ℂ) * (k W * Real.exp (-β * S₁ W)) = ((G W * ((k W).re * Real.exp (-β * S₁ W)) : ℝ) : ℂ)
  rw [ofReal_mul, ofReal_mul, ← k_real]

/-- The plaquettes of the four reflected pairs have the same action. -/
theorem S₁_B (i j : Fin 2) : S₁ (B i j) = S₁ (B 0 0) := by
  rw [S₁, S₁, Fin.sum_univ_eight, Fin.sum_univ_eight]
  simp only [B]
  generalize Circle.exp 0.2 = c
  fin_cases i <;> fin_cases j <;> simp [Witness.marked]

theorem g_B (β : ℝ) (i j : Fin 2) : g β (B i j) = (Witness.K i j).re * Real.exp (-β * S₁ (B 0 0)) := by rw [g, k_B, S₁_B]

theorem g_nonneg (β : ℝ) (W : Links) : 0 ≤ g β W := mul_nonneg (k_range W).2.1 (Real.exp_pos _).le

noncomputable def z (β : ℝ) : ℝ := ∫ W, g β W ∂hr Links

theorem Z_eq (β : ℝ) : Z β = z β := by
  have h := integral_real β (G := fun _ => 1) continuous_const
  simp only [ofReal_one, one_mul] at h
  exact h

/-- The partition function is a positive number. -/
theorem z_pos (β : ℝ) : 0 < z β := by
  have e := (abs_le.mp Witness.entry_00).1
  have h : 0 < g β (B 0 0) := by rw [g_B]; exact mul_pos (by norm_num at e ⊢; linarith) (Real.exp_pos _)
  refine (integral_pos_iff_support_of_nonneg (g_nonneg β) (g_int β)).mpr (Measure.measure_pos_of_mem_nhds (hr Links) (x := B 0 0) ?_)
  exact mem_of_superset ((g_contAt β 0 0).eventually (lt_mem_nhds h)) fun W hW => ne_of_gt hW

/-- The integral of (ΘF)F, the four peaks with their signs. -/
noncomputable def Q (n : ℕ) (β : ℝ) : ℝ := J n β 0 0 + J n β 1 1 - J n β 0 1 - J n β 1 0

theorem expect_F (n : ℕ) (β : ℝ) : (expect β fun U => conj (F n (θ U)) * F n U) = (((z β)⁻¹ * Q n β : ℝ) : ℂ) := by
  have c : ∀ i j, Continuous fun W : Links => p ((B i j)⁻¹ * W) ^ n := fun i j => (p_cont.comp (continuous_const_mul _)).pow n
  have h := integral_real β (G := fun W => p ((B 0 0)⁻¹ * W) ^ n + p ((B 1 1)⁻¹ * W) ^ n - p ((B 0 1)⁻¹ * W) ^ n - p ((B 1 0)⁻¹ * W) ^ n)
    ((((c 0 0).add (c 1 1)).sub (c 0 1)).sub (c 1 0))
  have q : ∫ W, (p ((B 0 0)⁻¹ * W) ^ n + p ((B 1 1)⁻¹ * W) ^ n - p ((B 0 1)⁻¹ * W) ^ n - p ((B 1 0)⁻¹ * W) ^ n) * g β W ∂hr Links = Q n β := by
    simp only [sub_mul, add_mul]
    have i := pg_int n β
    have i₂ : Integrable (fun W => p ((B 0 0)⁻¹ * W) ^ n * g β W + p ((B 1 1)⁻¹ * W) ^ n * g β W) (hr Links) := (i 0 0).add (i 1 1)
    have i₃ : Integrable (fun W => p ((B 0 0)⁻¹ * W) ^ n * g β W + p ((B 1 1)⁻¹ * W) ^ n * g β W - p ((B 0 1)⁻¹ * W) ^ n * g β W) (hr Links) :=
      i₂.sub (i 0 1)
    rw [integral_sub i₃ (i 1 0), integral_sub i₂ (i 0 1), integral_add (i 0 0) (i 1 1)]
    rfl
  rw [expect, Z_eq, ofReal_mul, ofReal_inv, ← q, ← h]
  simp only [F_mul]

/-- v†Kv < 0 for v = (1, -1), times the weight of the pairs. -/
noncomputable def lim (β : ℝ) : ℝ := (Witness.K 0 0 + Witness.K 1 1 - Witness.K 0 1 - Witness.K 1 0).re * Real.exp (-β * S₁ (B 0 0))

theorem lim_neg (β : ℝ) : lim β < 0 := by
  have v := (abs_le.mp Witness.violation).2
  exact mul_neg_of_neg_of_pos (by norm_num at v ⊢; linarith) (Real.exp_pos _)

theorem Q_lim (β : ℝ) : Tendsto (fun n => (N n)⁻¹ * Q n β) atTop (𝓝 (lim β)) := by
  have h := (((J_lim β 0 0).add (J_lim β 1 1)).sub (J_lim β 0 1)).sub (J_lim β 1 0)
  have e : lim β = g β (B 0 0) + g β (B 1 1) - g β (B 0 1) - g β (B 1 0) := by
    rw [lim, g_B, g_B, g_B, g_B, sub_re, sub_re, add_re]; ring
  rw [e]
  exact h.congr fun n => by rw [Q]; ring

theorem Q_close (n : ℕ) {β β' : ℝ} (h : 0 ≤ β) (h' : 0 ≤ β') : |(N n)⁻¹ * Q n β - (N n)⁻¹ * Q n β'| ≤ 64 * |β - β'| := by
  have a := abs_le.mp (J_close n 0 0 h h')
  have b := abs_le.mp (J_close n 1 1 h h')
  have c := abs_le.mp (J_close n 0 1 h h')
  have d := abs_le.mp (J_close n 1 0 h h')
  rw [abs_le, Q, Q]
  constructor <;> nlinarith [a.1, a.2, b.1, b.2, c.1, c.2, d.1, d.2]

/-- All large powers give a negative integral, for all couplings in [0, b] at once. -/
theorem Q_neg (b : ℝ) : ∃ m, ∀ n ≥ m, ∀ β ∈ Set.Icc 0 b, Q n β < 0 := by
  refine isCompact_Icc.induction_on (p := fun s => ∃ m, ∀ n ≥ m, ∀ β ∈ s, Q n β < 0) ⟨0, by simp⟩ ?_ ?_ ?_
  · rintro s t st ⟨m, h⟩; exact ⟨m, fun n hn β hβ => h n hn β (st hβ)⟩
  · rintro s t ⟨m, h⟩ ⟨m', h'⟩
    exact ⟨max m m', fun n hn β hβ => hβ.elim (h n ((le_max_left _ _).trans hn) β) (h' n ((le_max_right _ _).trans hn) β)⟩
  · intro β₀ h₀
    have l := lim_neg β₀
    obtain ⟨m, hm⟩ := eventually_atTop.mp ((Q_lim β₀).eventually (gt_mem_nhds (show lim β₀ < lim β₀ / 2 by linarith)))
    refine ⟨_, inter_mem_nhdsWithin _ (Metric.ball_mem_nhds β₀ (show 0 < -lim β₀ / 128 by linarith)), m, fun n hn β hβ => ?_⟩
    have c := (abs_le.mp (Q_close n hβ.1.1 h₀.1)).2
    have r := hβ.2; rw [Metric.mem_ball, Real.dist_eq] at r
    have s : (N n)⁻¹ * Q n β < 0 := by linarith [hm n hn]
    by_contra q
    exact absurd (mul_nonneg (inv_nonneg.mpr (N_nonneg n)) (not_lt.mp q)) (not_le.mpr s)

/-- For every b, all large n make ⟨(ΘF)F⟩ of F n negative at every coupling β in [0, b]. -/
theorem expect_neg (b : ℝ) : ∃ m, ∀ n ≥ m, ∀ β ∈ Set.Icc 0 b, ∃ x : ℝ, x < 0 ∧ (expect β fun U => conj (F n (θ U)) * F n U) = x := by
  obtain ⟨m, h⟩ := Q_neg b
  exact ⟨m, fun n hn β hβ => ⟨_, mul_neg_of_pos_of_neg (inv_pos.mpr (z_pos β)) (h n hn β hβ), expect_F n β⟩⟩

/-- **Theorem 1 of the paper.** For every b there is one observable F that is real, reads only the space links at t = 1, …, 4, is gauge invariant,
and is smooth (real-analytic, even) in the angles of the links, such that ⟨(ΘF)F⟩ is a negative number at every coupling β in [0, b]. -/
theorem theorem_one (b : ℝ) : ∃ F : Config → ℂ,
    (∀ U, (F U).im = 0) ∧
    (∀ U V : Config, (∀ t ∈ ({4, 5, 6, 7} : Finset (Fin 8)), U.2 t = V.2 t) → F U = F V) ∧
    GaugeInvariant F ∧
    (ContDiff ℝ ω fun a : (Fin 8 → ℝ) × (Fin 8 → ℝ) => F (fun t => Circle.exp (a.1 t), fun t => Circle.exp (a.2 t))) ∧
    ∀ β ∈ Set.Icc 0 b, ∃ x : ℝ, x < 0 ∧ (expect β fun U => conj (F (θ U)) * F U) = x := by
  obtain ⟨m, h⟩ := expect_neg b
  exact ⟨F m, fun U => ofReal_im _, F_space m, F_gauge m, F_smooth m, h m le_rfl⟩

/-- **The measure is not link-reflection positive at any coupling β ≥ 0.** -/
theorem not_reflectionPositive {β : ℝ} (h : 0 ≤ β) : ¬ ReflectionPositive β := by
  obtain ⟨m, hm⟩ := expect_neg β
  obtain ⟨x, x0, e⟩ := hm m le_rfl β ⟨h, le_rfl⟩
  intro r
  have := r (F m) (F_cont m) (F_half m) (F_gauge m)
  rw [e, ofReal_re] at this
  exact absurd this (not_le.mpr x0)

/-- **The choice of D at singular X does not matter.** Where the kernel X is singular the paper gives D no value and `D` has one by convention. With
any other values δ of the determinant there, every expectation value is the same. -/
theorem convention {δ : Config → ℂ} (h : ∀ U, (X U).det ≠ 0 → δ U = (D U).det) (β : ℝ) (F : Config → ℂ) :
    (∫ U, δ U * Real.exp (-β * S U) ∂haar)⁻¹ * ∫ U, F U * (δ U * Real.exp (-β * S U)) ∂haar = expect β F := by
  have e : δ =ᵐ[haar] fun U => (D U).det := measure_mono_null (fun U hU => by by_contra n; exact hU (h U n)) singular_null
  have a : ∫ U, δ U * Real.exp (-β * S U) ∂haar = Z β := integral_congr_ae (e.mono fun U hU => by simp only [hU])
  have b : ∫ U, F U * (δ U * Real.exp (-β * S U)) ∂haar = ∫ U, F U * ((D U).det * Real.exp (-β * S U)) ∂haar :=
    integral_congr_ae (e.mono fun U hU => by simp only [hU])
  rw [expect, a, b]

end Overlap

#print axioms Overlap.theorem_one
#print axioms Overlap.not_reflectionPositive
#print axioms Overlap.convention
