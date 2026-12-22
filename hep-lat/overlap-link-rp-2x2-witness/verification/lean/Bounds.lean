import Gauge
import Mathlib.Analysis.CStarAlgebra.ContinuousFunctionalCalculus.Continuity
import Mathlib.MeasureTheory.Constructions.BorelSpace.Metrizable

/-! # det D is between 0 and 1, measurable, and continuous where X is not singular -/

open Complex Matrix MeasureTheory Finset
open scoped ComplexConjugate Matrix.Norms.L2Operator Topology

namespace Overlap

open Witness (ov Γ Γ_adj Γ_sq)

/-- V = X (X†X)^(-1/2). -/
noncomputable def V (U : Config) : Matrix (Fin 8 × Fin 2) (Fin 8 × Fin 2) ℂ := X U * cfc (fun x : ℝ => (√x)⁻¹) ((X U)ᴴ * X U)

theorem D_V (U : Config) : D U = (1 / 2 : ℂ) • (1 + V U) := rfl

theorem spec_nonneg (Y : Matrix (Fin 8 × Fin 2) (Fin 8 × Fin 2) ℂ) {x : ℝ} (hx : x ∈ spectrum ℝ (Yᴴ * Y)) : 0 ≤ x := by
  rw [(isHermitian_conjTranspose_mul_self Y).spectrum_real_eq_range_eigenvalues] at hx
  obtain ⟨i, rfl⟩ := hx
  exact eigenvalues_conjTranspose_mul_self_nonneg Y i

theorem V_norm (U : Config) : ‖V U‖ ≤ 1 := by
  set A := (X U)ᴴ * X U with hA
  have sa : IsSelfAdjoint A := isHermitian_conjTranspose_mul_self _
  have cont : ∀ f : ℝ → ℝ, ContinuousOn f (spectrum ℝ A) := fun f => (Matrix.finite_real_spectrum (A := A)).continuousOn f
  have q : IsSelfAdjoint (cfc (fun x : ℝ => (√x)⁻¹) A) := cfc_predicate _ _
  have e : (V U)ᴴ * V U = cfc (fun x : ℝ => (√x)⁻¹ * x * (√x)⁻¹) A := by
    rw [cfc_mul _ _ A (cont _) (cont _), cfc_mul _ _ A (cont _) (cont _), cfc_id' ℝ A, V, conjTranspose_mul, ← hA]
    rw [show (cfc (fun x : ℝ => (√x)⁻¹) A)ᴴ = cfc (fun x : ℝ => (√x)⁻¹) A from q]
    simp only [Matrix.mul_assoc, hA]
  have n : ‖(V U)ᴴ * V U‖ ≤ 1 := by
    rw [e]
    refine norm_cfc_le zero_le_one fun x hx => ?_
    have p : 0 ≤ x := spec_nonneg _ hx
    rcases eq_or_lt_of_le p with h | h
    · rw [← h]; simp
    · have s : √x ≠ 0 := (Real.sqrt_pos.mpr h).ne'
      have : (√x)⁻¹ * x * (√x)⁻¹ = 1 := by
        nth_rw 2 [← Real.mul_self_sqrt p]; field_simp
      rw [this]; simp
  have : ‖V U‖ * ‖V U‖ ≤ 1 := by rw [← CStarRing.norm_star_mul_self]; exact n
  nlinarith [norm_nonneg (V U)]

theorem X_cont : Continuous X := by
  refine continuous_matrix fun x y => ?_
  simp only [X, DW, Matrix.sub_apply, Matrix.smul_apply]
  have c1 : ∀ t, Continuous fun U : Config => ((U.1 t : Circle) : ℂ) := fun t => by fun_prop
  have c2 : ∀ t, Continuous fun U : Config => ((U.2 t : Circle) : ℂ) := fun t => by fun_prop
  refine Continuous.sub (Continuous.sub continuous_const (continuous_const.mul ((Continuous.add ?_ ?_).add ?_))) continuous_const
  · split_ifs
    · exact continuous_const.mul (continuous_const.mul (c1 _))
    · exact continuous_const
  · split_ifs
    · exact continuous_const.mul (continuous_const.mul (continuous_conj.comp (c1 _)))
    · exact continuous_const
  · split_ifs
    · exact (continuous_const.mul (c2 _)).add (continuous_const.mul (continuous_conj.comp (c2 _)))
    · exact continuous_const

theorem dc : Continuous fun M : Matrix (Fin 8 × Fin 2) (Fin 8 × Fin 2) ℂ => M.det := Continuous.matrix_det continuous_id

theorem A_cont : Continuous fun U => (X U)ᴴ * X U := X_cont.matrix_conjTranspose.mul X_cont

theorem A_sa (U : Config) : IsSelfAdjoint ((X U)ᴴ * X U) := isHermitian_conjTranspose_mul_self _

/-- det D is a continuous function of the fields where X is not singular. -/
theorem det_contOn : ContinuousOn (fun U => (D U).det) {U | (X U).det ≠ 0} := by
  have c : ContinuousOn (fun U => cfc (fun x : ℝ => (√x)⁻¹) ((X U)ᴴ * X U)) {U | (X U).det ≠ 0} := by
    refine ContinuousOn.cfc_of_mem_nhdsSet (s := Set.Ioi 0) _ ?_ A_cont.continuousOn (fun U _ => A_sa U) ?_
    · rw [isOpen_Ioi.mem_nhdsSet]
      refine Set.iUnion₂_subset fun U hU x hx => ?_
      refine lt_of_le_of_ne (spec_nonneg _ hx) fun e => ?_
      rw [← e, spectrum.zero_mem_iff, isUnit_iff_isUnit_det, det_mul, det_conjTranspose] at hx
      exact hx (isUnit_iff_ne_zero.mpr (mul_ne_zero (star_ne_zero.mpr hU) hU))
    · exact (Real.continuous_sqrt.continuousOn).inv₀ fun x hx => (Real.sqrt_pos.mpr hx).ne'
  have d : ContinuousOn D {U | (X U).det ≠ 0} := (continuousOn_const.add (X_cont.continuousOn.mul c)).const_smul (1 / 2 : ℂ)
  exact dc.comp_continuousOn d

/-- det D is measurable, the singular fields included. -/
theorem det_meas : Measurable fun U => (D U).det := by
  let f : ℕ → ℝ → ℝ := fun n x => √x / (|x| + 1 / (n + 1))
  have pos : ∀ (n : ℕ) (x : ℝ), 0 < |x| + 1 / ((n : ℝ) + 1) := fun n x => by positivity
  have fc : ∀ n, Continuous (f n) := fun n => by
    refine Real.continuous_sqrt.div (by fun_prop) fun x => (pos n x).ne'
  have lim : ∀ x : ℝ, 0 ≤ x → Filter.Tendsto (fun n => f n x) Filter.atTop (𝓝 (√x)⁻¹) := by
    intro x hx
    rcases eq_or_lt_of_le hx with h | h
    · rw [← h]; simp [f]
    · have t : Filter.Tendsto (fun n : ℕ => |x| + 1 / ((n : ℝ) + 1)) Filter.atTop (𝓝 (|x| + 0)) := tendsto_const_nhds.add tendsto_one_div_add_atTop_nhds_zero_nat
      have := (tendsto_const_nhds (x := √x)).div t (by rw [add_zero, abs_of_pos h]; exact h.ne')
      rw [add_zero, abs_of_pos h, Real.sqrt_div_self', one_div] at this
      refine this.congr fun n => ?_
      simp [f, abs_of_pos h]
  refine measurable_of_tendsto_metrizable (f := fun n U => ((1 / 2 : ℂ) • (1 + X U * cfc (f n) ((X U)ᴴ * X U))).det) (fun n => ?_) (tendsto_pi_nhds.mpr fun U => ?_)
  · have c : Continuous fun U => cfc (f n) ((X U)ᴴ * X U) :=
      Continuous.cfc_of_mem_nhdsSet (s := Set.univ) _ Filter.univ_mem A_cont (fun U => A_sa U) (fc n).continuousOn
    have h : Continuous fun U => (1 / 2 : ℂ) • (1 + X U * cfc (f n) ((X U)ᴴ * X U)) := by
      have h0 : Continuous fun U => (1 : Matrix (Fin 8 × Fin 2) (Fin 8 × Fin 2) ℂ) + X U * cfc (f n) ((X U)ᴴ * X U) := continuous_const.add (X_cont.mul c)
      exact h0.const_smul (1 / 2 : ℂ)
    have k := dc.comp h
    simp only [Function.comp_def] at k
    exact k.measurable
  · have c : Filter.Tendsto (fun n => cfc (f n) ((X U)ᴴ * X U)) Filter.atTop (𝓝 (cfc (fun x : ℝ => (√x)⁻¹) ((X U)ᴴ * X U))) := by
      refine tendsto_cfc_fun ?_ (Filter.Eventually.of_forall fun n => (fc n).continuousOn)
      rw [Metric.tendstoUniformlyOn_iff]
      intro ε hε
      rw [Filter.eventually_all_finite Matrix.finite_real_spectrum]
      intro x hx
      have := (Metric.tendsto_nhds.mp (lim x (spec_nonneg _ hx))) ε hε
      simpa only [dist_comm] using this
    have h : Filter.Tendsto (fun n => (1 / 2 : ℂ) • (1 + X U * cfc (f n) ((X U)ᴴ * X U))) Filter.atTop (𝓝 (D U)) :=
      (tendsto_const_nhds.add (tendsto_const_nhds.mul c)).const_smul _
    have k := (dc.tendsto (D U)).comp h
    simp only [Function.comp_def] at k
    exact k

/-- X† and X have the same partial isometry, up to the adjoint. -/
theorem V_adj (Y : Matrix (Fin 8 × Fin 2) (Fin 8 × Fin 2) ℂ) (f : ℝ → ℝ) : Yᴴ * cfc f (Y * Yᴴ) = cfc f (Yᴴ * Y) * Yᴴ := by
  classical
  have h1 : IsSelfAdjoint (Yᴴ * Y) := isHermitian_conjTranspose_mul_self Y
  have h2 : IsSelfAdjoint (Y * Yᴴ) := isHermitian_mul_conjTranspose_self Y
  let s : Finset ℝ := (Matrix.finite_real_spectrum (A := Yᴴ * Y)).toFinset ∪ (Matrix.finite_real_spectrum (A := Y * Yᴴ)).toFinset
  let p : Polynomial ℝ := Lagrange.interpolate s id f
  have ev : ∀ x ∈ s, p.eval x = f x := fun x hx => Lagrange.eval_interpolate_at_node (v := id) f Function.injective_id.injOn hx
  have e1 : cfc f (Yᴴ * Y) = Polynomial.aeval (Yᴴ * Y) p := by
    rw [← cfc_polynomial p _ h1]; exact cfc_congr fun x hx => (ev x (by simp [s, hx])).symm
  have e2 : cfc f (Y * Yᴴ) = Polynomial.aeval (Y * Yᴴ) p := by
    rw [← cfc_polynomial p _ h2]; exact cfc_congr fun x hx => (ev x (by simp [s, hx])).symm
  rw [e1, e2]
  induction p using Polynomial.induction_on' with
  | add a b ha hb => rw [map_add, map_add, Matrix.mul_add, Matrix.add_mul, ha, hb]
  | monomial n c =>
    have pw : Yᴴ * (Y * Yᴴ) ^ n = (Yᴴ * Y) ^ n * Yᴴ := by
      induction n with
      | zero => simp
      | succ n ih => rw [pow_succ, pow_succ, ← Matrix.mul_assoc, ih]; simp only [Matrix.mul_assoc]
    rw [Polynomial.aeval_monomial, Polynomial.aeval_monomial, Algebra.algebraMap_eq_smul_one, smul_one_mul, smul_one_mul, Matrix.mul_smul, Matrix.smul_mul, pw]

/-! ## The sign -/

/-- γ₅ X γ₅ = X†. -/
theorem Γ_X (U : Config) : Γ * X U * Γᴴ = (X U)ᴴ := by
  have n7 : conj (0.7 : ℂ) = 0.7 := by rw [show (0.7 : ℂ) = ((0.7 : ℝ) : ℂ) by push_cast; norm_num, conj_ofReal]
  have n1 : ∀ s : Fin 8, ¬ s = s + 1 := by decide
  have n2 : ∀ s : Fin 8, ¬ s = s + 1 + 1 := by decide
  have sc : ∀ t, conj (sign t) = sign t := fun t => by unfold sign; split_ifs <;> simp
  rw [Γ_adj]
  ext ⟨s, p⟩ ⟨t, q⟩
  rw [Γ, mul_diagonal, diagonal_mul, conjTranspose_apply, Complex.star_def]
  simp only [X, DW, Matrix.sub_apply, Matrix.smul_apply, Matrix.one_apply, smul_eq_mul]
  by_cases h : s = t
  · subst h
    simp only [n1, if_true, if_false]
    fin_cases p <;> fin_cases q <;> simp [γ₁, n7, Complex.conj_ofNat] <;> ring
  · have h' : ¬ t = s := fun e => h e.symm
    have d1 : ¬ ((s, p) : Fin 8 × Fin 2) = (t, q) := fun e => h (Prod.mk.inj e).1
    have d2 : ¬ ((t, q) : Fin 8 × Fin 2) = (s, p) := fun e => h' (Prod.mk.inj e).1
    simp only [h, h', d1, d2, if_false]
    by_cases a : t = s + 1
    · subst a
      simp only [n2, if_true, if_false]
      fin_cases p <;> fin_cases q <;> simp [γ₀, sc, Complex.conj_ofNat]
    · by_cases b : s = t + 1
      · subst b
        simp only [a, if_true, if_false]
        fin_cases p <;> fin_cases q <;> simp [γ₀, sc, Complex.conj_ofNat]
      · simp only [a, b, if_false]; simp

/-- γ₅ V γ₅ = V†. -/
theorem Γ_V (U : Config) : Γ * V U * Γᴴ = (V U)ᴴ := by
  have g : Γᴴ * Γ = 1 := by rw [Γ_adj, Γ_sq]
  have g' : Γ * Γᴴ = 1 := by rw [Γ_adj, Γ_sq]
  have q : (cfc (fun x : ℝ => (√x)⁻¹) ((X U)ᴴ * X U))ᴴ = cfc (fun x : ℝ => (√x)⁻¹) ((X U)ᴴ * X U) :=
    (cfc_predicate (fun x : ℝ => (√x)⁻¹) ((X U)ᴴ * X U) : IsSelfAdjoint _)
  have a : X U * (X U)ᴴ = Γ * ((X U)ᴴ * X U) * Γᴴ := by
    have h := Γ_X U
    have h2 : Γ * (X U)ᴴ * Γᴴ = X U := by
      rw [← h, show Γ * (Γ * X U * Γᴴ) * Γᴴ = (Γ * Γ) * X U * (Γᴴ * Γᴴ) by simp only [Matrix.mul_assoc], Γ_adj, Γ_sq, Matrix.one_mul, Matrix.mul_one]
    calc X U * (X U)ᴴ = (Γ * (X U)ᴴ * Γᴴ) * (Γ * X U * Γᴴ) := by rw [h2, h]
      _ = Γ * ((X U)ᴴ * (Γᴴ * Γ) * X U) * Γᴴ := by simp only [Matrix.mul_assoc]
      _ = _ := by rw [g, Matrix.mul_one]
  rw [V, conjTranspose_mul, q, ← V_adj, a, Witness.cfc_conj g g' (isHermitian_conjTranspose_mul_self _)]
  generalize cfc (fun x : ℝ => (√x)⁻¹) ((X U)ᴴ * X U) = w
  rw [← Γ_X, show Γ * X U * Γᴴ * (Γ * w * Γᴴ) = Γ * (X U * (Γᴴ * Γ) * w) * Γᴴ by simp only [Matrix.mul_assoc], g, Matrix.mul_one]

/-- **0 ≤ det D ≤ 1**, as a real number. -/
theorem det_range (U : Config) : (D U).det.im = 0 ∧ 0 ≤ (D U).det.re ∧ ‖(D U).det‖ ≤ 1 := by
  let f : ℝ → ℂ := fun r => (1 + (r : ℂ) • V U).det
  have fc : Continuous f := by
    have : Continuous fun r : ℝ => (1 : Matrix (Fin 8 × Fin 2) (Fin 8 × Fin 2) ℂ) + (r : ℂ) • V U :=
      continuous_const.add (Complex.continuous_ofReal.smul continuous_const)
    have k := dc.comp this
    simp only [Function.comp_def] at k
    exact k
  have real : ∀ r, (f r).im = 0 := by
    intro r
    have g : Γ.det * Γᴴ.det = 1 := by rw [← det_mul, Γ_adj, Γ_sq, det_one]
    have e : (1 + (r : ℂ) • V U)ᴴ = Γ * (1 + (r : ℂ) • V U) * Γᴴ := by
      rw [conjTranspose_add, conjTranspose_one, conjTranspose_smul, ← Γ_V, Matrix.mul_add, Matrix.add_mul, Matrix.mul_one, Γ_adj, Γ_sq, Matrix.mul_smul,
        Matrix.smul_mul, Complex.star_def, conj_ofReal]
    have h : conj (f r) = f r := by
      show star _ = _
      rw [← det_conjTranspose, e, det_mul, det_mul]; linear_combination (1 + (r : ℂ) • V U).det * g
    exact Complex.conj_eq_iff_im.mp h
  have ne : ∀ r ∈ Set.Ico (0 : ℝ) 1, f r ≠ 0 := by
    intro r hr
    have n : ‖-((r : ℂ) • V U)‖ < 1 := by
      rw [norm_neg, norm_smul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hr.1]
      calc r * ‖V U‖ ≤ r * 1 := mul_le_mul_of_nonneg_left (V_norm U) hr.1
        _ < 1 := by linarith [hr.2]
    have u := isUnit_one_sub_of_norm_lt_one n
    rw [sub_neg_eq_add, isUnit_iff_isUnit_det] at u
    exact u.ne_zero
  have pos : ∀ r ∈ Set.Ico (0 : ℝ) 1, 0 ≤ (f r).re := by
    intro r hr
    by_contra h
    rw [not_le] at h
    have c : ContinuousOn (fun r => (f r).re) (Set.Icc 0 r) := (Complex.continuous_re.comp fc).continuousOn
    have f0 : (f 0).re = 1 := by simp [f]
    obtain ⟨s, hs, e⟩ := intermediate_value_Icc' hr.1 c ⟨h.le, by rw [f0]; exact zero_le_one⟩
    exact ne s ⟨hs.1, hs.2.trans_lt hr.2⟩ (Complex.ext e (real s))
  have one : 0 ≤ (f 1).re := by
    have cl : IsClosed {r : ℝ | 0 ≤ (f r).re} := isClosed_le continuous_const (Complex.continuous_re.comp fc)
    have := cl.closure_subset_iff.mpr pos
    rw [closure_Ico zero_ne_one] at this
    exact this ⟨zero_le_one, le_rfl⟩
  have e : (D U).det = (((1 / 2 : ℝ) ^ 16 : ℝ) : ℂ) * f 1 := by
    rw [D_V, det_smul]; simp [f, Fintype.card_prod]
  refine ⟨?_, ?_, ?_⟩
  · rw [e, im_ofReal_mul, real, mul_zero]
  · rw [e, re_ofReal_mul]; exact mul_nonneg (by positivity) one
  · refine Witness.det_le_one _ fun i => (Witness.row_le _ i).trans ?_
    have n : ‖D U‖ ≤ 1 := by
      rw [D_V, norm_smul]
      have := norm_add_le (1 : Matrix (Fin 8 × Fin 2) (Fin 8 × Fin 2) ℂ) (V U)
      have := V_norm U
      have o : ‖(1 : Matrix (Fin 8 × Fin 2) (Fin 8 × Fin 2) ℂ)‖ = 1 := norm_one
      have h : ‖(1 / 2 : ℂ)‖ = 1 / 2 := by norm_num
      rw [h]; linarith
    nlinarith [norm_nonneg (D U)]

end Overlap

#print axioms Overlap.det_range
#print axioms Overlap.det_meas
#print axioms Overlap.det_contOn
