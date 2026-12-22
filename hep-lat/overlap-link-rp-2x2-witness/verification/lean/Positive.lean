import Limit

/-! # A positive control: without the fermions the same definition holds

The same reflection, the same half and the same action, with det D left out: ⟨(ΘF)F⟩ ≥ 0 at every β ≥ 0, for every continuous observable of the half. So the failure in
`Theorem` comes from the determinant, not from the way the reflection was written down. Osterwalder and Seiler's argument: glue the field from two
independent halves, expand the weight of the two plaquettes that cross the plane, and find a sum of squares. -/

open Complex Matrix MeasureTheory Finset Filter
open scoped ComplexConjugate Topology

namespace Overlap

/-- The expectation value in the pure gauge theory. -/
noncomputable def expectGauge (β : ℝ) (F : Config → ℂ) : ℂ := (∫ U, (Real.exp (-β * S U) : ℂ) ∂haar)⁻¹ * ∫ U, F U * Real.exp (-β * S U) ∂haar

/-- The field that is U on the half t = 1, …, 4 and the mirror image of V on the other. -/
noncomputable def glue : Config × Config →* Config where
  toFun p := (fun t => if t.val ∈ [4, 5, 6] then p.1.1 t else if t.val ∈ [0, 1, 2] then (p.2.1 (6 - t))⁻¹ else p.1.1 t,
    fun t => if 4 ≤ t.val then p.1.2 t else p.2.2 (7 - t))
  map_one' := by ext t <;> simp
  map_mul' p q := by
    ext t
    · simp only [Prod.fst_mul, Prod.snd_mul, Pi.mul_apply]; split_ifs <;> simp [mul_comm]
    · simp only [Prod.fst_mul, Prod.snd_mul, Pi.mul_apply]; split_ifs <;> rfl

theorem glue_mp : MeasurePreserving glue ((hr Config).prod (hr Config)) (hr Config) := by
  have : ((hr Config).prod (hr Config)).IsHaarMeasure := Measure.prod.instIsHaarMeasure _ _
  refine MonoidHom.measurePreserving ?_ ?_ (by rw [measure_univ, measure_univ])
  · show Continuous fun p : Config × Config => ((fun t => if t.val ∈ [4, 5, 6] then p.1.1 t else if t.val ∈ [0, 1, 2] then (p.2.1 (6 - t))⁻¹ else p.1.1 t,
      fun t => if 4 ≤ t.val then p.1.2 t else p.2.2 (7 - t)) : Config)
    refine Continuous.prodMk (continuous_pi fun t => ?_) (continuous_pi fun t => ?_) <;> split_ifs <;> fun_prop
  · intro U
    refine ⟨(U, θ U), Prod.ext (funext fun t => ?_) (funext fun t => ?_)⟩
    · show (if t.val ∈ [4, 5, 6] then U.1 t else if t.val ∈ [0, 1, 2] then ((U.1 (6 - (6 - t)))⁻¹)⁻¹ else U.1 t) = U.1 t
      rw [inv_inv, sub_sub_cancel]; split_ifs <;> rfl
    · show (if 4 ≤ t.val then U.2 t else U.2 (7 - (7 - t))) = U.2 t
      rw [sub_sub_cancel]; split_ifs <;> rfl

theorem glue_F {F : Config → ℂ} (h : InHalf F) (U V : Config) : F (glue (U, V)) = F U ∧ F (θ (glue (U, V))) = F V := by
  constructor
  · refine h _ _ (fun t ht => ?_) fun t ht => ?_
    · fin_cases ht <;> rfl
    · fin_cases ht <;> rfl
  · refine h _ _ (fun t ht => ?_) fun t ht => ?_
    · fin_cases ht <;> exact inv_inv _
    · fin_cases ht <;> rfl

/-- The action of the plaquettes inside the half. -/
noncomputable def Sin (U : Config) : ℝ := ∑ t ∈ ({4, 5, 6} : Finset (Fin 8)), (1 - ((U.2 (t + 1) * (U.2 t)⁻¹ : Circle) : ℂ).re)

/-- The four numbers of a half that its neighbours see. -/
noncomputable def edge (U : Config) : Fin 4 → ℝ := ![(U.2 4 : ℂ).re, (U.2 4 : ℂ).im, (U.2 7 : ℂ).re, (U.2 7 : ℂ).im]

theorem S_glue (U V : Config) : S (glue (U, V)) = Sin U + Sin V + 2 - ∑ a, edge U a * edge V a := by
  have c : ∀ z w : Circle, ((z * w⁻¹ : Circle) : ℂ).re = (z : ℂ).re * (w : ℂ).re + (z : ℂ).im * (w : ℂ).im := fun z w => by
    rw [Circle.coe_mul, Circle.coe_inv_eq_conj, mul_re, conj_re, conj_im]; ring
  have g : ∀ t : Fin 8, (glue (U, V)).2 t = if 4 ≤ t.val then U.2 t else V.2 (7 - t) := fun _ => rfl
  have q : ∀ f : Fin 8 → ℝ, ∑ t ∈ ({4, 5, 6} : Finset (Fin 8)), f t = f 4 + f 5 + f 6 := fun f => by
    rw [sum_insert (by decide), sum_insert (by decide), sum_singleton]; ring
  rw [S_eq, S₁, Fin.sum_univ_eight, Sin, Sin, q, q, Fin.sum_univ_four]
  simp only [c, g, edge]
  simp
  ring

@[fun_prop] theorem edge_cont (a : Fin 4) : Continuous fun U => edge U a := by
  fin_cases a <;> simp only [edge] <;> simp <;> fun_prop

theorem edge_le (U : Config) (a : Fin 4) : |edge U a| ≤ 1 := by
  have r : ∀ z : Circle, |(z : ℂ).re| ≤ 1 ∧ |(z : ℂ).im| ≤ 1 := fun z =>
    ⟨(Complex.abs_re_le_norm _).trans (by simp), (Complex.abs_im_le_norm _).trans (by simp)⟩
  fin_cases a
  · exact (r _).1
  · exact (r _).2
  · exact (r _).1
  · exact (r _).2

theorem integrable_cont {G : Type*} [TopologicalSpace G] [CompactSpace G] [MeasurableSpace G] [BorelSpace G] [SecondCountableTopology G]
    (μ : Measure G) [IsFiniteMeasure μ] {f : G → ℂ} (h : Continuous f) : Integrable f μ :=
  h.integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)

/-- One term of the expansion: a sum of squares. -/
theorem term_nonneg {f : Config → ℂ} (fc : Continuous f) (n : ℕ) {β : ℝ} (hβ : 0 ≤ β) :
    0 ≤ (∫ p : Config × Config, conj (f p.2) * f p.1 * ((((β * ∑ a, edge p.1 a * edge p.2 a) ^ n / n.factorial : ℝ)) : ℂ) ∂(hr Config).prod (hr Config)).re := by
  let m : (Fin n → Fin 4) → Config → ℂ := fun α U => f U * ((∏ i, edge U (α i) : ℝ) : ℂ)
  have mc : ∀ α, Continuous (m α) := fun α =>
    fc.mul (Complex.continuous_ofReal.comp (continuous_finsetProd _ fun i _ => edge_cont (α i)))
  have e : ∀ p : Config × Config, conj (f p.2) * f p.1 * ((((β * ∑ a, edge p.1 a * edge p.2 a) ^ n / n.factorial : ℝ)) : ℂ)
      = ∑ α, ((β ^ n / n.factorial : ℝ) : ℂ) * (m α p.1 * conj (m α p.2)) := by
    intro p
    rw [mul_pow, Fintype.sum_pow, ← mul_sum]
    simp only [m, map_mul, conj_ofReal, prod_mul_distrib]
    push_cast
    rw [mul_sum, sum_div, mul_sum, mul_sum]
    exact sum_congr rfl fun α _ => by ring
  have i : ∀ α, Integrable (fun p : Config × Config => ((β ^ n / n.factorial : ℝ) : ℂ) * (m α p.1 * conj (m α p.2))) ((hr Config).prod (hr Config)) := fun α =>
    integrable_cont _ (continuous_const.mul (((mc α).comp continuous_fst).mul (continuous_conj.comp ((mc α).comp continuous_snd))))
  simp_rw [e]
  rw [integral_finsetSum _ fun α _ => i α, Complex.re_sum]
  refine sum_nonneg fun α _ => ?_
  rw [integral_const_mul, integral_prod_mul (m α) fun V => conj (m α V), integral_conj, Complex.mul_conj, ← ofReal_mul, ofReal_re]
  exact mul_nonneg (by positivity) (Complex.normSq_nonneg _)

/-- If every term of the exponential series has an integral that is not negative, the whole has. -/
theorem series_nonneg {G : Type*} [TopologicalSpace G] [CompactSpace G] [MeasurableSpace G] [BorelSpace G] [SecondCountableTopology G]
    (μ : Measure G) [IsFiniteMeasure μ] {g : G → ℂ} (gc : Continuous g) {c : G → ℝ} (cc : Continuous c)
    (h : ∀ n : ℕ, 0 ≤ (∫ x, g x * ((c x ^ n / n.factorial : ℝ) : ℂ) ∂μ).re) : 0 ≤ (∫ x, g x * (Real.exp (c x) : ℂ) ∂μ).re := by
  obtain ⟨M, hM⟩ := isCompact_univ.exists_bound_of_continuousOn gc.continuousOn
  obtain ⟨C, hC⟩ := isCompact_univ.exists_bound_of_continuousOn cc.continuousOn
  have tc : ∀ n : ℕ, Continuous fun x => g x * ((c x ^ n / n.factorial : ℝ) : ℂ) := fun n => by fun_prop
  have bd : ∀ (n : ℕ) (x : G), ‖g x * ((c x ^ n / n.factorial : ℝ) : ℂ)‖ ≤ M * (C ^ n / n.factorial) := fun n x => by
    rw [norm_mul, Complex.norm_real, norm_div, norm_pow, Real.norm_natCast]
    exact mul_le_mul (hM x trivial) (div_le_div_of_nonneg_right (pow_le_pow_left₀ (norm_nonneg _) (hC x trivial) n) (Nat.cast_nonneg _)) (by positivity)
      ((norm_nonneg _).trans (hM x trivial))
  have li : ∀ x, HasSum (fun n : ℕ => g x * ((c x ^ n / n.factorial : ℝ) : ℂ)) (g x * (Real.exp (c x) : ℂ)) := fun x => by
    refine HasSum.mul_left _ (Complex.hasSum_ofReal.mpr ?_)
    rw [Real.exp_eq_exp_ℝ]; exact NormedSpace.expSeries_div_hasSum_exp _
  have su : Summable fun n : ℕ => M * (C ^ n / n.factorial) := (Real.summable_pow_div_factorial C).mul_left M
  have ic : Integrable (fun _ : G => ∑' n : ℕ, M * (C ^ n / n.factorial)) μ := integrable_const _
  have s : HasSum (fun n : ℕ => ∫ x, g x * ((c x ^ n / n.factorial : ℝ) : ℂ) ∂μ) (∫ x, g x * (Real.exp (c x) : ℂ) ∂μ) :=
    hasSum_integral_of_dominated_convergence (fun n _ => M * (C ^ n / n.factorial)) (fun n => (tc n).aestronglyMeasurable)
      (fun n => ae_of_all μ (bd n)) (ae_of_all μ fun _ => su) ic (ae_of_all μ li)
  exact (Complex.hasSum_re s).nonneg h

theorem kernel_nonneg {f : Config → ℂ} (fc : Continuous f) {β : ℝ} (hβ : 0 ≤ β) :
    0 ≤ (∫ p : Config × Config, conj (f p.2) * f p.1 * (Real.exp (β * ∑ a, edge p.1 a * edge p.2 a) : ℂ) ∂(hr Config).prod (hr Config)).re := by
  have gc : Continuous fun p : Config × Config => conj (f p.2) * f p.1 := by fun_prop
  have cc : Continuous fun p : Config × Config => β * ∑ a, edge p.1 a * edge p.2 a := by fun_prop
  exact series_nonneg _ gc cc fun n => term_nonneg fc n hβ

/-- **Without the fermions the same definition holds**: the pure gauge theory is link-reflection positive at every β ≥ 0. -/
theorem gauge_positive {β : ℝ} (hβ : 0 ≤ β) {F : Config → ℂ} (Fc : Continuous F) (h : InHalf F) :
    0 ≤ (expectGauge β fun U => conj (F (θ U)) * F U).re := by
  have Sc : Continuous S := by unfold S; fun_prop
  have Sinc : Continuous Sin := by unfold Sin; fun_prop
  have θc : Continuous θ := by unfold θ; fun_prop
  let f : Config → ℂ := fun U => F U * (Real.exp (-β * Sin U) : ℂ)
  have fc : Continuous f := by fun_prop
  have e : ∫ U, conj (F (θ U)) * F U * (Real.exp (-β * S U) : ℂ) ∂haar
      = ((Real.exp (-β * 2) : ℝ) : ℂ) * ∫ p : Config × Config, conj (f p.2) * f p.1 * (Real.exp (β * ∑ a, edge p.1 a * edge p.2 a) : ℂ) ∂(hr Config).prod (hr Config) := by
    have hh : (haar : Measure Config) = hr Config := rfl
    have Gc : Continuous fun U => conj (F (θ U)) * F U * (Real.exp (-β * S U) : ℂ) := by fun_prop
    have key : ∀ p : Config × Config, conj (F (θ (glue p))) * F (glue p) * (Real.exp (-β * S (glue p)) : ℂ)
        = ((Real.exp (-β * 2) : ℝ) : ℂ) * (conj (f p.2) * f p.1 * (Real.exp (β * ∑ a, edge p.1 a * edge p.2 a) : ℂ)) := fun ⟨U, V⟩ => by
      have s : Real.exp (-β * (Sin U + Sin V + 2 - ∑ a, edge U a * edge V a))
          = Real.exp (-β * 2) * (Real.exp (-β * Sin V) * Real.exp (-β * Sin U) * Real.exp (β * ∑ a, edge U a * edge V a)) := by
        rw [← Real.exp_add, ← Real.exp_add, ← Real.exp_add]; congr 1; ring
      rw [(glue_F h U V).1, (glue_F h U V).2, S_glue, s]
      simp only [f, map_mul, conj_ofReal, ofReal_mul]
      ring
    have cv := integral_map (μ := (hr Config).prod (hr Config)) glue_mp.measurable.aemeasurable Gc.aestronglyMeasurable
    rw [glue_mp.map_eq] at cv
    rw [hh]
    exact cv.trans ((integral_congr_ae (ae_of_all _ key)).trans (integral_const_mul _ _))
  have n : (∫ U, (Real.exp (-β * S U) : ℂ) ∂haar) = ((∫ U, Real.exp (-β * S U) ∂haar : ℝ) : ℂ) := integral_complex_ofReal
  rw [expectGauge, e, n, ← ofReal_inv, ← mul_assoc, ← ofReal_mul, re_ofReal_mul]
  exact mul_nonneg (mul_nonneg (inv_nonneg.mpr (integral_nonneg fun U => (Real.exp_pos _).le)) (Real.exp_pos _).le) (kernel_nonneg fc hβ)

end Overlap

#print axioms Overlap.gauge_positive
