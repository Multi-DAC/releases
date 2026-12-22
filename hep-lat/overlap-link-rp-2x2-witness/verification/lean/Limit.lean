import Bounds
import Haar
import Mathlib.MeasureTheory.Integral.PeakFunction

/-! # The integral over the fields, at a sharply peaked observable -/

open Complex Matrix MeasureTheory Finset Filter
open scoped ComplexConjugate Real Topology

namespace Overlap

/-- The space plaquette sum: the action reads only the space links. -/
noncomputable def S₁ (W : Links) : ℝ := ∑ t, (1 - ((W (t + 1) * (W t)⁻¹ : Circle) : ℂ).re)

theorem S_eq (U : Config) : S U = S₁ U.2 := by
  refine sum_congr rfl fun t _ => ?_
  rw [mul_comm (U.1 t), mul_inv_cancel_right]

theorem S₁_cont : Continuous S₁ := by
  unfold S₁
  refine continuous_finsetSum _ fun t _ => continuous_const.sub (Complex.continuous_re.comp (continuous_subtype_val.comp ?_))
  fun_prop

/-- det D as a function of the field, closed against unfolding. -/
noncomputable def d (U : Config) : ℂ := (D U).det

theorem d_eq (U : Config) : d U = (D U).det := rfl
theorem d_meas : Measurable d := det_meas
theorem d_range (U : Config) : (d U).im = 0 ∧ 0 ≤ (d U).re ∧ ‖d U‖ ≤ 1 := det_range U
theorem d_hol {U V W : Links} (h : ∏ t, U t = ∏ t, V t) : d (U, W) = d (V, W) := det_holonomy h
theorem d_B (i j : Fin 2) (φ : ℝ) : d (fun _ => Circle.exp (φ / 8), B i j) = (Witness.D i j φ).det := det_eq i j φ

/-- X is not singular at the four pairs, whatever the time links. -/
theorem X_ne (i j : Fin 2) (U : Links) : (X (U, B i j)).det ≠ 0 := by
  obtain ⟨φ, hφ⟩ := Circle.exp_surjective (∏ t, U t)
  have h : ∏ t, U t = ∏ _t : Fin 8, Circle.exp (φ / 8) := by
    rw [← hφ, prod_const, card_univ, Fintype.card_fin, ← Circle.exp_nsmul]; congr 1; simp; ring
  obtain ⟨g, hg⟩ := exists_gauge (W := B i j) h.symm
  rw [← hg, X_gauge, det_mul, det_mul, X_eq]
  have d1 : (Gm g).det * (Gm g)ᴴ.det = 1 := by rw [← det_mul, Gm_mul, det_one]
  have d2 : (Witness.X i j φ).det ≠ 0 := by
    intro e
    have p := congrArg Matrix.det (Witness.QHQ i j φ)
    rw [Witness.H, det_mul, det_mul, det_mul, e, det_one] at p
    simp at p
  intro e
  exact d2 (by linear_combination e - (Witness.X i j φ).det * d1)

theorem d_contAt (i j : Fin 2) (U : Links) : ContinuousAt d (U, B i j) := by
  have c : Continuous fun V => (X V).det := by
    have := dc.comp X_cont
    simp only [Function.comp_def] at this
    exact this
  have o : IsOpen {V : Config | (X V).det ≠ 0} := isOpen_ne_fun c continuous_const
  exact det_contOn.continuousAt (o.mem_nhds (X_ne i j U))

attribute [irreducible] d

/-- det D, averaged over the time links. -/
noncomputable def k (W : Links) : ℂ := ∫ U, d (U, W) ∂hr Links

theorem k_eq (W : Links) : k W = (2 * π : ℝ)⁻¹ • ∫ φ in (0 : ℝ)..2 * π, d (fun _ => Circle.exp (φ / 8), W) :=
  integral_links (fun U => d (U, W)) (d_meas.comp (measurable_id.prodMk measurable_const)) fun _ _ h => d_hol h

/-- **At the four pairs of the paper it is the kernel K.** -/
theorem k_B (i j : Fin 2) : k (B i j) = Witness.K i j := by
  rw [k_eq, Witness.K, Witness.circleMean]
  simp_rw [d_B]
  rw [Complex.real_smul]; push_cast; ring

theorem k_range (W : Links) : (k W).im = 0 ∧ 0 ≤ (k W).re ∧ ‖k W‖ ≤ 1 := by
  have e : k W = ((∫ U, (d (U, W)).re ∂hr Links : ℝ) : ℂ) := by
    rw [k, ← integral_complex_ofReal]
    refine integral_congr_ae (ae_of_all _ fun U => ?_)
    exact Complex.ext (by simp) (by simp [(d_range (U, W)).1])
  refine ⟨by rw [e, ofReal_im], ?_, ?_⟩
  · rw [e, ofReal_re]; exact integral_nonneg fun U => (d_range (U, W)).2.1
  · refine (norm_integral_le_of_norm_le_const (C := 1) (ae_of_all _ fun U => (d_range (U, W)).2.2)).trans ?_
    simp

theorem k_meas : StronglyMeasurable k := by
  have := (d_meas.stronglyMeasurable).integral_prod_left' (μ := hr Links)
  exact this

/-- The average is continuous at the four pairs. -/
theorem k_contAt (i j : Fin 2) : ContinuousAt k (B i j) := by
  refine continuousAt_of_dominated (bound := fun _ => 1) ?_ ?_ (integrable_const _) ?_
  · exact Eventually.of_forall fun W => (d_meas.comp (measurable_id.prodMk measurable_const)).aestronglyMeasurable
  · exact Eventually.of_forall fun W => ae_of_all _ fun U => (d_range (U, W)).2.2
  · refine ae_of_all _ fun U => ?_
    exact (d_contAt i j U).comp (f := fun W : Links => (U, W)) (by fun_prop)

/-- **The integral over all 16 links** of an observable of the space links. -/
theorem integral_fields (β : ℝ) (G : Links → ℂ) (Gc : Continuous G) :
    ∫ U, G U.2 * ((D U).det * Real.exp (-β * S U)) ∂haar = ∫ W, G W * (k W * Real.exp (-β * S₁ W)) ∂hr Links := by
  have S₁c := S₁_cont
  have ec : Continuous fun W : Links => ((Real.exp (-β * S₁ W) : ℝ) : ℂ) := by fun_prop
  have Gm : Continuous fun W => G W * ((Real.exp (-β * S₁ W) : ℝ) : ℂ) := Gc.mul ec
  simp_rw [← d_eq, S_eq]
  rw [haar_prod]
  have int : Integrable (fun U : Links × Links => G U.2 * (d U * ((Real.exp (-β * S₁ U.2) : ℝ) : ℂ))) ((hr Links).prod (hr Links)) := by
    have b : Integrable (fun U : Links × Links => G U.2 * ((Real.exp (-β * S₁ U.2) : ℝ) : ℂ)) ((hr Links).prod (hr Links)) :=
      (Gm.comp continuous_snd).integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)
    refine (b.bdd_mul (c := 1) d_meas.aestronglyMeasurable (ae_of_all _ fun U => (d_range U).2.2)).congr (ae_of_all _ fun U => ?_)
    simp only; ring
  rw [integral_prod_symm _ int]
  refine integral_congr_ae (ae_of_all _ fun W => ?_)
  simp only
  rw [integral_const_mul, integral_mul_const, k]

end Overlap

#print axioms Overlap.integral_fields
#print axioms Overlap.k_contAt
