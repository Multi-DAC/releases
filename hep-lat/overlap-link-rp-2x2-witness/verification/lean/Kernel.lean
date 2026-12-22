import Mean
import Period

/-! # K i j, the mean of det D over the circle, from its values at n angles -/

open Complex Matrix Finset MeasureTheory
open scoped Real

namespace Witness

theorem mean_periodic {F : ℝ → ℂ} (hF : Function.Periodic F (2 * π)) (m : ℕ) (hm : 0 < m) {n : ℕ} (hn : 0 < n) :
    mean (m * n) (fun θ => F (m * θ)) = mean n F := by
  have hm' : (m : ℝ) ≠ 0 := by positivity
  have hn' : (n : ℝ) ≠ 0 := by positivity
  have a : ∀ k : ℕ, F (m * (2 * π * k / (m * n : ℕ))) = F (2 * π * k / n) := by
    intro k; congr 1; push_cast; field_simp
  have b : ∀ r : ℕ, ∑ k ∈ range (r * n), F (2 * π * k / n) = r * ∑ k ∈ range n, F (2 * π * k / n) := by
    intro r
    induction r with
    | zero => simp
    | succ r ih =>
      rw [add_mul, one_mul, sum_range_add, ih]
      have : ∀ k ∈ range n, F (2 * π * ((r * n + k : ℕ) : ℝ) / n) = F (2 * π * k / n) := by
        intro k _
        rw [show 2 * π * ((r * n + k : ℕ) : ℝ) / n = 2 * π * k / n + r * (2 * π) by push_cast; field_simp; ring]
        exact hF.nat_mul r _
      rw [sum_congr rfl this]; push_cast; ring
  simp only [mean, a, b]
  have : (m : ℂ) ≠ 0 := by exact_mod_cast hm.ne'
  have : (n : ℂ) ≠ 0 := by exact_mod_cast hn.ne'
  push_cast; field_simp

theorem circleMean_periodic {F : ℝ → ℂ} (hF : Function.Periodic F (2 * π)) (hc : Continuous F) (m : ℕ) (hm : 0 < m) :
    circleMean (fun θ => F (m * θ)) = circleMean F := by
  have hm' : (m : ℝ) ≠ 0 := by positivity
  have p := hF.intervalIntegral_add_zsmul_eq m 0 fun _ _ => hc.intervalIntegrable _ _
  rw [circleMean, circleMean, intervalIntegral.integral_comp_mul_left _ hm']
  simp only [zero_add, zsmul_eq_mul, Int.cast_natCast, mul_zero] at p ⊢
  rw [p]
  have : (m : ℂ) ≠ 0 := by exact_mod_cast hm.ne'
  rw [Complex.real_smul]; push_cast; field_simp

variable (i j : Fin 2)

/-- The kernel of the release: the mean over the twist φ of the determinant of the overlap matrix. -/
noncomputable def K : ℂ := circleMean fun φ => (D i j φ).det

theorem det_cont : Continuous fun φ => (D i j φ).det := by
  have h : Continuous ((fun θ => (D i j (8 * θ)).det) ∘ fun x : ℝ => x / 8) := (det_continuous i j).comp (by fun_prop)
  exact h.congr fun φ => congrArg (fun t => (D i j t).det) (by ring : 8 * (φ / 8) = φ)

/-- **From n angles to the circle.** If 16(2d + 1) < 8n, the mean of det D over n equally spaced angles is within 2ε(d) of K. -/
theorem K_close {d n : ℕ} (h : 16 * (1 + d * 2) < 8 * n) : ‖mean n (fun φ => (D i j φ).det) - K i j‖ ≤ 2 * ε d := by
  have m := mean_long i j h
  have p := det_periodic i j
  have e1 := mean_periodic p 8 (by norm_num) (n := n) (by omega)
  have e2 := circleMean_periodic p (det_cont i j) 8 (by norm_num)
  push_cast at e1 e2
  rwa [e1, e2] at m

theorem ε_26 : ε 26 ≤ 6 / 10 ^ 13 := by
  have s : √0.993 ≤ 1 := Real.sqrt_le_one.mpr (by norm_num)
  have d : δ 26 ≤ 56 / 10 ^ 15 := by
    have h : √0.993 * 0.3183 ^ (26 + 1) / (1 - 0.3183) ≤ 1 * 0.3183 ^ (26 + 1) / (1 - 0.3183) := by
      apply div_le_div_of_nonneg_right _ (by norm_num); exact mul_le_mul_of_nonneg_right s (by positivity)
    exact h.trans (by norm_num)
  have n := δ_nonneg 26
  have h : ε 26 ≤ 16 * (1 + 0.662 * (56 / 10 ^ 15)) ^ 15 * (0.662 * (56 / 10 ^ 15)) := by unfold ε; gcongr
  exact h.trans (by norm_num)

/-- With 108 angles the error is at most 1.2e-12. -/
theorem K_108 : ‖mean 108 (fun φ => (D i j φ).det) - K i j‖ ≤ 12 / 10 ^ 13 :=
  (K_close i j (d := 26) (by norm_num)).trans (by linarith [ε_26])

end Witness

#print axioms Witness.K_108
