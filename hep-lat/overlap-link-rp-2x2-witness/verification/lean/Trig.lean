import Mathlib

/-! # Trigonometric polynomials: a mean over enough equally spaced points is the mean over the circle, exactly -/

open Complex Finset MeasureTheory intervalIntegral
open scoped Real

namespace Witness

/-- θ ↦ e^{imθ}. -/
noncomputable def wave (m : ℤ) : ℝ → ℂ := fun θ => cexp (m * θ * I)

/-- Trigonometric polynomials of degree at most N. -/
noncomputable def trig (N : ℕ) : Submodule ℂ (ℝ → ℂ) := Submodule.span ℂ (wave '' {m | m.natAbs ≤ N})

theorem wave_mem {m : ℤ} {N : ℕ} (h : m.natAbs ≤ N) : wave m ∈ trig N := Submodule.subset_span ⟨m, h, rfl⟩

theorem trig_mono {N M : ℕ} (h : N ≤ M) : trig N ≤ trig M :=
  Submodule.span_mono (Set.image_mono fun _ hm => le_trans hm h)

theorem const_mem (c : ℂ) (N : ℕ) : (fun _ => c) ∈ trig N := by
  have h := (trig N).smul_mem c (wave_mem (m := 0) (N := N) (by simp))
  convert h using 1; ext θ; simp [wave]

theorem trig_mul {N M : ℕ} {f g : ℝ → ℂ} (hf : f ∈ trig N) (hg : g ∈ trig M) : f * g ∈ trig (N + M) := by
  have h := Submodule.mul_mem_mul hf hg
  rw [trig, trig, Submodule.span_mul_span] at h
  refine Submodule.span_mono ?_ h
  rintro _ ⟨_, ⟨m, hm, rfl⟩, _, ⟨k, hk, rfl⟩, rfl⟩
  refine ⟨m + k, (Int.natAbs_add_le m k).trans (add_le_add hm hk), ?_⟩
  ext θ; simp only [wave, Pi.mul_apply, ← Complex.exp_add]; congr 1; push_cast; ring

theorem trig_prod {ι : Type*} (s : Finset ι) {N : ℕ} {f : ι → ℝ → ℂ} (h : ∀ i ∈ s, f i ∈ trig N) : ∏ i ∈ s, f i ∈ trig (#s * N) := by
  classical
  induction s using Finset.induction_on with
  | empty => rw [prod_empty, card_empty, zero_mul]; exact const_mem 1 0
  | insert a s ha ih =>
    rw [prod_insert ha, card_insert_of_notMem ha, add_mul, one_mul, add_comm]
    exact trig_mul (h a (mem_insert_self a s)) (ih fun i hi => h i (mem_insert_of_mem hi))

/-- The determinant of an n x n matrix of trigonometric polynomials of degree N has degree at most nN. -/
theorem trig_det {n : Type*} [Fintype n] [DecidableEq n] {N : ℕ} {A : ℝ → Matrix n n ℂ}
    (h : ∀ i j, (fun θ => A θ i j) ∈ trig N) : (fun θ => (A θ).det) ∈ trig (Fintype.card n * N) := by
  have e : (fun θ => (A θ).det) = ∑ σ : Equiv.Perm n, ((Equiv.Perm.sign σ : ℤ) : ℂ) • ∏ i, fun θ => A θ (σ i) i := by
    ext θ; simp [Matrix.det_apply', Finset.prod_apply]
  rw [e]
  exact Submodule.sum_mem _ fun σ _ => Submodule.smul_mem _ _ (trig_prod univ fun i _ => h (σ i) i)

/-- The mean of f over K equally spaced angles. -/
noncomputable def mean (K : ℕ) (f : ℝ → ℂ) : ℂ := (K : ℂ)⁻¹ * ∑ k ∈ range K, f (2 * π * k / K)

/-- The mean of f over the circle. -/
noncomputable def circleMean (f : ℝ → ℂ) : ℂ := (2 * π : ℂ)⁻¹ * ∫ θ in (0 : ℝ)..2 * π, f θ

theorem wave_continuous (m : ℤ) : Continuous (wave m) := by unfold wave; fun_prop

theorem trig_continuous {N : ℕ} {f : ℝ → ℂ} (hf : f ∈ trig N) : Continuous f := by
  induction hf using Submodule.span_induction with
  | mem x h => obtain ⟨m, -, rfl⟩ := h; exact wave_continuous m
  | zero => exact continuous_const
  | add f g _ _ hf hg => exact hf.add hg
  | smul c f _ hf => exact hf.const_smul c

theorem mean_wave {K : ℕ} {m : ℤ} (h : m.natAbs < K) : mean K (wave m) = if m = 0 then 1 else 0 := by
  have hK : (K : ℂ) ≠ 0 := by exact_mod_cast (Nat.zero_lt_of_lt h).ne'
  split_ifs with h0
  · simp [mean, wave, h0, hK]
  · set ζ := cexp (2 * π * I * (m / K)) with hζ
    have pw : ∀ k ∈ range K, wave m (2 * π * k / K) = ζ ^ k := by
      intro k _; rw [hζ, ← Complex.exp_nat_mul, wave]; congr 1; push_cast; field_simp
    have one : ζ ^ K = 1 := by
      rw [hζ, ← Complex.exp_nat_mul, show (K : ℂ) * (2 * π * I * (m / K)) = m * (2 * π * I) by field_simp]
      exact Complex.exp_int_mul_two_pi_mul_I m
    have ne : ζ ≠ 1 := by
      intro h1
      obtain ⟨j, hj⟩ := Complex.exp_eq_one_iff.mp (hζ ▸ h1)
      have e : (m : ℂ) = j * K := by
        have : (2 * π * I : ℂ) ≠ 0 := Complex.two_pi_I_ne_zero
        field_simp at hj ⊢
        linear_combination hj
      have e' : m = j * K := by exact_mod_cast e
      have : (K : ℤ) ∣ m := ⟨j, by rw [e', mul_comm]⟩
      exact h0 (Int.eq_zero_of_abs_lt_dvd this (by rw [Int.abs_eq_natAbs]; exact_mod_cast h))
    rw [mean, sum_congr rfl pw, geom_sum_eq ne, one, sub_self, zero_div, mul_zero]

theorem circleMean_wave (m : ℤ) : circleMean (wave m) = if m = 0 then 1 else 0 := by
  have hp : (2 * π : ℂ) ≠ 0 := by exact_mod_cast Real.two_pi_pos.ne'
  split_ifs with h0
  · simp only [circleMean, wave, h0, Int.cast_zero, zero_mul, Complex.exp_zero, intervalIntegral.integral_const, sub_zero]
    rw [Complex.real_smul, mul_one]; push_cast; exact inv_mul_cancel₀ hp
  · have hm : (m * I : ℂ) ≠ 0 := mul_ne_zero (by exact_mod_cast h0) I_ne_zero
    have e : ∫ θ in (0 : ℝ)..2 * π, wave m θ = 0 := by
      have := integral_exp_mul_complex (a := 0) (b := 2 * π) hm
      rw [show (∫ θ in (0 : ℝ)..2 * π, wave m θ) = ∫ θ in (0 : ℝ)..2 * π, cexp (m * I * θ) by
        congr 1; ext θ; rw [wave]; congr 1; ring, this]
      rw [show (m * I * ((2 * π : ℝ) : ℂ)) = m * (2 * π * I) by push_cast; ring, Complex.exp_int_mul_two_pi_mul_I]; simp
    rw [circleMean, e, mul_zero]

/-- Enough equally spaced points give the mean of a trigonometric polynomial over the circle exactly. -/
theorem mean_eq {N K : ℕ} (h : N < K) {f : ℝ → ℂ} (hf : f ∈ trig N) : mean K f = circleMean f := by
  induction hf using Submodule.span_induction with
  | mem x hx => obtain ⟨m, hm, rfl⟩ := hx; rw [mean_wave (lt_of_le_of_lt hm h), circleMean_wave]
  | zero => simp [mean, circleMean]
  | add f g hf hg ef eg =>
    have cf := (trig_continuous hf).intervalIntegrable (μ := volume) 0 (2 * π)
    have cg := (trig_continuous hg).intervalIntegrable (μ := volume) 0 (2 * π)
    have a : mean K (f + g) = mean K f + mean K g := by simp [mean, sum_add_distrib, mul_add]
    have b : circleMean (f + g) = circleMean f + circleMean g := by
      simp only [circleMean, Pi.add_apply]; rw [integral_add cf cg, mul_add]
    rw [a, b, ef, eg]
  | smul c f _ ef =>
    have a : mean K (c • f) = c * mean K f := by simp only [mean, Pi.smul_apply, smul_eq_mul, ← mul_sum]; ring
    have b : circleMean (c • f) = c * circleMean f := by
      simp only [circleMean, Pi.smul_apply, smul_eq_mul]; rw [intervalIntegral.integral_const_mul]; ring
    rw [a, b, ef]

/-- If some trigonometric polynomial of degree < K is within ε of f everywhere, the mean over K points is within 2ε of the mean over the circle. -/
theorem mean_sub_le {N K : ℕ} (h : N < K) {f q : ℝ → ℂ} (hf : Continuous f) (hq : q ∈ trig N) {ε : ℝ} (hε : ∀ θ, ‖f θ - q θ‖ ≤ ε) :
    ‖mean K f - circleMean f‖ ≤ 2 * ε := by
  have hK : (0 : ℝ) < K := by exact_mod_cast Nat.zero_lt_of_lt h
  have a : ‖mean K f - mean K q‖ ≤ ε := by
    rw [mean, mean, ← mul_sub, ← sum_sub_distrib, norm_mul, norm_inv, Complex.norm_natCast, inv_mul_le_iff₀ hK]
    refine (norm_sum_le _ _).trans ((sum_le_sum fun k _ => hε _).trans (by simp))
  have b : ‖circleMean q - circleMean f‖ ≤ ε := by
    have cf := hf.intervalIntegrable (μ := volume) 0 (2 * π)
    have cq := (trig_continuous hq).intervalIntegrable (μ := volume) 0 (2 * π)
    rw [circleMean, circleMean, ← mul_sub, ← integral_sub cq cf, norm_mul, norm_inv]
    have l : ‖∫ θ in (0 : ℝ)..2 * π, (q θ - f θ)‖ ≤ ε * |2 * π - 0| :=
      intervalIntegral.norm_integral_le_of_norm_le_const fun θ _ => by rw [norm_sub_rev]; exact hε θ
    have n : ‖(2 * π : ℂ)‖ = 2 * π := by
      rw [show (2 * π : ℂ) = ((2 * π : ℝ) : ℂ) by push_cast; ring, Complex.norm_real, Real.norm_of_nonneg Real.two_pi_pos.le]
    rw [n, inv_mul_le_iff₀ Real.two_pi_pos]
    rwa [sub_zero, abs_of_pos Real.two_pi_pos, mul_comm ε] at l
  calc _ = ‖(mean K f - mean K q) + (circleMean q - circleMean f)‖ := by rw [mean_eq h hq]; congr 1; ring
    _ ≤ _ := (norm_add_le _ _).trans (by linarith)

end Witness

#print axioms Witness.mean_sub_le
#print axioms Witness.trig_det
