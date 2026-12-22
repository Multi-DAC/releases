import Mathlib

/-!
# A polynomial close to 1/√x on an interval away from 0

Legendre's generating function: (1 - 2tz + t²)^(-1/2) = Σ tⁿ Pₙ(z) with |Pₙ| ≤ 1 on [-1, 1]. Here Pₙ(cos θ) is written as
Σ aᵢ aⱼ cos((i-j)θ) over i + j = n, where a is the binomial series of (1 - w)^(-1/2), so that Σ aᵢ aⱼ = 1 gives the bound.
-/

open Finset Polynomial
open scoped ComplexConjugate

namespace Witness

/-- The coefficients of (1 - w)^(-1/2): 1, 1/2, 3/8, … -/
noncomputable def a : ℕ → ℝ
  | 0 => 1
  | n + 1 => a n * (2 * n + 1) / (2 * n + 2)

theorem a_pos (n : ℕ) : 0 < a n := by
  induction n with
  | zero => exact one_pos
  | succ n ih => rw [a]; positivity

theorem a_le_one (n : ℕ) : a n ≤ 1 := by
  induction n with
  | zero => exact le_rfl
  | succ n ih =>
    rw [a, div_le_one (by positivity)]
    nlinarith [a_pos n, (Nat.cast_nonneg n : (0 : ℝ) ≤ n)]

theorem a_conv (n : ℕ) : ∑ p ∈ antidiagonal n, a p.1 * a p.2 = 1 := by
  induction n with
  | zero => simp [a]
  | succ n ih =>
    have sym : ∀ m : ℕ, ∑ p ∈ antidiagonal m, (p.2 : ℝ) * (a p.1 * a p.2) = ∑ p ∈ antidiagonal m, (p.1 : ℝ) * (a p.1 * a p.2) := by
      intro m
      rw [← Finset.Nat.sum_antidiagonal_swap]
      exact sum_congr rfl fun p _ => by simp [mul_comm]
    have tot : ∀ m : ℕ, (m : ℝ) * ∑ p ∈ antidiagonal m, a p.1 * a p.2 = 2 * ∑ p ∈ antidiagonal m, (p.1 : ℝ) * (a p.1 * a p.2) := by
      intro m
      rw [two_mul]; nth_rw 2 [← sym m]; rw [← sum_add_distrib, mul_sum]
      refine sum_congr rfl fun p hp => ?_
      rw [← mem_antidiagonal.mp hp]; push_cast; ring
    have step : 2 * ∑ p ∈ antidiagonal (n + 1), (p.1 : ℝ) * (a p.1 * a p.2) = ∑ p ∈ antidiagonal n, (2 * p.1 + 1 : ℝ) * (a p.1 * a p.2) := by
      rw [Finset.Nat.sum_antidiagonal_succ, mul_add, mul_sum]
      simp only [Nat.cast_zero, zero_mul, mul_zero, zero_add]
      refine sum_congr rfl fun p _ => ?_
      rw [a]; push_cast; field_simp
    have e := tot (n + 1)
    have e' : ∑ p ∈ antidiagonal n, (2 * p.1 + 1 : ℝ) * (a p.1 * a p.2) = (n + 1 : ℝ) := by
      have := tot n
      rw [ih, mul_one] at this
      calc _ = 2 * ∑ p ∈ antidiagonal n, (p.1 : ℝ) * (a p.1 * a p.2) + ∑ p ∈ antidiagonal n, a p.1 * a p.2 := by
            rw [mul_sum, ← sum_add_distrib]; exact sum_congr rfl fun p _ => by ring
        _ = _ := by rw [← this, ih]
    rw [step, e'] at e
    have : (n + 1 : ℝ) ≠ 0 := by positivity
    push_cast at e
    exact mul_left_cancel₀ this (by rw [e, mul_one])

/-- The n-th Legendre polynomial, through its Chebyshev expansion. -/
noncomputable def leg (n : ℕ) : ℝ[X] := ∑ p ∈ antidiagonal n, C (a p.1 * a p.2) * Chebyshev.T ℝ ((p.1 : ℤ) - p.2)

theorem leg_natDegree (n : ℕ) : (leg n).natDegree ≤ n := by
  refine natDegree_sum_le_of_forall_le _ _ fun p hp => (natDegree_C_mul_le _ _).trans ?_
  rw [Chebyshev.natDegree_T]
  have := mem_antidiagonal.mp hp
  omega

theorem leg_cos (n : ℕ) (θ : ℝ) : (leg n).eval (Real.cos θ) = ∑ p ∈ antidiagonal n, a p.1 * a p.2 * Real.cos (((p.1 : ℤ) - p.2 : ℤ) * θ) := by
  simp only [leg, eval_finsetSum, eval_mul, eval_C, Chebyshev.T_real_cos]

theorem leg_abs_le (n : ℕ) (θ : ℝ) : |(leg n).eval (Real.cos θ)| ≤ 1 := by
  rw [leg_cos]
  calc _ ≤ ∑ p ∈ antidiagonal n, |a p.1 * a p.2 * Real.cos (((p.1 : ℤ) - p.2 : ℤ) * θ)| := abs_sum_le_sum_abs _ _
    _ ≤ ∑ p ∈ antidiagonal n, a p.1 * a p.2 := by
      refine sum_le_sum fun p _ => ?_
      rw [abs_mul, abs_of_pos (mul_pos (a_pos _) (a_pos _))]
      exact mul_le_of_le_one_right (mul_pos (a_pos _) (a_pos _)).le (Real.abs_cos_le_one _)
    _ = 1 := a_conv n

/-- The generating function. -/
theorem leg_hasSum {t : ℝ} (h0 : 0 < t) (h1 : t < 1) (θ : ℝ) :
    HasSum (fun n => t ^ n * (leg n).eval (Real.cos θ)) (√(1 - 2 * t * Real.cos θ + t ^ 2))⁻¹ := by
  set w : ℂ := t * Complex.exp (θ * Complex.I) with hw
  have nw : ‖w‖ = t := by rw [hw, norm_mul, Complex.norm_exp_ofReal_mul_I, mul_one, Complex.norm_real, Real.norm_of_nonneg h0.le]
  have b : ∀ z : ℂ, ‖z‖ = t → Summable fun n => ‖(a n : ℂ) * z ^ n‖ := fun z hz =>
    Summable.of_nonneg_of_le (fun _ => norm_nonneg _) (fun n => by
      rw [norm_mul, norm_pow, hz, Complex.norm_real, Real.norm_of_nonneg (a_pos n).le]
      exact mul_le_of_le_one_left (pow_nonneg h0.le n) (a_le_one n)) (summable_geometric_of_lt_one h0.le h1)
  set S := ∑' n, (a n : ℂ) * w ^ n with hS
  have nw' : ‖conj w‖ = t := by rw [Complex.norm_conj, nw]
  have sq : S * S = (1 - w)⁻¹ := by
    rw [hS, tsum_mul_tsum_eq_tsum_sum_antidiagonal_of_summable_norm (b w nw) (b w nw), ← tsum_geometric_of_norm_lt_one (by rwa [nw])]
    congr 1; ext n
    calc _ = ((∑ p ∈ antidiagonal n, a p.1 * a p.2 : ℝ) : ℂ) * w ^ n := by
          push_cast; rw [sum_mul]
          refine sum_congr rfl fun p hp => ?_
          rw [← mem_antidiagonal.mp hp, pow_add]; ring
      _ = w ^ n := by rw [a_conv]; simp
  have cS : conj S = ∑' n, (a n : ℂ) * (conj w) ^ n := by rw [hS, Complex.conj_tsum]; simp
  have term : ∀ n, ∑ p ∈ antidiagonal n, (a p.1 : ℂ) * w ^ p.1 * ((a p.2 : ℂ) * (conj w) ^ p.2)
      = ∑ p ∈ antidiagonal n, ((t ^ n * (a p.1 * a p.2) : ℝ) : ℂ) * Complex.exp (((((p.1 : ℤ) - p.2 : ℤ) * θ : ℝ) : ℂ) * Complex.I) := by
    intro n; refine sum_congr rfl fun p hp => ?_
    have cw : conj w = t * Complex.exp (-(θ * Complex.I)) := by
      rw [hw, map_mul, Complex.conj_ofReal, ← Complex.exp_conj]; simp
    rw [cw, hw, mul_pow, mul_pow, ← Complex.exp_nat_mul, ← Complex.exp_nat_mul, ← mem_antidiagonal.mp hp]
    have : Complex.exp (((((p.1 : ℤ) - p.2 : ℤ) * θ : ℝ) : ℂ) * Complex.I) = Complex.exp (p.1 * (θ * Complex.I)) * Complex.exp (p.2 * -(θ * Complex.I)) := by
      rw [← Complex.exp_add]; congr 1; push_cast; ring
    rw [this]; push_cast; ring
  have prod := (summable_norm_sum_mul_antidiagonal_of_summable_norm (b w nw) (b (conj w) nw')).of_norm.hasSum
  rw [← tsum_mul_tsum_eq_tsum_sum_antidiagonal_of_summable_norm (b w nw) (b (conj w) nw'), ← cS, ← hS] at prod
  have re := Complex.hasSum_re prod
  have val : (S * conj S).re = (√(1 - 2 * t * Real.cos θ + t ^ 2))⁻¹ := by
    have e1 : (S * conj S).re = ‖S * S‖ := by rw [Complex.mul_conj', norm_mul, ← Complex.ofReal_pow, Complex.ofReal_re, pow_two]
    have e2 : ‖1 - w‖ = √(1 - 2 * t * Real.cos θ + t ^ 2) := by
      rw [Complex.norm_def, hw, Complex.normSq_apply]; congr 1
      simp only [Complex.sub_re, Complex.one_re, Complex.re_ofReal_mul, Complex.exp_ofReal_mul_I_re, Complex.sub_im, Complex.one_im,
        Complex.im_ofReal_mul, Complex.exp_ofReal_mul_I_im]
      linear_combination t ^ 2 * Real.sin_sq_add_cos_sq θ
    rw [e1, sq, norm_inv, e2]
  rw [val] at re
  convert re using 1
  ext n
  rw [term, leg_cos, Complex.re_sum, mul_sum]
  refine sum_congr rfl fun p _ => ?_
  rw [Complex.re_ofReal_mul, Complex.exp_ofReal_mul_I_re]; ring

/-- On [α, β] some polynomial of degree at most d is within √c t^(d+1) / (1-t) of 1/√x. -/
theorem exists_poly {t c α β : ℝ} (h0 : 0 < t) (h1 : t < 1) (hc : 0 < c) (hα : (1 - t) ^ 2 ≤ c * α) (hβ : c * β ≤ (1 + t) ^ 2) (d : ℕ) :
    ∃ p : ℝ[X], p.natDegree ≤ d ∧ ∀ x ∈ Set.Icc α β, |p.eval x - (√x)⁻¹| ≤ √c * t ^ (d + 1) / (1 - t) := by
  refine ⟨∑ n ∈ range (d + 1), C (√c * t ^ n) * (leg n).comp (C ((1 + t ^ 2) / (2 * t)) - C (c / (2 * t)) * X), ?_, ?_⟩
  · refine natDegree_sum_le_of_forall_le _ _ fun n hn => (natDegree_C_mul_le _ _).trans (natDegree_comp_le.trans ?_)
    have l : (C ((1 + t ^ 2) / (2 * t)) - C (c / (2 * t)) * X : ℝ[X]).natDegree ≤ 1 := by compute_degree
    calc _ ≤ n * 1 := Nat.mul_le_mul (leg_natDegree n) l
      _ ≤ d := by have := mem_range.mp hn; omega
  · rintro x ⟨hx, hx'⟩
    set z := (1 + t ^ 2) / (2 * t) - c / (2 * t) * x with hz
    have tz : 2 * t * z = 1 + t ^ 2 - c * x := by rw [hz]; field_simp
    have cx1 : c * α ≤ c * x := by gcongr
    have cx2 : c * x ≤ c * β := by gcongr
    have z1 : -1 ≤ z := by nlinarith
    have z2 : z ≤ 1 := by nlinarith
    have hθ : Real.cos (Real.arccos z) = z := Real.cos_arccos z1 z2
    have g := leg_hasSum h0 h1 (Real.arccos z)
    rw [hθ, show 1 - 2 * t * z + t ^ 2 = c * x by rw [tz]; ring] at g
    have G := norm_sub_le_of_geometric_bound_of_hasSum h1 (C := 1) (fun n => by
      rw [one_mul, norm_mul, norm_pow, Real.norm_of_nonneg h0.le, ← hθ]
      exact mul_le_of_le_one_right (pow_nonneg h0.le n) (leg_abs_le n _)) g (d + 1)
    have e : (∑ n ∈ range (d + 1), C (√c * t ^ n) * (leg n).comp (C ((1 + t ^ 2) / (2 * t)) - C (c / (2 * t)) * X)).eval x
        = √c * ∑ n ∈ range (d + 1), t ^ n * (leg n).eval z := by
      simp only [eval_finsetSum, eval_mul, eval_C, eval_comp, eval_sub, eval_X, ← hz, mul_sum, mul_assoc]
    have sx : (√x)⁻¹ = √c * (√(c * x))⁻¹ := by
      rw [Real.sqrt_mul hc.le, mul_inv, ← mul_assoc, mul_inv_cancel₀ (Real.sqrt_pos.mpr hc).ne', one_mul]
    rw [e, sx, ← mul_sub, abs_mul, abs_of_nonneg (Real.sqrt_nonneg c), mul_div_assoc]
    rw [Real.norm_eq_abs, one_mul] at G
    gcongr

end Witness

#print axioms Witness.exists_poly
