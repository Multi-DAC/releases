import Mathlib

/-! # How far apart two determinants are: Hadamard's inequality, and what Mathlib's multilinear bound makes of it -/

open Matrix Finset

namespace Witness

variable {n : Type*} [Fintype n] [DecidableEq n]

open scoped ComplexOrder in
/-- If every row has length at most 1, then so has the determinant. -/
theorem det_le_one (A : Matrix n n ℂ) (h : ∀ i, ∑ j, ‖A i j‖ ^ 2 ≤ 1) : ‖A.det‖ ≤ 1 := by
  have P : (A * Aᴴ).PosSemidef := posSemidef_self_mul_conjTranspose A
  have d : ((‖A.det‖ ^ 2 : ℝ) : ℂ) = ((∏ i, P.1.eigenvalues i : ℝ) : ℂ) := by
    have h1 : (A * Aᴴ).det = (‖A.det‖ : ℂ) ^ 2 := by rw [det_mul, det_conjTranspose, Complex.star_def, Complex.mul_conj']
    push_cast; rw [← h1]; exact P.1.det_eq_prod_eigenvalues
  have t : ((∑ i, ∑ j, ‖A i j‖ ^ 2 : ℝ) : ℂ) = ((∑ i, P.1.eigenvalues i : ℝ) : ℂ) := by
    have := P.1.trace_eq_sum_eigenvalues
    push_cast; rw [← show (A * Aᴴ).trace = ∑ i, (P.1.eigenvalues i : ℂ) from this]
    simp only [trace, diag_apply, mul_apply, conjTranspose_apply, Complex.star_def, Complex.mul_conj']
  have d' := Complex.ofReal_injective d
  have t' := Complex.ofReal_injective t
  have s : ∑ i, (P.1.eigenvalues i - 1) ≤ 0 := by
    rw [sum_sub_distrib, ← t', ← sum_sub_distrib]; exact sum_nonpos fun i _ => by linarith [h i]
  have e : ∏ i, P.1.eigenvalues i ≤ 1 := calc
    _ ≤ ∏ i, Real.exp (P.1.eigenvalues i - 1) :=
        Finset.prod_le_prod₀ (fun i _ => P.eigenvalues_nonneg i) fun i _ => by linarith [Real.add_one_le_exp (P.1.eigenvalues i - 1)]
    _ = Real.exp (∑ i, (P.1.eigenvalues i - 1)) := (Real.exp_sum _ _).symm
    _ ≤ 1 := Real.exp_le_one_iff.mpr s
  rw [← d'] at e
  nlinarith [norm_nonneg A.det]

/-- Hadamard's inequality: the determinant is at most the product of the lengths of the rows. -/
theorem hadamard (r : n → EuclideanSpace ℂ n) : ‖(Matrix.of fun i j => r i j).det‖ ≤ ∏ i, ‖r i‖ := by
  by_cases h0 : ∃ i, r i = 0
  · obtain ⟨i, hi⟩ := h0
    rw [det_eq_zero_of_row_eq_zero i fun j => by simp [hi], norm_zero]
    exact prod_nonneg fun i _ => norm_nonneg _
  · push Not at h0
    have pos : ∀ i, 0 < ‖r i‖ := fun i => norm_pos_iff.mpr (h0 i)
    have e : (Matrix.of fun i j => r i j) = Matrix.of fun i j => ((‖r i‖ : ℝ) : ℂ) * (((‖r i‖⁻¹ : ℝ) : ℂ) * r i j) := by
      ext i j; simp only [of_apply]; rw [← mul_assoc, ← Complex.ofReal_mul, mul_inv_cancel₀ (pos i).ne', Complex.ofReal_one, one_mul]
    rw [e, show (Matrix.of fun i j => ((‖r i‖ : ℝ) : ℂ) * (((‖r i‖⁻¹ : ℝ) : ℂ) * r i j))
      = Matrix.of fun i j => ((‖r i‖ : ℝ) : ℂ) * (Matrix.of fun i j => ((‖r i‖⁻¹ : ℝ) : ℂ) * r i j) i j from rfl, det_mul_column,
      norm_mul, ← Complex.ofReal_prod, Complex.norm_real, Real.norm_of_nonneg (prod_nonneg fun i _ => norm_nonneg _)]
    refine mul_le_of_le_one_right (prod_nonneg fun i _ => norm_nonneg _) (det_le_one _ fun i => ?_)
    simp only [of_apply, norm_mul, mul_pow, ← mul_sum, Complex.norm_real, norm_inv, norm_norm]
    rw [← EuclideanSpace.norm_sq_eq, ← mul_pow, inv_mul_cancel₀ (pos i).ne', one_pow]

/-- The determinant as a function of the rows. -/
noncomputable def rowDet : MultilinearMap ℂ (fun _ : n => EuclideanSpace ℂ n) ℂ :=
  (detRowAlternating (n := n) (R := ℂ)).toMultilinearMap.compLinearMap fun _ => (WithLp.linearEquiv 2 ℂ (n → ℂ)).toLinearMap

theorem det_sub_le (A B : Matrix n n ℂ) {r ε : ℝ} (hr : 0 ≤ r) (hε : 0 ≤ ε) (hA : ∀ i, ∑ j, ‖A i j‖ ^ 2 ≤ r ^ 2)
    (hB : ∀ i, ∑ j, ‖B i j‖ ^ 2 ≤ r ^ 2) (hAB : ∀ i, ∑ j, ‖A i j - B i j‖ ^ 2 ≤ ε ^ 2) :
    ‖A.det - B.det‖ ≤ Fintype.card n * r ^ (Fintype.card n - 1) * ε := by
  let row (M : Matrix n n ℂ) : n → EuclideanSpace ℂ n := fun i => WithLp.toLp 2 (M i)
  have len (M : Matrix n n ℂ) {q : ℝ} (hq : 0 ≤ q) (hM : ∀ i, ∑ j, ‖M i j‖ ^ 2 ≤ q ^ 2) : ‖row M‖ ≤ q := by
    refine (pi_norm_le_iff_of_nonneg hq).mpr fun i => ?_
    rw [EuclideanSpace.norm_eq]; exact Real.sqrt_le_iff.mpr ⟨hq, hM i⟩
  have key := (rowDet (n := n)).norm_image_sub_le_of_bound zero_le_one (fun m => by rw [one_mul]; exact hadamard m) (row A) (row B)
  have h1 : rowDet (row A) = A.det := rfl
  have h2 : rowDet (row B) = B.det := rfl
  rw [h1, h2, one_mul] at key
  refine key.trans ?_
  have m : max ‖row A‖ ‖row B‖ ≤ r := max_le (len A hr hA) (len B hr hB)
  have e : ‖row A - row B‖ ≤ ε := len (A - B) hε hAB
  gcongr

end Witness

#print axioms Witness.det_sub_le
