import Floor
import Det

/-! # The overlap matrix D = (1 + X (X†X)^(-1/2)) / 2 of the witness: its size, and what replacing the inverse root by a polynomial does -/

open Complex Matrix Finset Polynomial
open scoped Matrix.Norms.L2Operator

namespace Witness

section general
variable {n : Type*} [Fintype n] [DecidableEq n]

theorem row_le (M : Matrix n n ℂ) (i : n) : ∑ j, ‖M i j‖ ^ 2 ≤ ‖M‖ ^ 2 := by
  have h := l2_opNorm_mulVec Mᴴ (EuclideanSpace.single i 1)
  rw [l2_opNorm_conjTranspose, show ‖(EuclideanSpace.single i 1 : EuclideanSpace ℂ n)‖ = 1 by simp, mul_one] at h
  have e : ‖(WithLp.toLp 2 (Mᴴ *ᵥ (EuclideanSpace.single i (1 : ℂ)).ofLp) : EuclideanSpace ℂ n)‖ ^ 2 = ∑ j, ‖M i j‖ ^ 2 := by
    rw [EuclideanSpace.norm_sq_eq]
    refine sum_congr rfl fun j _ => ?_
    simp [conjTranspose_apply]
  rw [← e]
  exact pow_le_pow_left₀ (norm_nonneg _) h 2

theorem norm_le_of_sum {M : Matrix n n ℂ} {r : ℝ} (hr : 0 ≤ r) (h : ∀ v : n → ℂ, ∑ x, ‖(M *ᵥ v) x‖ ^ 2 ≤ r ^ 2 * ∑ x, ‖v x‖ ^ 2) :
    ‖M‖ ≤ r := by
  rw [l2_opNorm_def]
  refine ContinuousLinearMap.opNorm_le_bound _ hr fun v => ?_
  refine le_of_sq_le_sq ?_ (by positivity)
  rw [mul_pow, EuclideanSpace.norm_sq_eq, EuclideanSpace.norm_sq_eq]
  exact h v.ofLp

/-- A function of a Hermitian matrix, against a polynomial that is close to it on the eigenvalues. -/
theorem cfc_close {H : Matrix n n ℂ} (hH : H.IsHermitian) {α β δ : ℝ} (hs : ∀ k, hH.eigenvalues k ∈ Set.Icc α β) {f : ℝ → ℝ} {p : ℝ[X]}
    (hδ : 0 ≤ δ) (hp : ∀ x ∈ Set.Icc α β, |p.eval x - f x| ≤ δ) : ‖aeval H p - cfc f H‖ ≤ δ := by
  have sa : IsSelfAdjoint H := hH
  have fin : (spectrum ℝ H).Finite := Matrix.finite_real_spectrum
  rw [← cfc_polynomial p H sa, ← cfc_sub _ _ H (fin.continuousOn _) (fin.continuousOn _)]
  refine norm_cfc_le hδ fun x hx => ?_
  rw [hH.spectrum_real_eq_range_eigenvalues] at hx
  obtain ⟨k, rfl⟩ := hx
  exact hp _ (hs k)

end general

variable (i j : Fin 2) (φ : ℝ)

/-- H = X†X. -/
noncomputable def H : Matrix Idx Idx ℂ := (X i j φ)ᴴ * X i j φ

theorem H_herm : (H i j φ).IsHermitian := isHermitian_conjTranspose_mul_self _

theorem H_eig (k : Idx) : (H_herm i j φ).eigenvalues k ∈ Set.Icc (0.468 : ℝ) 1.75 := eigenvalues_bounds i j φ k

/-- Q = (X†X)^(-1/2): the function 1/√x of the Hermitian matrix X†X. -/
noncomputable def Q : Matrix Idx Idx ℂ := cfc (fun x : ℝ => (√x)⁻¹) (H i j φ)

/-- The overlap matrix D = (1 + X (X†X)^(-1/2)) / 2. -/
noncomputable def D : Matrix Idx Idx ℂ := (1 / 2 : ℂ) • (1 + X i j φ * Q i j φ)

theorem Q_herm : (Q i j φ).IsHermitian := (cfc_predicate (R := ℝ) (p := IsSelfAdjoint) _ (H i j φ) : IsSelfAdjoint _)

theorem H_cont (f : ℝ → ℝ) : ContinuousOn f (spectrum ℝ (H i j φ)) := (Matrix.finite_real_spectrum (A := H i j φ)).continuousOn f

/-- Q is an inverse root of H: Q H Q = 1. That it is the positive one is `Q_mid` in Point.lean. -/
theorem QHQ : Q i j φ * H i j φ * Q i j φ = 1 := by
  have sa : IsSelfAdjoint (H i j φ) := H_herm i j φ
  have c := H_cont i j φ
  conv_lhs => rw [Q, show cfc (fun x : ℝ => (√x)⁻¹) (H i j φ) * H i j φ * cfc (fun x : ℝ => (√x)⁻¹) (H i j φ)
    = cfc (fun x : ℝ => (√x)⁻¹) (H i j φ) * cfc (fun x : ℝ => x) (H i j φ) * cfc (fun x : ℝ => (√x)⁻¹) (H i j φ) by rw [cfc_id' ℝ (H i j φ) sa]]
  rw [← cfc_mul _ _ _ (c _) (c _), ← cfc_mul _ _ _ (c _) (c _), ← cfc_one ℝ (H i j φ) sa]
  refine cfc_congr fun x hx => ?_
  rw [(H_herm i j φ).spectrum_real_eq_range_eigenvalues] at hx
  obtain ⟨k, rfl⟩ := hx
  have pos : 0 < (H_herm i j φ).eigenvalues k := by have := (H_eig i j φ k).1; linarith
  have s := Real.mul_self_sqrt pos.le
  have ne := (Real.sqrt_pos.mpr pos).ne'
  simp only [Pi.one_apply]
  field_simp
  rw [pow_two, s]

/-- V = X Q is unitary. -/
theorem V_unitary : (X i j φ * Q i j φ)ᴴ * (X i j φ * Q i j φ) = 1 := by
  rw [conjTranspose_mul, (Q_herm i j φ).eq, ← QHQ i j φ, H]; simp only [Matrix.mul_assoc]

theorem V_norm : ‖X i j φ * Q i j φ‖ ≤ 1 := by
  have h := l2_opNorm_conjTranspose_mul_self (X i j φ * Q i j φ)
  rw [V_unitary] at h
  have o : ‖(1 : Matrix Idx Idx ℂ)‖ ≤ 1 := norm_le_of_sum zero_le_one fun v => by simp
  nlinarith [norm_nonneg (X i j φ * Q i j φ)]

theorem D_norm : ‖D i j φ‖ ≤ 1 := by
  have o : ‖(1 : Matrix Idx Idx ℂ)‖ ≤ 1 := norm_le_of_sum zero_le_one fun v => by simp
  rw [D, norm_smul]
  have := (norm_add_le 1 (X i j φ * Q i j φ)).trans (add_le_add o (V_norm i j φ))
  norm_num; linarith

theorem X_norm : ‖X i j φ‖ ≤ 1.323 := by
  refine norm_le_of_sum (by norm_num) fun v => (ceiling i j φ v).trans ?_
  have : 0 ≤ ∑ x, ‖v x‖ ^ 2 := by positivity
  nlinarith

/-- D with a polynomial in the place of the inverse root. -/
noncomputable def Dp (p : ℝ[X]) : Matrix Idx Idx ℂ := (1 / 2 : ℂ) • (1 + X i j φ * aeval (H i j φ) p)

theorem D_close {p : ℝ[X]} {δ : ℝ} (hδ : 0 ≤ δ) (hp : ∀ x ∈ Set.Icc (0.468 : ℝ) 1.75, |p.eval x - (√x)⁻¹| ≤ δ) :
    ‖D i j φ - Dp i j φ p‖ ≤ 0.662 * δ := by
  have h := cfc_close (H_herm i j φ) (H_eig i j φ) hδ hp
  have e : D i j φ - Dp i j φ p = (-1 / 2 : ℂ) • (X i j φ * (aeval (H i j φ) p - Q i j φ)) := by
    rw [D, Dp, Matrix.mul_sub, ← smul_sub]
    module
  rw [e, norm_smul]
  have m := (norm_mul_le (X i j φ) (aeval (H i j φ) p - Q i j φ)).trans (mul_le_mul (X_norm i j φ) h (norm_nonneg _) (by norm_num))
  have : ‖(-1 / 2 : ℂ)‖ = 1 / 2 := by norm_num
  rw [this]; linarith

/-- The determinants are close, too. -/
theorem det_close {p : ℝ[X]} {δ : ℝ} (hδ : 0 ≤ δ) (hp : ∀ x ∈ Set.Icc (0.468 : ℝ) 1.75, |p.eval x - (√x)⁻¹| ≤ δ) :
    ‖(D i j φ).det - (Dp i j φ p).det‖ ≤ 16 * (1 + 0.662 * δ) ^ 15 * (0.662 * δ) := by
  have c := D_close i j φ hδ hp
  have d : ‖Dp i j φ p‖ ≤ 1 + 0.662 * δ := by
    have := norm_sub_le (D i j φ) (D i j φ - Dp i j φ p)
    rw [sub_sub_cancel] at this
    linarith [D_norm i j φ]
  have q : 0 ≤ 0.662 * δ := by positivity
  have h := det_sub_le (D i j φ) (Dp i j φ p) (r := 1 + 0.662 * δ) (by linarith) q
    (fun x => (row_le _ x).trans (pow_le_pow_left₀ (norm_nonneg _) ((D_norm i j φ).trans (by linarith)) 2))
    (fun x => (row_le _ x).trans (pow_le_pow_left₀ (norm_nonneg _) d 2))
    (fun x => (row_le (D i j φ - Dp i j φ p) x).trans (pow_le_pow_left₀ (norm_nonneg _) c 2))
  simpa [Idx] using h

end Witness

#print axioms Witness.det_close
