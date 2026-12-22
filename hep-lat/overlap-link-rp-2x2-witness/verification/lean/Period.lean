import Op
import Trig

/-! # det D has period 2π in φ: a full turn of φ is a change of basis -/

open Complex Matrix Finset MeasureTheory
open scoped Real ComplexConjugate

namespace Witness

/-- e^{-2πi/8}. -/
noncomputable def ω : ℂ := cexp (-(2 * π / 8) * I)

theorem ω_pow : ω ^ 8 = 1 := by
  rw [ω, ← Complex.exp_nat_mul, show ((8 : ℕ) : ℂ) * (-(2 * π / 8) * I) = -(2 * π * I) by push_cast; ring, Complex.exp_neg,
    Complex.exp_two_pi_mul_I, inv_one]

theorem ω_conj : conj ω = cexp (2 * π / 8 * I) := by
  rw [ω, ← Complex.exp_conj]; congr 1
  simp only [map_mul, map_neg, map_div₀, conj_ofReal, conj_I, Complex.conj_ofNat]; ring

theorem ω_mul_conj : ω * conj ω = 1 := by rw [ω_conj, ω, ← Complex.exp_add]; simp

theorem ω_pow_mul_conj (k : ℕ) : ω ^ k * conj (ω ^ k) = 1 := by rw [map_pow, ← mul_pow, ω_mul_conj, one_pow]

/-- The change of basis that moves one full turn of the twist. -/
noncomputable def G : Matrix Idx Idx ℂ := diagonal fun x => ω ^ x.1.val

theorem G_mul : G * Gᴴ = 1 := by
  rw [G, diagonal_conjTranspose, diagonal_mul_diagonal, ← diagonal_one]
  congr 1; ext x; simpa using ω_pow_mul_conj x.1.val

theorem G_mul' : Gᴴ * G = 1 := mul_eq_one_comm.mp G_mul

theorem forward (s : Fin 8) : ω ^ s.val * conj (ω ^ (s + 1).val) = conj ω := by
  by_cases h : s = 7
  · subst h
    have e : ω ^ 7 * ω = 1 := by rw [← pow_succ, ω_pow]
    have : ω ^ 7 = conj ω := by
      calc ω ^ 7 = ω ^ 7 * (ω * conj ω) := by rw [ω_mul_conj, mul_one]
        _ = conj ω := by rw [← mul_assoc, e, one_mul]
    simpa using this
  · have v : (s + 1).val = s.val + 1 := by revert s; decide
    rw [v, pow_succ, map_mul, ← mul_assoc, ω_pow_mul_conj, one_mul]

theorem ite_lemma (c : Prop) [Decidable c] {w t t' : ℂ} (h : c → t' = w * t) : (if c then t' else 0) = w * (if c then t else 0) := by
  split_ifs with hc
  · exact h hc
  · rw [mul_zero]

theorem build_shift (h J f fb u uc m : ℂ) (i j : Fin 2) (x y : Idx) : build h J (f * conj ω) (fb * ω) u uc m i j x y
    = ω ^ x.1.val * conj (ω ^ y.1.val) * build h J f fb u uc m i j x y := by
  simp only [build, mul_add]
  congr 1
  · congr 1
    · congr 1
      · exact ite_lemma _ fun e => by rw [e, ω_pow_mul_conj, one_mul]
      · exact ite_lemma _ fun e => by rw [e, ω_pow_mul_conj, one_mul]
    · exact ite_lemma _ fun e => by rw [e, forward]; ring
  · refine ite_lemma _ fun e => ?_
    have c : ω ^ (y.1 + 1).val * conj (ω ^ y.1.val) = ω := by
      have := congrArg conj (forward y.1); rw [map_mul, conj_conj, conj_conj] at this; rw [mul_comm]; exact this
    rw [e, c]; ring

variable (i j : Fin 2) (φ : ℝ)

theorem X_shift : X i j (φ + 2 * π) = G * X i j φ * Gᴴ := by
  ext x y
  have a1 : cexp (((φ + 2 * π : ℝ) : ℂ) / 8 * I) = cexp (φ / 8 * I) * conj ω := by
    rw [ω_conj, ← Complex.exp_add]; congr 1; push_cast; ring
  have a2 : cexp (-(((φ + 2 * π : ℝ) : ℂ) / 8) * I) = cexp (-(φ / 8) * I) * ω := by
    rw [ω, ← Complex.exp_add]; congr 1; push_cast; ring
  rw [X, a1, a2, build_shift, G, diagonal_conjTranspose, mul_diagonal, diagonal_mul, X]
  simp only [Pi.star_apply, Complex.star_def]; ring

theorem H_shift : H i j (φ + 2 * π) = G * H i j φ * Gᴴ := by
  rw [H, H, X_shift, conjTranspose_mul, conjTranspose_mul, conjTranspose_conjTranspose]
  calc _ = G * (X i j φ)ᴴ * (Gᴴ * G) * X i j φ * Gᴴ := by simp only [Matrix.mul_assoc]
    _ = _ := by rw [G_mul', Matrix.mul_one]; simp only [Matrix.mul_assoc]

/-- The same for the inverse root. -/
theorem Q_shift : Q i j (φ + 2 * π) = G * Q i j φ * Gᴴ := by
  let u : unitary (Matrix Idx Idx ℂ) := ⟨G, Unitary.mem_iff.mpr ⟨G_mul', G_mul⟩⟩
  have e : ∀ M : Matrix Idx Idx ℂ, Unitary.conjStarAlgAut ℝ (Matrix Idx Idx ℂ) u M = G * M * Gᴴ := fun M => Unitary.conjStarAlgAut_apply u M
  rw [Q, Q, H_shift, ← e, ← e]
  have sa : IsSelfAdjoint (H i j φ) := H_herm i j φ
  refine (StarAlgHomClass.map_cfc (S := ℝ) (Unitary.conjStarAlgAut ℝ (Matrix Idx Idx ℂ) u) _ (H i j φ) (H_cont i j φ _) ?_ sa (sa.map _)).symm
  have : (fun M => Unitary.conjStarAlgAut ℝ (Matrix Idx Idx ℂ) u M) = fun M => G * M * Gᴴ := funext e
  change Continuous fun M => Unitary.conjStarAlgAut ℝ (Matrix Idx Idx ℂ) u M
  rw [this]; fun_prop

theorem det_periodic : Function.Periodic (fun φ => (D i j φ).det) (2 * π) := by
  intro φ
  have e : D i j (φ + 2 * π) = G * D i j φ * Gᴴ := by
    rw [D, D, Q_shift, X_shift, show G * X i j φ * Gᴴ * (G * Q i j φ * Gᴴ) = G * (X i j φ * (Gᴴ * G) * Q i j φ) * Gᴴ by
      simp only [Matrix.mul_assoc], G_mul', Matrix.mul_one, Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_add, Matrix.mul_one,
      Matrix.add_mul, G_mul]
  have g : G.det * Gᴴ.det = 1 := by rw [← det_mul, G_mul, det_one]
  change (D i j (φ + 2 * π)).det = (D i j φ).det
  rw [e, det_mul, det_mul]; linear_combination (D i j φ).det * g

end Witness

#print axioms Witness.det_periodic
