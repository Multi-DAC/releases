import Lattice

/-! # det D depends on the time links only through their product -/

open Complex Matrix MeasureTheory Finset
open scoped ComplexConjugate

namespace Overlap

open Witness (ov marked)

theorem D_ov (U : Config) : D U = ov (X U) := rfl

theorem circle_conj (z : Circle) : conj (z : ℂ) = ((z⁻¹ : Circle) : ℂ) := (Circle.coe_inv_eq_conj z).symm

/-- The gauge transformation as a matrix. -/
noncomputable def Gm (g : Links) : Matrix (Fin 8 × Fin 2) (Fin 8 × Fin 2) ℂ := diagonal fun x => (g x.1 : ℂ)

theorem Gm_mul (g : Links) : Gm g * (Gm g)ᴴ = 1 := by
  rw [Gm, diagonal_conjTranspose, diagonal_mul_diagonal, ← diagonal_one]; congr 1; ext x
  simp [Complex.mul_conj]

theorem Gm_mul' (g : Links) : (Gm g)ᴴ * Gm g = 1 := mul_eq_one_comm.mp (Gm_mul g)

theorem X_gauge (g : Links) (U : Config) : X (gauge g U) = Gm g * X U * (Gm g)ᴴ := by
  have n : ∀ t, (g t : ℂ) * conj (g t : ℂ) = 1 := fun t => by simp [Complex.mul_conj]
  ext x y
  rw [Gm, diagonal_conjTranspose, mul_diagonal, diagonal_mul]
  obtain ⟨s, p⟩ := x; obtain ⟨t, q⟩ := y
  simp only [X, DW, gauge, Matrix.sub_apply, Matrix.smul_apply, Matrix.one_apply, smul_eq_mul, Circle.coe_mul, ← circle_conj, map_mul, conj_conj,
    Pi.star_apply, RCLike.star_def]
  have e1 : (if ((s, p) : Fin 8 × Fin 2) = (t, q) then (1 : ℂ) else 0) = g s * (if ((s, p) : Fin 8 × Fin 2) = (t, q) then 1 else 0) * conj (g t : ℂ) := by
    split_ifs with h
    · rw [(Prod.mk.inj h).1, mul_one, n]
    · simp
  have e2 : ∀ a c : ℂ, (if t = s + 1 then a * (c * (g s * U.1 s * conj (g (s + 1) : ℂ))) else 0) = g s * (if t = s + 1 then a * (c * U.1 s) else 0) * conj (g t : ℂ) := by
    intro a c; split_ifs with h
    · rw [h]; ring
    · simp
  have e3 : ∀ a c : ℂ, (if s = t + 1 then a * (c * (conj (g t : ℂ) * conj (U.1 t : ℂ) * g (t + 1))) else 0)
      = g s * (if s = t + 1 then a * (c * conj (U.1 t : ℂ)) else 0) * conj (g t : ℂ) := by
    intro a c; split_ifs with h
    · rw [h]; ring
    · simp
  have e4 : ∀ a b : ℂ, (if s = t then a * (g s * U.2 s * conj (g s : ℂ)) + b * (conj (g t : ℂ) * conj (U.2 t : ℂ) * g t) else 0)
      = g s * (if s = t then a * U.2 s + b * conj (U.2 t : ℂ) else 0) * conj (g t : ℂ) := by
    intro a b; split_ifs with h
    · rw [h]; ring
    · simp
  rw [e2, e3, e4]
  nth_rw 1 2 [e1]
  ring

/-- **det D is gauge invariant.** -/
theorem det_gauge (g : Links) (U : Config) : (D (gauge g U)).det = (D U).det := by
  rw [D_ov, X_gauge, Witness.det_ov_conj (Gm_mul' g) (Gm_mul g), D_ov]

/-- Two fields with the same space links and the same product of the time links are gauge transforms of each other. -/
theorem exists_gauge {U V W : Links} (h : ∏ t, U t = ∏ t, V t) : ∃ g, gauge g (U, W) = (V, W) := by
  let g : Links := fun t => ∏ r ∈ univ.filter (· < t), (U r * (V r)⁻¹)
  refine ⟨g, Prod.ext (funext fun t => ?_) (funext fun t => ?_)⟩
  · have key : g (t + 1) = g t * (U t * (V t)⁻¹) := by
      have all : ∏ r, (U r * (V r)⁻¹) = 1 := by rw [prod_mul_distrib, prod_inv_distrib, h, mul_inv_cancel]
      rw [Fin.prod_univ_eight] at all
      have F : ∀ f : Fin 8 → Circle, ∀ a : Fin 8, ∏ r ∈ univ.filter (· < a), f r = ∏ r, if r < a then f r else 1 := fun f a => prod_filter _ _
      simp only [g, F, Fin.prod_univ_eight]
      fin_cases t <;> simp [Fin.lt_def]
      simpa [mul_assoc] using all.symm
    show g t * U t * (g (t + 1))⁻¹ = V t
    rw [key, mul_inv_eq_iff_eq_mul, mul_left_comm (V t) (g t), mul_left_comm (V t) (U t), mul_inv_cancel, mul_one]
  · show g t * W t * (g t)⁻¹ = W t
    rw [mul_comm (g t), mul_inv_cancel_right]

theorem det_holonomy {U V W : Links} (h : ∏ t, U t = ∏ t, V t) : (D (U, W)).det = (D (V, W)).det := by
  obtain ⟨g, hg⟩ := exists_gauge (W := W) h
  rw [← hg, det_gauge]

/-- The space links of the pair (i, j): e^{0.2 i} on two of them, 1 on the others. -/
noncomputable def B (i j : Fin 2) : Links := fun t => if marked i j t then Circle.exp 0.2 else 1

/-- The matrix of the certificates is the kernel X of this lattice theory, at the pair (i, j) and time links e^{iφ/8}. -/
theorem X_eq (i j : Fin 2) (φ : ℝ) : X (fun _ => Circle.exp (φ / 8), B i j) = Witness.X i j φ := by
  have c : ∀ x : ℝ, conj (cexp (x * I)) = cexp (-x * I) := fun x => by rw [← Complex.exp_conj, map_mul, conj_I, conj_ofReal]; ring_nf
  have e1 : ((Circle.exp (φ / 8) : Circle) : ℂ) = cexp (φ / 8 * I) := by rw [Circle.coe_exp]; push_cast; rfl
  have e2 : conj ((Circle.exp (φ / 8) : Circle) : ℂ) = cexp (-(φ / 8) * I) := by rw [Circle.coe_exp, c]; push_cast; rfl
  have u0 : ((0.2 : ℝ) : ℂ) = 0.2 := by push_cast; norm_num
  have e3 : ((Circle.exp 0.2 : Circle) : ℂ) = cexp (0.2 * I) := by rw [Circle.coe_exp, u0]
  have e4 : conj ((Circle.exp 0.2 : Circle) : ℂ) = cexp (-0.2 * I) := by rw [Circle.coe_exp, c, u0]
  have b1 : ∀ t, ((B i j t : Circle) : ℂ) = if marked i j t then cexp (0.2 * I) else 1 := fun t => by rw [B]; split_ifs <;> simp [e3]
  have b2 : ∀ t, conj ((B i j t : Circle) : ℂ) = if marked i j t then cexp (-0.2 * I) else 1 := fun t => by
    rw [B]; split_ifs
    · exact e4
    · simp
  have sg : ∀ t, (Witness.sg t : ℂ) = sign t := fun _ => rfl
  have n2 : ∀ s : Fin 8, ¬ s = s + 1 + 1 := by decide
  ext ⟨s, p⟩ ⟨t, q⟩
  simp only [X, DW, Witness.X, Witness.build, Matrix.sub_apply, Matrix.smul_apply, Matrix.one_apply, smul_eq_mul]
  simp only [e2, b2, sg]
  simp only [e1, b1]
  generalize cexp (φ / 8 * I) = f; generalize cexp (-(φ / 8) * I) = f'; generalize cexp (0.2 * I) = u; generalize cexp (-0.2 * I) = u'
  by_cases h : s = t
  · subst h
    generalize (if marked i j s then u else 1) = v; generalize (if marked i j s then u' else 1) = v'
    have n1 : ¬ s = s + 1 := by revert s; decide
    simp only [n1, if_false, if_true]
    fin_cases p <;> fin_cases q <;> simp [γ₁] <;> ring
  · have h' : ¬ t = s := fun e => h e.symm
    have h'' : ¬ ((s, p) : Fin 8 × Fin 2) = (t, q) := fun e => h (Prod.mk.inj e).1
    simp only [h, h', h'', if_false]
    by_cases a : t = s + 1
    · subst a
      simp only [n2, if_true, if_false]
      fin_cases p <;> fin_cases q <;> simp [γ₀] <;> ring
    · by_cases b : s = t + 1
      · subst b
        simp only [a, if_true, if_false]
        fin_cases p <;> fin_cases q <;> simp [γ₀] <;> ring
      · simp only [a, b, if_false]; ring

theorem det_eq (i j : Fin 2) (φ : ℝ) : (D (fun _ => Circle.exp (φ / 8), B i j)).det = (Witness.D i j φ).det := by
  rw [D_ov, X_eq, Witness.D_eq]

end Overlap
