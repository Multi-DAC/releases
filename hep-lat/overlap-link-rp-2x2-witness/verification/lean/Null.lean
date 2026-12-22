import Bounds
import Haar

/-! # The fields with a singular kernel X have measure zero, so what D is there does not matter

Multiply all time links by ε⁻¹ for ε on the unit circle. Up to an invertible factor the kernel becomes Y + ε N with Y invertible, whatever the
field was. So det X vanishes for finitely many ε only, and Haar measure does not see the shift by ε. -/

open Complex Matrix MeasureTheory Finset
open scoped ComplexConjugate

namespace Overlap

/-- The part of X at one time: the space hop, the 2 of the Wilson term and the mass. -/
noncomputable def blk (U : Config) (t : Fin 8) : Matrix (Fin 2) (Fin 2) ℂ := fun p q =>
  1.3 * (if p = q then 1 else 0) - 1 / 2 * ((1 - γ₁) p q * U.2 t + (1 + γ₁) p q * conj (U.2 t : ℂ))

noncomputable def Lm (ε : ℂ) : Matrix (Fin 8 × Fin 2) (Fin 8 × Fin 2) ℂ := fun x y =>
  if x.1 = y.1 then 1 / 2 * (ε * (1 - γ₀) x.2 y.2 + (1 + γ₀) x.2 y.2) else 0

noncomputable def Y (U : Config) : Matrix (Fin 8 × Fin 2) (Fin 8 × Fin 2) ℂ := fun x y =>
  (if x.1 = y.1 then 1 / 2 * ((1 + γ₀) x.2 0 * blk U x.1 0 y.2 + (1 + γ₀) x.2 1 * blk U x.1 1 y.2) else 0)
    - if y.1 = x.1 + 1 then 1 / 2 * ((1 - γ₀) x.2 y.2 * (sign x.1 * U.1 x.1)) else 0

noncomputable def Y' (U : Config) : Matrix (Fin 8 × Fin 2) (Fin 8 × Fin 2) ℂ := fun x y =>
  (if x.1 = y.1 then 1 / 2 * ((1 - γ₀) x.2 0 * blk U x.1 0 y.2 + (1 - γ₀) x.2 1 * blk U x.1 1 y.2) else 0)
    - if x.1 = y.1 + 1 then 1 / 2 * ((1 + γ₀) x.2 y.2 * (sign y.1 * conj (U.1 y.1 : ℂ))) else 0

/-- All time links times ε⁻¹. -/
noncomputable def shift (ε : Circle) : Config := (fun _ => ε⁻¹, 1)

theorem Lm_mul (ε : Circle) (U : Config) : Lm ε * X (shift ε * U) = Y U + (ε : ℂ) • Y' U := by
  have n : (ε : ℂ) * conj (ε : ℂ) = 1 := by simp [Complex.mul_conj]
  ext x y
  obtain ⟨t, p⟩ := x; obtain ⟨s, q⟩ := y
  rw [mul_apply, Fintype.sum_prod_type, sum_eq_single t (fun r _ hr => by simp [Lm, hr.symm]) (by simp), Fin.sum_univ_two]
  have i : ∀ (c : Prop) [Decidable c] (e : ℂ), (if c then e else 0) = (if c then 1 else 0) * e := fun c _ e => by split_ifs <;> simp
  have j : ∀ r : Fin 2, (if ((t, r) : Fin 8 × Fin 2) = (s, q) then (1 : ℂ) else 0) = (if t = s then 1 else 0) * (if r = q then 1 else 0) := fun r => by
    by_cases h : t = s <;> simp [h]
  have u1 : (((shift ε * U).1 t : Circle) : ℂ) = conj (ε : ℂ) * U.1 t := by rw [← Circle.coe_inv_eq_conj, ← Circle.coe_mul]; rfl
  have u1' : conj (((shift ε * U).1 s : Circle) : ℂ) = ε * conj (U.1 s : ℂ) := by
    have : (((shift ε * U).1 s : Circle) : ℂ) = conj (ε : ℂ) * U.1 s := by rw [← Circle.coe_inv_eq_conj, ← Circle.coe_mul]; rfl
    rw [this, map_mul, conj_conj]
  have u2 : ∀ t, (shift ε * U).2 t = U.2 t := fun t => one_mul _
  have key : ∀ a b d : ℂ, (d = 0 ∨ conj (U.2 s : ℂ) = conj (U.2 t : ℂ)) → ∀ p q : Fin 2,
      1 / 2 * (ε * (1 - γ₀) p 0 + (1 + γ₀) p 0) * (2 * (d * (if 0 = q then 1 else 0)) - 1 / 2 * (a * ((1 - γ₀) 0 q * (sign t * (conj (ε : ℂ) * U.1 t)))
          + b * ((1 + γ₀) 0 q * (sign s * (ε * conj (U.1 s : ℂ)))) + d * ((1 - γ₁) 0 q * U.2 t + (1 + γ₁) 0 q * conj (U.2 s : ℂ))) - 0.7 * (d * (if 0 = q then 1 else 0)))
        + 1 / 2 * (ε * (1 - γ₀) p 1 + (1 + γ₀) p 1) * (2 * (d * (if 1 = q then 1 else 0)) - 1 / 2 * (a * ((1 - γ₀) 1 q * (sign t * (conj (ε : ℂ) * U.1 t)))
          + b * ((1 + γ₀) 1 q * (sign s * (ε * conj (U.1 s : ℂ)))) + d * ((1 - γ₁) 1 q * U.2 t + (1 + γ₁) 1 q * conj (U.2 s : ℂ))) - 0.7 * (d * (if 1 = q then 1 else 0)))
      = d * (1 / 2 * ((1 + γ₀) p 0 * blk U t 0 q + (1 + γ₀) p 1 * blk U t 1 q)) - a * (1 / 2 * ((1 - γ₀) p q * (sign t * U.1 t)))
        + ε * (d * (1 / 2 * ((1 - γ₀) p 0 * blk U t 0 q + (1 - γ₀) p 1 * blk U t 1 q)) - b * (1 / 2 * ((1 + γ₀) p q * (sign s * conj (U.1 s : ℂ))))) := by
    intro a b d h p q
    have g00 : (1 - γ₀) 0 0 = 1 := by simp [γ₀]
    have g01 : (1 - γ₀) 0 1 = -1 := by simp [γ₀]
    have g10 : (1 - γ₀) 1 0 = -1 := by simp [γ₀]
    have g11 : (1 - γ₀) 1 1 = 1 := by simp [γ₀]
    have h00 : (1 + γ₀) 0 0 = 1 := by simp [γ₀]
    have h01 : (1 + γ₀) 0 1 = 1 := by simp [γ₀]
    have h10 : (1 + γ₀) 1 0 = 1 := by simp [γ₀]
    have h11 : (1 + γ₀) 1 1 = 1 := by simp [γ₀]
    have c : d * conj (U.2 s : ℂ) = d * conj (U.2 t : ℂ) := by rcases h with h | h <;> rw [h]; simp
    simp only [blk]
    generalize (1 - γ₁) = G, (1 + γ₁) = G'
    fin_cases p <;> fin_cases q <;> simp [g00, g01, g10, g11, h00, h01, h10, h11]
    · linear_combination (-(1 / 2) * a * (sign t * U.1 t)) * n + (-(1 / 4) * (ε + 1) * G' 0 0 + 1 / 4 * (ε - 1) * G' 1 0) * c
    · linear_combination (1 / 2 * a * (sign t * U.1 t)) * n + (-(1 / 4) * (ε + 1) * G' 0 1 + 1 / 4 * (ε - 1) * G' 1 1) * c
    · linear_combination (1 / 2 * a * (sign t * U.1 t)) * n + (1 / 4 * (ε - 1) * G' 0 0 - 1 / 4 * (ε + 1) * G' 1 0) * c
    · linear_combination (-(1 / 2) * a * (sign t * U.1 t)) * n + (1 / 4 * (ε - 1) * G' 0 1 - 1 / 4 * (ε + 1) * G' 1 1) * c
  have e := key (if s = t + 1 then 1 else 0) (if t = s + 1 then 1 else 0) (if t = s then 1 else 0)
    (by by_cases h : t = s <;> simp [h]) p q
  have x : ∀ r, X (shift ε * U) (t, r) (s, q) = DW (shift ε * U) (t, r) (s, q) - 0.7 * (if ((t, r) : Fin 8 × Fin 2) = (s, q) then 1 else 0) := fun r => by
    rw [X, Matrix.sub_apply, Matrix.smul_apply, Matrix.one_apply, smul_eq_mul]
  show _ = Y U (t, p) (s, q) + ε * Y' U (t, p) (s, q)
  simp only [x, Lm, if_true, DW, Y, Y', j, u1, u1', u2]
  split_ifs at e ⊢ <;> linear_combination e

theorem Y_det (U : Config) : (Y U).det ≠ 0 := by
  intro h
  obtain ⟨v, v0, hv⟩ := exists_mulVec_eq_zero_iff.mpr h
  apply v0
  have row : ∀ t p, (Y U *ᵥ v) (t, p) = 0 := fun t p => by rw [hv]; rfl
  simp only [mulVec, dotProduct, Fintype.sum_prod_type, Fin.sum_univ_two, Y, sub_mul, ite_mul, zero_mul, sum_add_distrib, sum_sub_distrib,
    sum_ite_eq, sum_ite_eq', mem_univ, if_true] at row
  have g : (1 + γ₀) 0 0 = 1 ∧ (1 + γ₀) 0 1 = 1 ∧ (1 + γ₀) 1 0 = 1 ∧ (1 + γ₀) 1 1 = 1 ∧ (1 - γ₀) 0 0 = 1 ∧ (1 - γ₀) 0 1 = -1 ∧ (1 - γ₀) 1 0 = -1
      ∧ (1 - γ₀) 1 1 = 1 := by simp [γ₀]
  obtain ⟨g1, g2, g3, g4, g5, g6, g7, g8⟩ := g
  have eq' : ∀ t, v (t + 1, 0) = v (t + 1, 1) := fun t => by
    have r0 := row t 0; have r1 := row t 1
    rw [g1, g2, g5, g6] at r0; rw [g3, g4, g7, g8] at r1
    have z : sign t * (U.1 t : ℂ) * (v (t + 1, 0) - v (t + 1, 1)) = 0 := by linear_combination r1 - r0
    have s : sign t ≠ 0 := by rw [sign]; split_ifs <;> simp
    exact sub_eq_zero.mp ((mul_eq_zero.mp z).resolve_left (mul_ne_zero s (Circle.coe_ne_zero _)))
  have eq : ∀ t, v (t, 0) = v (t, 1) := fun t => by have := eq' (t - 1); rwa [sub_add_cancel] at this
  have nil : ∀ t, v (t, 0) = 0 := fun t => by
    have r0 := row t 0
    rw [g1, g2, g5, g6, ← eq t, ← eq (t + 1)] at r0
    have b : blk U t 0 0 + blk U t 1 0 + blk U t 0 1 + blk U t 1 1 = ((2.6 - 2 * (U.2 t : ℂ).re : ℝ) : ℂ) := by
      have c := Complex.add_conj (U.2 t : ℂ)
      simp [blk, γ₁]
      push_cast at c
      linear_combination -c
    have z : (blk U t 0 0 + blk U t 1 0 + blk U t 0 1 + blk U t 1 1) * v (t, 0) = 0 := by linear_combination 2 * r0
    rw [b] at z
    refine (mul_eq_zero.mp z).resolve_left (Complex.ofReal_ne_zero.mpr ?_)
    have l : (U.2 t : ℂ).re ≤ 1 := (Complex.re_le_norm _).trans (by simp)
    exact ne_of_gt (by norm_num; linarith)
  ext ⟨t, p⟩
  fin_cases p
  · exact nil t
  · exact (eq t).symm.trans (nil t)

/-- For each field only finitely many shifts make X singular. -/
theorem shift_finite (U : Config) : {ε : Circle | (X (shift ε * U)).det = 0}.Finite := by
  let q : Polynomial ℂ := (Matrix.of fun x y => Polynomial.C (Y U x y) + Polynomial.X * Polynomial.C (Y' U x y)).det
  have ev : ∀ ε : ℂ, q.eval ε = (Y U + ε • Y' U).det := fun ε => by
    rw [← Polynomial.coe_evalRingHom, RingHom.map_det]; congr 1; ext x y; simp; ring
  have q0 : q ≠ 0 := fun h => Y_det U (by have := ev 0; rw [h] at this; simpa using this.symm)
  refine Set.Finite.of_finite_image (f := fun ε : Circle => (ε : ℂ)) ((q.rootSet_finite ℂ).subset ?_) (Circle.coe_injective.injOn)
  rintro _ ⟨ε, h, rfl⟩
  rw [Polynomial.mem_rootSet, Polynomial.coe_aeval_eq_eval]
  refine ⟨q0, ?_⟩
  rw [ev, ← Lm_mul, det_mul, show (X (shift ε * U)).det = 0 from h, mul_zero]

/-- **The fields with a singular kernel have Haar measure zero.** -/
theorem singular_null : haar {U : Config | (X U).det = 0} = 0 := by
  have hh : (haar : Measure Config) = hr Config := rfl
  have sm : MeasurableSet {U : Config | (X U).det = 0} := (isClosed_singleton.preimage (dc.comp X_cont)).measurableSet
  have shc : Continuous shift := by unfold shift; fun_prop
  have mc : Continuous fun p : Circle × Config => shift p.1 * p.2 := (shc.comp continuous_fst).mul continuous_snd
  have Tm : MeasurableSet ((fun p : Circle × Config => shift p.1 * p.2) ⁻¹' {U | (X U).det = 0}) := mc.measurable sm
  have a := Measure.prod_apply (μ := hr Circle) (ν := hr Config) Tm
  have b := Measure.prod_apply_symm (μ := hr Circle) (ν := hr Config) Tm
  have l : ∀ ε : Circle, hr Config (Prod.mk ε ⁻¹' ((fun p : Circle × Config => shift p.1 * p.2) ⁻¹' {U | (X U).det = 0})) = hr Config {U | (X U).det = 0} :=
    fun ε => measure_preimage_mul (hr Config) (shift ε) _
  have na : NullSingletonClass (hr Circle) := by
    have : Nontrivial Circle := ⟨1, Circle.exp Real.pi, fun h => by
      have := congrArg (fun z : Circle => (z : ℂ).re) h
      norm_num [Circle.coe_exp, Complex.exp_pi_mul_I] at this⟩
    infer_instance
  have r : ∀ U : Config, hr Circle ((fun ε => (ε, U)) ⁻¹' ((fun p : Circle × Config => shift p.1 * p.2) ⁻¹' {U | (X U).det = 0})) = 0 :=
    fun U => (shift_finite U).measure_zero _
  simp only [l, lintegral_const, measure_univ, mul_one] at a
  simp only [r, lintegral_zero] at b
  rw [hh, ← a, b]

end Overlap

#print axioms Overlap.singular_null
