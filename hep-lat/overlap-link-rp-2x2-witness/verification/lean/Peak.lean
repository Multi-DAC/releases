import Limit

/-! # The observable: a difference of two peaks -/

open Complex Matrix MeasureTheory Finset Filter
open scoped ComplexConjugate Real Topology

namespace Overlap

/-- The peak at 1: a product of (1 + cos α)/2 over the links, equal to 1 at 1 and smaller everywhere else. -/
noncomputable def p (V : Links) : ℝ := ∏ t, (1 + (V t : ℂ).re) / 2

theorem re_le (z : Circle) : (z : ℂ).re ≤ 1 := (Complex.re_le_norm _).trans (by simp)
theorem le_re (z : Circle) : -1 ≤ (z : ℂ).re := by have := (abs_le.mp ((Complex.abs_re_le_norm (z : ℂ)).trans (by simp : ‖(z : ℂ)‖ ≤ 1))).1; exact this

theorem p_cont : Continuous p := by unfold p; fun_prop

theorem p_nonneg (V : Links) : 0 ≤ p V := prod_nonneg fun t _ => by linarith [le_re (V t)]

theorem p_one : p 1 = 1 := by simp [p]

theorem p_lt {V : Links} (h : V ≠ 1) : p V < 1 := by
  obtain ⟨t, ht⟩ := Function.ne_iff.mp h
  have lt : (V t : ℂ).re < 1 := by
    refine lt_of_le_of_ne (re_le _) fun e => ht ?_
    have n : (V t : ℂ).re ^ 2 + (V t : ℂ).im ^ 2 = 1 := by
      have := Circle.normSq_coe (V t); rw [Complex.normSq_apply] at this; linarith
    have i : (V t : ℂ).im = 0 := by rw [e] at n; nlinarith
    exact Circle.ext (Complex.ext (by simpa using e) (by simpa using i))
  rw [p, ← mul_prod_erase _ _ (mem_univ t)]
  have r : ∏ x ∈ univ.erase t, (1 + (V x : ℂ).re) / 2 ≤ 1 :=
    prod_le_one₀ (fun x _ => by linarith [le_re (V x)]) fun x _ => by linarith [re_le (V x)]
  have r0 : 0 ≤ ∏ x ∈ univ.erase t, (1 + (V x : ℂ).re) / 2 := prod_nonneg fun x _ => by linarith [le_re (V x)]
  nlinarith [le_re (V t)]

theorem p_le (V : Links) : p V ≤ 1 := by
  by_cases e : V = 1
  · rw [e, p_one]
  · exact (p_lt e).le

/-- The weight of the space links in the integral: det D averaged over the time links, times Wilson's weight. -/
noncomputable def g (β : ℝ) (W : Links) : ℝ := (k W).re * Real.exp (-β * S₁ W)

theorem S₁_range (W : Links) : 0 ≤ S₁ W ∧ S₁ W ≤ 16 := by
  constructor
  · exact sum_nonneg fun t _ => by linarith [re_le (W (t + 1) * (W t)⁻¹)]
  · calc S₁ W ≤ ∑ _t : Fin 8, (2 : ℝ) := sum_le_sum fun t _ => by linarith [le_re (W (t + 1) * (W t)⁻¹)]
      _ = 16 := by simp; norm_num

theorem kr_le (W : Links) : (k W).re ≤ 1 := (Complex.re_le_norm _).trans (k_range W).2.2

theorem g_int (β : ℝ) : Integrable (g β) (hr Links) := by
  have S₁c := S₁_cont
  have b : Integrable (fun W => Real.exp (-β * S₁ W)) (hr Links) :=
    (by fun_prop : Continuous fun W => Real.exp (-β * S₁ W)).integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)
  refine b.bdd_mul (c := 1) (Complex.measurable_re.comp k_meas.measurable).aestronglyMeasurable (ae_of_all _ fun W => ?_)
  rw [Real.norm_eq_abs, abs_of_nonneg (k_range W).2.1]; exact kr_le W

theorem g_contAt (β : ℝ) (i j : Fin 2) : ContinuousAt (g β) (B i j) := by
  have S₁c := S₁_cont
  exact (Complex.continuous_re.continuousAt.comp (k_contAt i j)).mul (by fun_prop : Continuous fun W => Real.exp (-β * S₁ W)).continuousAt

/-- The integral of the n-th power of the peak at B i j. -/
noncomputable def J (n : ℕ) (β : ℝ) (i j : Fin 2) : ℝ := ∫ W, p ((B i j)⁻¹ * W) ^ n * g β W ∂hr Links

noncomputable def N (n : ℕ) : ℝ := ∫ W, p W ^ n ∂hr Links

theorem N_nonneg (n : ℕ) : 0 ≤ N n := integral_nonneg fun W => pow_nonneg (p_nonneg W) n

theorem N_eq (n : ℕ) (i j : Fin 2) : ∫ W, p ((B i j)⁻¹ * W) ^ n ∂hr Links = N n := integral_mul_left_eq_self (fun W => p W ^ n) _

theorem p_int (n : ℕ) (i j : Fin 2) : Integrable (fun W : Links => p ((B i j)⁻¹ * W) ^ n) (hr Links) :=
  ((p_cont.comp (continuous_const_mul _)).pow n).integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)

theorem pg_int (n : ℕ) (β : ℝ) (i j : Fin 2) : Integrable (fun W => p ((B i j)⁻¹ * W) ^ n * g β W) (hr Links) :=
  (g_int β).bdd_mul (c := 1) (p_int n i j).aestronglyMeasurable (ae_of_all _ fun W => by
    rw [Real.norm_eq_abs, abs_of_nonneg (pow_nonneg (p_nonneg _) n)]; exact pow_le_one₀ (p_nonneg _) (p_le _))

/-- Normalised, the peaks see only the point they stand on. -/
theorem J_lim (β : ℝ) (i j : Fin 2) : Tendsto (fun n => (N n)⁻¹ * J n β i j) atTop (𝓝 (g β (B i j))) := by
  have c : Continuous fun W : Links => p ((B i j)⁻¹ * W) := p_cont.comp (continuous_const_mul _)
  have h := tendsto_setIntegral_pow_smul_of_unique_maximum_of_isCompact_of_integrableOn (μ := hr Links) (s := Set.univ) (x₀ := B i j)
    (g := g β) isCompact_univ c.continuousOn
    (fun W _ hW => by
      rw [inv_mul_cancel, p_one]
      exact p_lt fun e => hW (by rw [← mul_one (B i j), ← e, mul_inv_cancel_left]))
    (fun W _ => p_nonneg _) (by rw [inv_mul_cancel, p_one]; exact one_pos) (by simp) (g_int β).integrableOn (g_contAt β i j).continuousWithinAt
  simp only [Measure.restrict_univ, smul_eq_mul, N_eq] at h
  exact h

theorem exp_close {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) : |Real.exp (-a) - Real.exp (-b)| ≤ |a - b| := by
  have key : ∀ {a b : ℝ}, 0 ≤ a → a ≤ b → |Real.exp (-a) - Real.exp (-b)| ≤ |a - b| := by
    intro a b ha h
    have e : Real.exp (-b) = Real.exp (-a) * Real.exp (a - b) := by rw [← Real.exp_add]; congr 1; ring
    have m := Real.add_one_le_exp (a - b)
    have o : Real.exp (-a) ≤ 1 := Real.exp_le_one_iff.mpr (by linarith)
    have o' : Real.exp (a - b) ≤ 1 := Real.exp_le_one_iff.mpr (by linarith)
    have z := Real.exp_pos (-a)
    rw [abs_of_nonneg (by rw [e]; nlinarith), abs_of_nonpos (by linarith), e]
    nlinarith
  rcases le_total a b with h | h
  · exact key ha h
  · rw [abs_sub_comm, abs_sub_comm a b]; exact key hb h

/-- The normalised integrals move slowly with β, at a rate that does not depend on n. -/
theorem J_close (n : ℕ) (i j : Fin 2) {β β' : ℝ} (h : 0 ≤ β) (h' : 0 ≤ β') : |(N n)⁻¹ * J n β i j - (N n)⁻¹ * J n β' i j| ≤ 16 * |β - β'| := by
  have d : |J n β i j - J n β' i j| ≤ N n * (16 * |β - β'|) := by
    rw [J, J, ← integral_sub (pg_int n β i j) (pg_int n β' i j), ← N_eq n i j, ← integral_mul_const, ← Real.norm_eq_abs]
    refine norm_integral_le_of_norm_le ((p_int n i j).mul_const _) (ae_of_all _ fun W => ?_)
    rw [← mul_sub, norm_mul, Real.norm_eq_abs, abs_of_nonneg (pow_nonneg (p_nonneg _) n)]
    refine mul_le_mul_of_nonneg_left ?_ (pow_nonneg (p_nonneg _) n)
    have s := S₁_range W
    have e := exp_close (mul_nonneg h s.1) (mul_nonneg h' s.1)
    rw [g, g, ← mul_sub, norm_mul, Real.norm_eq_abs, Real.norm_eq_abs, abs_of_nonneg (k_range W).2.1, neg_mul, neg_mul]
    have q : |β * S₁ W - β' * S₁ W| ≤ 16 * |β - β'| := by
      rw [← sub_mul, abs_mul, abs_of_nonneg s.1]; nlinarith [abs_nonneg (β - β')]
    calc (k W).re * |Real.exp (-(β * S₁ W)) - Real.exp (-(β' * S₁ W))| ≤ 1 * (16 * |β - β'|) :=
          mul_le_mul (kr_le W) (e.trans q) (abs_nonneg _) zero_le_one
      _ = _ := one_mul _
  rw [← mul_sub, abs_mul, abs_of_nonneg (inv_nonneg.mpr (N_nonneg n))]
  rcases eq_or_lt_of_le (N_nonneg n) with z | z
  · rw [← z]; simp
  · calc (N n)⁻¹ * |J n β i j - J n β' i j| ≤ (N n)⁻¹ * (N n * (16 * |β - β'|)) := mul_le_mul_of_nonneg_left d (inv_nonneg.mpr z.le)
      _ = _ := by rw [inv_mul_cancel_left₀ z.ne']

end Overlap

#print axioms Overlap.J_lim
#print axioms Overlap.J_close
