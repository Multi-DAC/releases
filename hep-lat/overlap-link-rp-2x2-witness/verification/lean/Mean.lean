import Op
import Trig
import InvSqrt

/-!
# The mean of det D over n angles is its mean over the circle, up to a proved and tiny error

With a polynomial in the place of the inverse root, det D is a trigonometric polynomial in φ/8, and the mean over enough angles is exact.
det D has period 2π in φ, so n angles on the circle do the work of 8n.
-/

open Complex Matrix Finset Polynomial MeasureTheory
open scoped Real ComplexConjugate

namespace Witness

/-! ## Degrees -/

/-- Every entry is a trigonometric polynomial of degree at most N. -/
def mtrig (N : ℕ) (A : ℝ → Matrix Idx Idx ℂ) : Prop := ∀ x y, (fun θ => A θ x y) ∈ trig N

theorem trig_conj {N : ℕ} {f : ℝ → ℂ} (hf : f ∈ trig N) : (fun θ => conj (f θ)) ∈ trig N := by
  induction hf using Submodule.span_induction with
  | mem x h =>
    obtain ⟨m, hm, rfl⟩ := h
    have e : (fun θ => conj (wave m θ)) = wave (-m) := by
      ext θ; rw [wave, wave, ← Complex.exp_conj]; congr 1; simp
    rw [e]; exact wave_mem (by rwa [Int.natAbs_neg])
  | zero => convert (trig N).zero_mem using 1; ext θ; simp
  | add f g _ _ hf hg => simpa [Pi.add_def] using (trig N).add_mem hf hg
  | smul c f _ hf => simpa [Pi.smul_def] using (trig N).smul_mem (conj c) hf

theorem mtrig_mono {N M : ℕ} (h : N ≤ M) {A : ℝ → Matrix Idx Idx ℂ} (hA : mtrig N A) : mtrig M A := fun x y => trig_mono h (hA x y)

theorem mtrig_mul {N M : ℕ} {A B : ℝ → Matrix Idx Idx ℂ} (hA : mtrig N A) (hB : mtrig M B) : mtrig (N + M) fun θ => A θ * B θ := by
  intro x y
  have e : (fun θ => (A θ * B θ) x y) = ∑ z, (fun θ => A θ x z) * fun θ => B θ z y := by
    ext θ; simp [Matrix.mul_apply, Finset.sum_apply]
  rw [e]; exact Submodule.sum_mem _ fun z _ => trig_mul (hA x z) (hB z y)

theorem mtrig_add {N : ℕ} {A B : ℝ → Matrix Idx Idx ℂ} (hA : mtrig N A) (hB : mtrig N B) : mtrig N fun θ => A θ + B θ :=
  fun x y => (trig N).add_mem (hA x y) (hB x y)

theorem mtrig_smul {N : ℕ} {A : ℝ → Matrix Idx Idx ℂ} (c : ℂ) (hA : mtrig N A) : mtrig N fun θ => c • A θ :=
  fun x y => (trig N).smul_mem c (hA x y)

theorem mtrig_const (N : ℕ) (M : Matrix Idx Idx ℂ) : mtrig N fun _ => M := fun x y => const_mem (M x y) N

theorem mtrig_pow {N : ℕ} {A : ℝ → Matrix Idx Idx ℂ} (hA : mtrig N A) (k : ℕ) : mtrig (k * N) fun θ => A θ ^ k := by
  induction k with
  | zero => simpa using mtrig_const 0 1
  | succ k ih => simpa only [pow_succ, add_mul, one_mul] using mtrig_mul ih hA

theorem mtrig_aeval {N d : ℕ} {A : ℝ → Matrix Idx Idx ℂ} (hA : mtrig N A) {p : ℝ[X]} (hp : p.natDegree ≤ d) :
    mtrig (d * N) fun θ => aeval (A θ) p := by
  intro x y
  have e : (fun θ => (aeval (A θ) p) x y) = ∑ k ∈ range (p.natDegree + 1), (p.coeff k : ℂ) • fun θ => (A θ ^ k) x y := by
    ext θ; simp [aeval_eq_sum_range, Matrix.sum_apply, Finset.sum_apply]
  rw [e]
  refine Submodule.sum_mem _ fun k hk => Submodule.smul_mem _ _ ?_
  exact mtrig_mono (Nat.mul_le_mul_right N ((Nat.lt_succ_iff.mp (mem_range.mp hk)).trans hp)) (mtrig_pow hA k) x y

theorem build_affine (h J f fb u uc m : ℂ) (i j : Fin 2) (x y : Idx) : build h J f fb u uc m i j x y
    = build h J 0 0 u uc m i j x y + f * (build h J 1 0 u uc m i j x y - build h J 0 0 u uc m i j x y)
      + fb * (build h J 0 1 u uc m i j x y - build h J 0 0 u uc m i j x y) := by
  simp only [build]; split_ifs <;> ring

variable (i j : Fin 2)

theorem X_trig : mtrig 1 fun θ => X i j (8 * θ) := by
  intro x y
  have e : (fun θ => X i j (8 * θ) x y)
      = (fun _ => build (1 / 2) I 0 0 (cexp (0.2 * I)) (cexp (-0.2 * I)) 0.7 i j x y)
        + (build (1 / 2) I 1 0 (cexp (0.2 * I)) (cexp (-0.2 * I)) 0.7 i j x y - build (1 / 2) I 0 0 (cexp (0.2 * I)) (cexp (-0.2 * I)) 0.7 i j x y) • wave 1
        + (build (1 / 2) I 0 1 (cexp (0.2 * I)) (cexp (-0.2 * I)) 0.7 i j x y - build (1 / 2) I 0 0 (cexp (0.2 * I)) (cexp (-0.2 * I)) 0.7 i j x y) • wave (-1) := by
    ext θ
    have a1 : cexp (((8 * θ : ℝ) : ℂ) / 8 * I) = wave 1 θ := by rw [wave]; congr 1; push_cast; ring
    have a2 : cexp (-(((8 * θ : ℝ) : ℂ) / 8) * I) = wave (-1) θ := by rw [wave]; congr 1; push_cast; ring
    rw [X, a1, a2, build_affine]
    simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]; ring
  rw [e]
  exact (trig 1).add_mem ((trig 1).add_mem (const_mem _ 1) ((trig 1).smul_mem _ (wave_mem (by simp)))) ((trig 1).smul_mem _ (wave_mem (by simp)))

theorem H_trig : mtrig 2 fun θ => H i j (8 * θ) := by
  have h : mtrig 1 fun θ => (X i j (8 * θ))ᴴ := by
    intro x y
    simp only [conjTranspose_apply, Complex.star_def]
    exact trig_conj (X_trig i j y x)
  have m := mtrig_mul h (X_trig i j)
  simp only [H]; exact m

theorem Dp_trig {p : ℝ[X]} {d : ℕ} (hp : p.natDegree ≤ d) : mtrig (1 + d * 2) fun θ => Dp i j (8 * θ) p :=
  mtrig_smul _ (mtrig_add (mtrig_const _ 1) (mtrig_mul (X_trig i j) (mtrig_aeval (H_trig i j) hp)))

theorem det_trig {p : ℝ[X]} {d : ℕ} (hp : p.natDegree ≤ d) : (fun θ => (Dp i j (8 * θ) p).det) ∈ trig (16 * (1 + d * 2)) := by
  have h := trig_det (Dp_trig i j hp); simpa [Idx] using h

/-! ## The error of the mean, at 8n points on a circle eight times as long -/

/-- How far the polynomial of degree d is from 1/√x between the floor and the ceiling. -/
noncomputable def δ (d : ℕ) : ℝ := √0.993 * 0.3183 ^ (d + 1) / (1 - 0.3183)
/-- The error of D's determinant when the inverse root is replaced by that polynomial. -/
noncomputable def ε (d : ℕ) : ℝ := 16 * (1 + 0.662 * δ d) ^ 15 * (0.662 * δ d)

theorem δ_nonneg (d : ℕ) : 0 ≤ δ d := by unfold δ; apply div_nonneg <;> [positivity; norm_num]

theorem exists_close (d : ℕ) : ∃ q ∈ trig (16 * (1 + d * 2)), ∀ θ, ‖(D i j (8 * θ)).det - q θ‖ ≤ ε d := by
  obtain ⟨p, hp, hc⟩ := exists_poly (t := 0.3183) (c := 0.993) (α := 0.468) (β := 1.75) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) d
  exact ⟨_, det_trig i j hp, fun θ => det_close i j (8 * θ) (δ_nonneg d) hc⟩

theorem ε_tendsto : Filter.Tendsto ε Filter.atTop (nhds 0) := by
  have h : Filter.Tendsto δ Filter.atTop (nhds 0) := by
    have := (tendsto_pow_atTop_nhds_zero_of_lt_one (r := (0.3183 : ℝ)) (by norm_num) (by norm_num)).comp (Filter.tendsto_add_atTop_nat 1)
    have := (this.const_mul √0.993).div_const (1 - 0.3183)
    rw [show δ = fun d => √0.993 * 0.3183 ^ (d + 1) / (1 - 0.3183) from rfl]
    simpa using this
  have c : Continuous fun x : ℝ => 16 * (1 + 0.662 * x) ^ 15 * (0.662 * x) := by fun_prop
  have := (c.tendsto 0).comp h
  rw [show ε = fun d => 16 * (1 + 0.662 * δ d) ^ 15 * (0.662 * δ d) from rfl]
  simpa [Function.comp_def] using this

theorem det_continuous : Continuous fun θ => (D i j (8 * θ)).det := by
  refine continuous_of_uniform_approx_of_continuous fun u hu => ?_
  obtain ⟨e, he, hu⟩ := Metric.mem_uniformity_dist.mp hu
  obtain ⟨d, hd⟩ := (ε_tendsto.eventually (gt_mem_nhds he)).exists
  obtain ⟨q, hq, hc⟩ := exists_close i j d
  exact ⟨q, trig_continuous hq, fun θ => hu (by rw [dist_eq_norm]; exact (hc θ).trans_lt hd)⟩

theorem mean_long {d K : ℕ} (h : 16 * (1 + d * 2) < K) :
    ‖mean K (fun θ => (D i j (8 * θ)).det) - circleMean fun θ => (D i j (8 * θ)).det‖ ≤ 2 * ε d := by
  obtain ⟨q, hq, hc⟩ := exists_close i j d
  exact mean_sub_le h (det_continuous i j) hq hc

end Witness

#print axioms Witness.mean_long
