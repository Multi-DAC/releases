import Op

/-!
# One angle: from a checked matrix product to det D

Q₀ is a guess for Q = (X†X)^(-1/2) and V₀ a matrix close to X Q₀. If V₀ V₀† is close to 1, Q₀ is Hermitian and 1.1 - Q₀ has norm at most
1.1, then V₀ is close to X Q: the difference E = Q₀ - Q satisfies Q₀ E + E Q = Q₀² - Q², where Q₀ ≥ 0 and Q > 0 (`Q_mid`).
-/

open Complex Matrix Finset
open scoped Matrix.Norms.L2Operator

namespace Witness

section general
variable {n : Type*} [Fintype n] [DecidableEq n]

theorem one_norm_le : ‖(1 : Matrix n n ℂ)‖ ≤ 1 := norm_le_of_sum zero_le_one fun v => by simp

theorem form_le (M : Matrix n n ℂ) (u : EuclideanSpace ℂ n) (hu : ‖u‖ = 1) : ‖star u.ofLp ⬝ᵥ (M *ᵥ u.ofLp)‖ ≤ ‖M‖ := by
  have h := l2_opNorm_mulVec M u
  have e : star u.ofLp ⬝ᵥ (M *ᵥ u.ofLp) = inner ℂ u (WithLp.toLp 2 (M *ᵥ u.ofLp) : EuclideanSpace ℂ n) := by
    rw [EuclideanSpace.inner_eq_star_dotProduct, dotProduct_comm]
  rw [e]
  refine (norm_inner_le_norm _ _).trans ?_
  rw [hu, one_mul]; rw [hu, mul_one] at h; exact h

theorem unit_form (u : EuclideanSpace ℂ n) (hu : ‖u‖ = 1) : star u.ofLp ⬝ᵥ u.ofLp = 1 := by
  rw [dotProduct_comm, ← EuclideanSpace.inner_eq_star_dotProduct, inner_self_eq_norm_sq_to_K, hu]; simp

/-- A matrix near c is at least c - r. -/
theorem form_ge {M : Matrix n n ℂ} {c r : ℝ} (h : ‖(c : ℂ) • (1 : Matrix n n ℂ) - M‖ ≤ r) (u : EuclideanSpace ℂ n) (hu : ‖u‖ = 1) :
    c - r ≤ (star u.ofLp ⬝ᵥ (M *ᵥ u.ofLp)).re := by
  have f := (Complex.re_le_norm _).trans ((form_le _ u hu).trans h)
  rw [sub_mulVec, dotProduct_sub, smul_mulVec, one_mulVec, dotProduct_smul, unit_form u hu] at f
  simp at f; linarith

/-- The Sylvester step: if A E + E B = C with E Hermitian, A ≥ a and B ≥ b, then (a + b) |E| ≤ |C|. -/
theorem sylvester {A B C E : Matrix n n ℂ} (hE : E.IsHermitian) (h : A * E + E * B = C) {a b : ℝ} (hab : 0 < a + b)
    (hA : ∀ u : EuclideanSpace ℂ n, ‖u‖ = 1 → a ≤ (star u.ofLp ⬝ᵥ (A *ᵥ u.ofLp)).re)
    (hB : ∀ u : EuclideanSpace ℂ n, ‖u‖ = 1 → b ≤ (star u.ofLp ⬝ᵥ (B *ᵥ u.ofLp)).re) : ‖E‖ ≤ ‖C‖ / (a + b) := by
  have sa : IsSelfAdjoint E := hE
  rw [← cfc_id' ℝ E sa]
  refine norm_cfc_le (by positivity) fun x hx => ?_
  rw [hE.spectrum_real_eq_range_eigenvalues] at hx
  obtain ⟨k, rfl⟩ := hx
  set u := hE.eigenvectorBasis k
  set l := hE.eigenvalues k
  have hu : ‖u‖ = 1 := hE.eigenvectorBasis.orthonormal.1 k
  have ev : E *ᵥ u.ofLp = l • u.ofLp := hE.mulVec_eigenvectorBasis k
  have e1 : star u.ofLp ⬝ᵥ ((A * E) *ᵥ u.ofLp) = l * (star u.ofLp ⬝ᵥ (A *ᵥ u.ofLp)) := by
    rw [← mulVec_mulVec, ev, mulVec_smul, dotProduct_smul, Complex.real_smul]
  have e2 : star u.ofLp ⬝ᵥ ((E * B) *ᵥ u.ofLp) = l * (star u.ofLp ⬝ᵥ (B *ᵥ u.ofLp)) := by
    rw [← mulVec_mulVec, dotProduct_mulVec]
    have : star u.ofLp ᵥ* E = l • star u.ofLp := by
      have := congrArg star ev
      rw [star_mulVec, hE.eq] at this
      rw [this]; ext x; simp
    rw [this, smul_dotProduct, Complex.real_smul]
  have f := (form_le C u hu)
  rw [← h, add_mulVec, dotProduct_add, e1, e2, ← mul_add, norm_mul, Complex.norm_real] at f
  have g : a + b ≤ ‖star u.ofLp ⬝ᵥ (A *ᵥ u.ofLp) + star u.ofLp ⬝ᵥ (B *ᵥ u.ofLp)‖ :=
    (add_le_add (hA u hu) (hB u hu)).trans ((le_of_eq (Complex.add_re _ _).symm).trans (Complex.re_le_norm _))
  rw [le_div_iff₀ hab, ← h]
  exact (mul_le_mul_of_nonneg_left g (norm_nonneg _)).trans f

end general

variable (i j : Fin 2) (φ : ℝ)

theorem inv_sqrt_range {x : ℝ} (h : x ∈ Set.Icc (0.468 : ℝ) 1.75) : 0.755 ≤ (√x)⁻¹ ∧ (√x)⁻¹ ≤ 1.462 := by
  have pos : 0 < √x := Real.sqrt_pos.mpr (by linarith [h.1])
  constructor
  · rw [le_inv_comm₀ (by norm_num) pos]
    exact Real.sqrt_le_iff.mpr ⟨by norm_num, h.2.trans (by norm_num)⟩
  · rw [inv_le_comm₀ pos (by norm_num)]
    exact Real.le_sqrt_of_sq_le (le_trans (by norm_num) h.1)

theorem Q_norm : ‖Q i j φ‖ ≤ 1.462 := by
  refine norm_cfc_le (by norm_num) fun x hx => ?_
  rw [(H_herm i j φ).spectrum_real_eq_range_eigenvalues] at hx
  obtain ⟨k, rfl⟩ := hx
  have := inv_sqrt_range (H_eig i j φ k)
  rw [Real.norm_eq_abs, abs_le]; constructor <;> linarith

theorem Q_mid : ‖((1.1 : ℝ) : ℂ) • (1 : Matrix Idx Idx ℂ) - Q i j φ‖ ≤ 0.362 := by
  have sa : IsSelfAdjoint (H i j φ) := H_herm i j φ
  have e : ((1.1 : ℝ) : ℂ) • (1 : Matrix Idx Idx ℂ) = cfc (fun _ : ℝ => (1.1 : ℝ)) (H i j φ) := by
    rw [cfc_const _ _ sa, Algebra.algebraMap_eq_smul_one]; ext x y; simp [Matrix.smul_apply]
  rw [e, Q, ← cfc_sub _ _ _ (H_cont i j φ _) (H_cont i j φ _)]
  refine norm_cfc_le (by norm_num) fun x hx => ?_
  rw [(H_herm i j φ).spectrum_real_eq_range_eigenvalues] at hx
  obtain ⟨k, rfl⟩ := hx
  have := inv_sqrt_range (H_eig i j φ k)
  rw [Real.norm_eq_abs, abs_le]; constructor <;> linarith

/-- The guess is as good as its check. -/
theorem guess {Q₀ V₀ : Matrix Idx Idx ℂ} (herm : Q₀.IsHermitian) (mid : ‖((1.1 : ℝ) : ℂ) • (1 : Matrix Idx Idx ℂ) - Q₀‖ ≤ 1.1)
    {η ρ : ℝ} (hη : ‖X i j φ * Q₀ - V₀‖ ≤ η) (hρ : ‖V₀ * V₀ᴴ - 1‖ ≤ ρ) (sη : η ≤ 0.01) (sρ : ρ ≤ 0.01) :
    ‖X i j φ * Q i j φ - V₀‖ ≤ 4 * ρ + 13 * η := by
  set Y := X i j φ
  set q := Q i j φ
  have η0 : 0 ≤ η := (norm_nonneg _).trans hη
  have ρ0 : 0 ≤ ρ := (norm_nonneg _).trans hρ
  have qh : qᴴ = q := (Q_herm i j φ).eq
  have hq : q * (Yᴴ * Y) * q = 1 := QHQ i j φ
  -- q (Y†Y) is a left inverse of q, so also a right one
  have hq' : q * q * (Yᴴ * Y) = 1 := by rw [Matrix.mul_assoc]; exact mul_eq_one_comm.mp hq
  have hq'' : Yᴴ * Y * (q * q) = 1 := mul_eq_one_comm.mp hq'
  have v0 : ‖V₀‖ ≤ 1.01 := by
    have a := l2_opNorm_conjTranspose_mul_self V₀ᴴ
    rw [conjTranspose_conjTranspose, l2_opNorm_conjTranspose] at a
    have b := norm_add_le (V₀ * V₀ᴴ - 1) 1
    rw [sub_add_cancel, a] at b
    nlinarith [norm_nonneg V₀, one_norm_le (n := Idx)]
  have w0 : ‖Y * Q₀‖ ≤ 1.02 := by
    have := norm_add_le (Y * Q₀ - V₀) V₀
    rw [sub_add_cancel] at this; linarith
  have r : ‖Y * Q₀ * (Y * Q₀)ᴴ - 1‖ ≤ ρ + 2.03 * η := by
    have e : Y * Q₀ * (Y * Q₀)ᴴ - 1 = (V₀ * V₀ᴴ - 1) + ((Y * Q₀ - V₀) * (Y * Q₀)ᴴ + V₀ * (Y * Q₀ - V₀)ᴴ) := by
      rw [conjTranspose_sub, Matrix.sub_mul, Matrix.mul_sub]; abel
    rw [e]
    have a := (norm_mul_le (Y * Q₀ - V₀) (Y * Q₀)ᴴ).trans (mul_le_mul hη ((l2_opNorm_conjTranspose _).le.trans w0) (norm_nonneg _) η0)
    have b := (norm_mul_le V₀ (Y * Q₀ - V₀)ᴴ).trans (mul_le_mul v0 ((l2_opNorm_conjTranspose _).le.trans hη) (norm_nonneg _) (by norm_num))
    refine (norm_add_le _ _).trans ?_
    have := norm_add_le ((Y * Q₀ - V₀) * (Y * Q₀)ᴴ) (V₀ * (Y * Q₀ - V₀)ᴴ)
    linarith
  -- Q₀² - Q² in terms of that residue
  have sq : Q₀ * Q₀ - q * q = q * (Y * q)ᴴ * (Y * Q₀ * (Y * Q₀)ᴴ - 1) * (Y * q * q) := by
    have l : q * (Y * q)ᴴ * Y = 1 := by
      rw [conjTranspose_mul, qh, ← Matrix.mul_assoc, Matrix.mul_assoc _ Yᴴ Y]; exact hq'
    have l' : Yᴴ * (Y * q * q) = 1 := by
      rw [Matrix.mul_assoc Y, ← Matrix.mul_assoc]; exact hq''
    have a : q * (Y * q)ᴴ * (Y * Q₀ * (Y * Q₀)ᴴ) * (Y * q * q) = Q₀ * Q₀ := by
      calc _ = (q * (Y * q)ᴴ * Y) * Q₀ * (Q₀ * (Yᴴ * (Y * q * q))) := by
            rw [conjTranspose_mul Y Q₀, herm.eq]; simp only [Matrix.mul_assoc]
        _ = Q₀ * Q₀ := by rw [l, l', Matrix.one_mul, Matrix.mul_one]
    have b : q * (Y * q)ᴴ * (Y * q * q) = q * q := by
      calc _ = (q * (Y * q)ᴴ * Y) * (q * q) := by simp only [Matrix.mul_assoc]
        _ = q * q := by rw [l, Matrix.one_mul]
    rw [Matrix.mul_sub, Matrix.sub_mul, a, Matrix.mul_one, b]
  have vn : ‖Y * q‖ ≤ 1 := V_norm i j φ
  have qn : ‖q‖ ≤ 1.462 := Q_norm i j φ
  have c : ‖Q₀ * Q₀ - q * q‖ ≤ 2.138 * (ρ + 2.03 * η) := by
    rw [sq]
    have a : ‖q * (Y * q)ᴴ‖ ≤ 1.462 := (norm_mul_le _ _).trans (by rw [l2_opNorm_conjTranspose]; nlinarith [norm_nonneg q, norm_nonneg (Y * q)])
    have b : ‖Y * q * q‖ ≤ 1.462 := (norm_mul_le _ _).trans (by nlinarith [norm_nonneg q, norm_nonneg (Y * q)])
    have s : 0 ≤ ρ + 2.03 * η := by positivity
    calc _ ≤ ‖q * (Y * q)ᴴ‖ * ‖Y * Q₀ * (Y * Q₀)ᴴ - 1‖ * ‖Y * q * q‖ :=
          (norm_mul_le _ _).trans (mul_le_mul_of_nonneg_right (norm_mul_le _ _) (norm_nonneg _))
      _ ≤ 1.462 * (ρ + 2.03 * η) * 1.462 := by gcongr
      _ ≤ 2.138 * (ρ + 2.03 * η) := by nlinarith
  have E : ‖Q₀ - q‖ ≤ ‖Q₀ * Q₀ - q * q‖ / (0 + 0.738) := by
    refine sylvester (A := Q₀) (B := q) (herm.sub (Q_herm i j φ)) ?_ (by norm_num) (fun u hu => ?_) (fun u hu => ?_)
    · rw [Matrix.mul_sub, Matrix.sub_mul]; abel
    · have := form_ge mid u hu; linarith
    · have := form_ge (Q_mid i j φ) u hu; linarith
  have E' : ‖Q₀ - q‖ ≤ 2.9 * (ρ + 2.03 * η) := by
    refine E.trans ?_
    rw [div_le_iff₀ (by norm_num)]
    nlinarith
  have d : Y * q - V₀ = -(Y * (Q₀ - q)) + (Y * Q₀ - V₀) := by rw [Matrix.mul_sub]; abel
  rw [d]
  have x : ‖Y * (Q₀ - q)‖ ≤ 1.323 * (2.9 * (ρ + 2.03 * η)) :=
    (norm_mul_le _ _).trans (mul_le_mul (X_norm i j φ) E' (norm_nonneg _) (by norm_num))
  refine (norm_add_le _ _).trans ?_
  rw [norm_neg]
  nlinarith

/-- det D against the determinant of any matrix M close to (1 + V₀) / 2. -/
theorem guess_det {V₀ M : Matrix Idx Idx ℂ} {ε ε' : ℝ} (h : ‖X i j φ * Q i j φ - V₀‖ ≤ ε) (hM : ‖(1 / 2 : ℂ) • (1 + V₀) - M‖ ≤ ε')
    (s : ε / 2 + ε' ≤ 0.001) : ‖(D i j φ).det - M.det‖ ≤ 17 * (ε / 2 + ε') := by
  have e0 : 0 ≤ ε / 2 + ε' := add_nonneg (div_nonneg ((norm_nonneg _).trans h) (by norm_num)) ((norm_nonneg _).trans hM)
  have c : ‖D i j φ - M‖ ≤ ε / 2 + ε' := by
    have e : D i j φ - M = (1 / 2 : ℂ) • (X i j φ * Q i j φ - V₀) + ((1 / 2 : ℂ) • (1 + V₀) - M) := by rw [D]; module
    rw [e]
    refine (norm_add_le _ _).trans (add_le_add ?_ hM)
    rw [norm_smul, show ‖(1 / 2 : ℂ)‖ = 1 / 2 by norm_num]; linarith
  have d : ‖M‖ ≤ 1 + (ε / 2 + ε') := by
    have := norm_sub_le (D i j φ) (D i j φ - M)
    rw [sub_sub_cancel] at this
    linarith [D_norm i j φ]
  have k := det_sub_le (D i j φ) M (r := 1 + (ε / 2 + ε')) (by linarith) e0
    (fun x => (row_le _ x).trans (pow_le_pow_left₀ (norm_nonneg _) ((D_norm i j φ).trans (by linarith)) 2))
    (fun x => (row_le _ x).trans (pow_le_pow_left₀ (norm_nonneg _) d 2))
    (fun x => (row_le (D i j φ - M) x).trans (pow_le_pow_left₀ (norm_nonneg _) c 2))
  have p : (1 + (ε / 2 + ε')) ^ 15 ≤ 17 / 16 := (pow_le_pow_left₀ (by linarith) (by linarith : _ ≤ (1.001 : ℝ)) 15).trans (by norm_num)
  simp only [Idx, Fintype.card_prod, Fintype.card_fin, Nat.reduceMul, Nat.add_one_sub_one, Nat.cast_ofNat, Nat.reduceSub] at k
  refine k.trans (mul_le_mul_of_nonneg_right ?_ e0)
  linarith

end Witness
