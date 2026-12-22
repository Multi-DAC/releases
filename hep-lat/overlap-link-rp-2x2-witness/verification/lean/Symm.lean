import Kernel

/-! # K is real and symmetric, and its two diagonal entries are equal -/

open Complex Matrix Finset MeasureTheory
open scoped Real ComplexConjugate

namespace Witness

/-- The overlap matrix of any X. -/
noncomputable def ov (Y : Matrix Idx Idx ℂ) : Matrix Idx Idx ℂ := (1 / 2 : ℂ) • (1 + Y * cfc (fun x : ℝ => (√x)⁻¹) (Yᴴ * Y))

theorem D_eq (i j : Fin 2) (φ : ℝ) : D i j φ = ov (X i j φ) := rfl

theorem cfc_conj {U A : Matrix Idx Idx ℂ} (h1 : Uᴴ * U = 1) (h2 : U * Uᴴ = 1) (hA : A.IsHermitian) (f : ℝ → ℝ) :
    cfc f (U * A * Uᴴ) = U * cfc f A * Uᴴ := by
  let u : unitary (Matrix Idx Idx ℂ) := ⟨U, Unitary.mem_iff.mpr ⟨h1, h2⟩⟩
  have e : ∀ M : Matrix Idx Idx ℂ, Unitary.conjStarAlgAut ℝ (Matrix Idx Idx ℂ) u M = U * M * Uᴴ := fun M => Unitary.conjStarAlgAut_apply u M
  rw [← e, ← e]
  have sa : IsSelfAdjoint A := hA
  refine (StarAlgHomClass.map_cfc (S := ℝ) (Unitary.conjStarAlgAut ℝ (Matrix Idx Idx ℂ) u) _ A ((Matrix.finite_real_spectrum (A := A)).continuousOn f) ?_ sa (sa.map _)).symm
  have : (fun M => Unitary.conjStarAlgAut ℝ (Matrix Idx Idx ℂ) u M) = fun M => U * M * Uᴴ := funext e
  change Continuous fun M => Unitary.conjStarAlgAut ℝ (Matrix Idx Idx ℂ) u M
  rw [this]; fun_prop

/-- A unitary change of basis leaves the determinant alone. -/
theorem det_ov_conj {U Y : Matrix Idx Idx ℂ} (h1 : Uᴴ * U = 1) (h2 : U * Uᴴ = 1) : (ov (U * Y * Uᴴ)).det = (ov Y).det := by
  have a : (U * Y * Uᴴ)ᴴ * (U * Y * Uᴴ) = U * (Yᴴ * Y) * Uᴴ := by
    rw [conjTranspose_mul, conjTranspose_mul, conjTranspose_conjTranspose]
    calc _ = U * Yᴴ * (Uᴴ * U) * Y * Uᴴ := by simp only [Matrix.mul_assoc]
      _ = _ := by rw [h1, Matrix.mul_one]; simp only [Matrix.mul_assoc]
  have e : ov (U * Y * Uᴴ) = U * ov Y * Uᴴ := by
    rw [ov, ov, a, cfc_conj h1 h2 (isHermitian_conjTranspose_mul_self Y)]
    generalize cfc (fun x : ℝ => (√x)⁻¹) (Yᴴ * Y) = q
    rw [show U * Y * Uᴴ * (U * q * Uᴴ) = U * (Y * (Uᴴ * U) * q) * Uᴴ by simp only [Matrix.mul_assoc], h1, Matrix.mul_one, Matrix.mul_smul,
      Matrix.smul_mul, Matrix.mul_add, Matrix.mul_one, Matrix.add_mul, h2]
  have g : U.det * Uᴴ.det = 1 := by rw [← det_mul, h2, det_one]
  rw [e, det_mul, det_mul]; linear_combination (ov Y).det * g

/-- The overlap matrix of X† is the adjoint of that of X. -/
theorem ov_adj (i j : Fin 2) (φ : ℝ) : ov (X i j φ)ᴴ = (D i j φ)ᴴ := by
  set Y := X i j φ with hY
  set q := Q i j φ with hq
  have qh : qᴴ = q := (Q_herm i j φ).eq
  have qhq : q * (Yᴴ * Y) * q = 1 := QHQ i j φ
  have hqq : Yᴴ * Y * (q * q) = 1 := mul_eq_one_comm.mp (by rw [Matrix.mul_assoc]; exact mul_eq_one_comm.mp qhq)
  have v1 : (Y * q)ᴴ * (Y * q) = 1 := V_unitary i j φ
  have v2 : (Y * q) * (Y * q)ᴴ = 1 := mul_eq_one_comm.mp v1
  have a : Yᴴᴴ * Yᴴ = (Y * q) * (Yᴴ * Y) * (Y * q)ᴴ := by
    rw [conjTranspose_conjTranspose, conjTranspose_mul, qh]
    calc Y * Yᴴ = Y * (q * (Yᴴ * Y) * q) * Yᴴ := by rw [qhq, Matrix.mul_one]
      _ = _ := by simp only [Matrix.mul_assoc]
  have c : cfc (fun x : ℝ => (√x)⁻¹) (Yᴴᴴ * Yᴴ) = (Y * q) * q * (Y * q)ᴴ := by
    rw [a, cfc_conj v1 v2 (isHermitian_conjTranspose_mul_self Y)]; rfl
  rw [ov, c, D, conjTranspose_smul, conjTranspose_add, conjTranspose_one, ← hY, ← hq]
  congr 2
  · simp
  · calc Yᴴ * (Y * q * q * (Y * q)ᴴ) = Yᴴ * Y * (q * q) * (Y * q)ᴴ := by simp only [Matrix.mul_assoc]
      _ = (Y * q)ᴴ := by rw [hqq, Matrix.one_mul]

/-! ## γ₅ -/

/-- γ₅: 1 on the first spin component, -1 on the second. -/
noncomputable def Γ : Matrix Idx Idx ℂ := diagonal fun x => if x.2 = 0 then 1 else -1

theorem Γ_adj : Γᴴ = Γ := by
  rw [Γ, diagonal_conjTranspose]; congr 1; ext x; simp only [Pi.star_apply]; split_ifs <;> simp

theorem Γ_sq : Γ * Γ = 1 := by
  rw [Γ, diagonal_mul_diagonal, ← diagonal_one]; congr 1; ext x; split_ifs <;> simp

theorem build_adj {h J f fb u uc m : ℂ} (hh : conj h = h) (hJ : conj J = -J) (hf : conj f = fb) (hfb : conj fb = f) (hu : conj u = uc)
    (huc : conj uc = u) (hm : conj m = m) (i j : Fin 2) (x y : Idx) :
    (if x.2 = 0 then 1 else -1) * build h J f fb u uc m i j x y * (if y.2 = 0 then 1 else -1) = conj (build h J f fb u uc m i j y x) := by
  obtain ⟨s, p⟩ := x
  obtain ⟨t, q⟩ := y
  have sc : ∀ s : Fin 8, conj (sg s : ℂ) = sg s := fun s => by unfold sg; split_ifs <;> simp
  have n1 : ∀ s : Fin 8, s ≠ s + 1 := by decide
  by_cases h0 : t = s
  · subst h0
    have c1 : conj (if marked i j t then u else 1) = if marked i j t then uc else 1 := by split_ifs; exacts [hu, map_one _]
    have c2 : conj (if marked i j t then uc else 1) = if marked i j t then u else 1 := by split_ifs; exacts [huc, map_one _]
    simp only [build, ite_eq_right (n1 t)]
    generalize (if marked i j t then u else 1) = a at c1 c2 ⊢
    generalize (if marked i j t then uc else 1) = b at c1 c2 ⊢
    fin_cases p <;> fin_cases q <;> simp [hh, hJ, hm, c1, c2, Complex.conj_ofNat] <;> ring
  · have h0' : ¬ s = t := fun e => h0 e.symm
    have d1 : ¬ ((s, p) : Idx) = (t, q) := fun e => h0' (congrArg Prod.fst e)
    have d2 : ¬ ((t, q) : Idx) = (s, p) := fun e => h0 (congrArg Prod.fst e)
    simp only [build, ite_eq_right h0, ite_eq_right h0', ite_eq_right d1, ite_eq_right d2, zero_add, map_add]
    have r1 : (if ((p : Fin 2) = 0) then (1 : ℂ) else -1) * (if t = s + 1 then -h * !![(1 : ℂ), -1; -1, 1] p q * (f * sg s) else 0) * (if q = 0 then 1 else -1)
        = conj (if t = s + 1 then -h * !![(1 : ℂ), 1; 1, 1] q p * (fb * sg s) else 0) := by
      by_cases e : t = s + 1
      · simp only [ite_eq_left e]
        fin_cases p <;> fin_cases q <;> simp [hh, hf, hfb, sc]
      · simp only [ite_eq_right e, mul_zero, zero_mul, map_zero]
    have r2 : (if ((p : Fin 2) = 0) then (1 : ℂ) else -1) * (if s = t + 1 then -h * !![(1 : ℂ), 1; 1, 1] p q * (fb * sg t) else 0) * (if q = 0 then 1 else -1)
        = conj (if s = t + 1 then -h * !![(1 : ℂ), -1; -1, 1] q p * (f * sg t) else 0) := by
      by_cases e : s = t + 1
      · simp only [ite_eq_left e]
        fin_cases p <;> fin_cases q <;> simp [hh, hf, hfb, sc]
      · simp only [ite_eq_right e, mul_zero, zero_mul, map_zero]
    rw [mul_add, add_mul, r1, r2, add_comm]

theorem Γ_X (i j : Fin 2) (φ : ℝ) : Γ * X i j φ * Γᴴ = (X i j φ)ᴴ := by
  rw [Γ_adj]
  ext x y
  have n2 : conj (0.2 : ℂ) = 0.2 := by rw [show (0.2 : ℂ) = ((0.2 : ℝ) : ℂ) by push_cast; norm_num, conj_ofReal]
  have n7 : conj (0.7 : ℂ) = 0.7 := by rw [show (0.7 : ℂ) = ((0.7 : ℝ) : ℂ) by push_cast; norm_num, conj_ofReal]
  rw [Γ, mul_diagonal, diagonal_mul, conjTranspose_apply, Complex.star_def, X]
  refine build_adj ?_ ?_ ?_ ?_ ?_ ?_ n7 i j x y
  · rw [show (1 / 2 : ℂ) = ((1 / 2 : ℝ) : ℂ) by push_cast; ring, conj_ofReal]
  · exact conj_I
  all_goals rw [← Complex.exp_conj]; congr 1; simp [n2, Complex.conj_ofNat]

/-- det D is real. -/
theorem det_real (i j : Fin 2) (φ : ℝ) : (D i j φ).det.im = 0 := by
  have g : Γᴴ * Γ = 1 := by rw [Γ_adj, Γ_sq]
  have g' : Γ * Γᴴ = 1 := by rw [Γ_adj, Γ_sq]
  have e := det_ov_conj (Y := X i j φ) g g'
  rw [Γ_X, ov_adj, det_conjTranspose, ← D_eq] at e
  exact Complex.conj_eq_iff_im.mp e

/-- **K is real.** -/
theorem K_real (i j : Fin 2) : (K i j).im = 0 := by
  have e : (fun φ => (D i j φ).det) = fun φ : ℝ => (((D i j φ).det.re : ℝ) : ℂ) := by
    funext φ; exact Complex.ext (by simp) (by simp [det_real])
  rw [K, e, circleMean, intervalIntegral.integral_ofReal, show (2 * π : ℂ)⁻¹ = (((2 * π)⁻¹ : ℝ) : ℂ) by push_cast; ring, ← ofReal_mul, ofReal_im]

/-! ## The twist the other way -/

/-- Complex conjugation, entry by entry. -/
noncomputable def cj : Matrix Idx Idx ℂ →⋆ₐ[ℝ] Matrix Idx Idx ℂ :=
  { (Complex.conjAe : ℂ →ₐ[ℝ] ℂ).mapMatrix with
    map_star' := fun M => by ext x y; simp [star_apply] }

theorem cj_apply (M : Matrix Idx Idx ℂ) (x y : Idx) : cj M x y = conj (M x y) := rfl

theorem cj_cont : Continuous cj := by
  refine continuous_matrix fun x y => ?_
  simp only [cj_apply]
  fun_prop

theorem build_conj {h J f fb u uc m : ℂ} (hh : conj h = h) (hJ : conj J = -J) (hf : conj f = fb) (hfb : conj fb = f) (hu : conj u = uc)
    (huc : conj uc = u) (hm : conj m = m) (i j : Fin 2) (x y : Idx) : conj (build h J f fb u uc m i j x y) = build h J fb f u uc m i j x y := by
  obtain ⟨s, p⟩ := x
  obtain ⟨t, q⟩ := y
  have sc : ∀ s : Fin 8, conj (sg s : ℂ) = sg s := fun s => by unfold sg; split_ifs <;> simp
  have c1 : conj (if marked i j s then u else 1) = if marked i j s then uc else 1 := by split_ifs; exacts [hu, map_one _]
  have c2 : conj (if marked i j s then uc else 1) = if marked i j s then u else 1 := by split_ifs; exacts [huc, map_one _]
  simp only [build]
  generalize (if marked i j s then u else 1) = a at c1 c2 ⊢
  generalize (if marked i j s then uc else 1) = b at c1 c2 ⊢
  rw [map_add, map_add, map_add]
  congr 1
  · congr 1
    · congr 1
      · split_ifs <;> simp [hm, Complex.conj_ofNat]
      · split_ifs
        · fin_cases p <;> fin_cases q <;> simp [hh, hJ, c1, c2] <;> ring
        · simp
    · split_ifs
      · fin_cases p <;> fin_cases q <;> simp [hh, hf, sc]
      · simp
  · split_ifs
    · fin_cases p <;> fin_cases q <;> simp [hh, hfb, sc]
    · simp

theorem X_neg (i j : Fin 2) (φ : ℝ) : X i j (-φ) = cj (X i j φ) := by
  ext x y
  have n2 : conj (0.2 : ℂ) = 0.2 := by rw [show (0.2 : ℂ) = ((0.2 : ℝ) : ℂ) by push_cast; norm_num, conj_ofReal]
  have n7 : conj (0.7 : ℂ) = 0.7 := by rw [show (0.7 : ℂ) = ((0.7 : ℝ) : ℂ) by push_cast; norm_num, conj_ofReal]
  have e1 : cexp (((-φ : ℝ) : ℂ) / 8 * I) = cexp (-(φ / 8) * I) := by congr 1; push_cast; ring
  have e2 : cexp (-(((-φ : ℝ) : ℂ) / 8) * I) = cexp (φ / 8 * I) := by congr 1; push_cast; ring
  rw [cj_apply, X, X, e1, e2]
  refine (build_conj ?_ ?_ ?_ ?_ ?_ ?_ n7 i j x y).symm
  · rw [show (1 / 2 : ℂ) = ((1 / 2 : ℝ) : ℂ) by push_cast; ring, conj_ofReal]
  · exact conj_I
  all_goals rw [← Complex.exp_conj]; congr 1; simp [n2, Complex.conj_ofNat]

/-- det D is an even function of φ. -/
theorem det_neg_angle (i j : Fin 2) (φ : ℝ) : (D i j (-φ)).det = (D i j φ).det := by
  have sa : IsSelfAdjoint (H i j φ) := H_herm i j φ
  have q : cfc (fun x : ℝ => (√x)⁻¹) (cj (H i j φ)) = cj (Q i j φ) :=
    (StarAlgHomClass.map_cfc (S := ℝ) cj _ (H i j φ) (H_cont i j φ _) cj_cont sa (sa.map cj)).symm
  have h : (X i j (-φ))ᴴ * X i j (-φ) = cj (H i j φ) := by
    rw [X_neg, H, map_mul, ← star_eq_conjTranspose, ← star_eq_conjTranspose, map_star]
  have e : D i j (-φ) = cj (D i j φ) := by
    rw [D_eq, ov, h, q, X_neg, D, ← map_mul]
    generalize X i j φ * Q i j φ = V
    ext x y
    simp only [cj_apply, Matrix.smul_apply, Matrix.add_apply, smul_eq_mul, map_mul, map_add, Matrix.one_apply]
    congr 1
    · simp [Complex.conj_ofNat]
    · split_ifs <;> simp
  have d : (cj (D i j φ)).det = conj (D i j φ).det := (RingHom.map_det (starRingEnd ℂ) (D i j φ)).symm
  rw [e, d, Complex.conj_eq_iff_im.mpr (det_real i j φ)]

/-! ## Moving the ring round -/

/-- Moves every slice a places on, with the sign c. -/
noncomputable def P (a : Fin 8) (c : Fin 8 → ℂ) : Matrix Idx Idx ℂ := fun x y => if x = (y.1 + a, y.2) then c y.1 else 0

theorem move {a : Fin 8} {c : Fin 8 → ℂ} (c1 : ∀ s, c s * c s = 1) (cr : ∀ s, conj (c s) = c s) (cs : ∀ s, sg (s + a) * c (s + 1) = c s * sg s)
    {i j i' j' : Fin 2} (hm : ∀ s, marked i' j' (s + a) ↔ marked i j s) (φ : ℝ) : (D i' j' φ).det = (D i j φ).det := by
  have cs' : ∀ s, sg (s + a) * c s = c (s + 1) * sg s := fun s => by
    linear_combination (c s * c (s + 1)) * cs s - (sg (s + a) * c s) * c1 (s + 1) + (c (s + 1) * sg s) * c1 s
  have u1 : (P a c)ᴴ * P a c = 1 := by
    ext x y
    rw [mul_apply, sum_eq_single (y.1 + a, y.2) (fun z _ hz => by rw [show P a c z y = 0 from ite_eq_right hz, mul_zero]) (by simp), conjTranspose_apply, Complex.star_def]
    simp only [P, Prod.mk.injEq, add_left_inj, ite_true, Matrix.one_apply]
    by_cases e : x = y
    · subst e; simp [cr, c1]
    · have : ¬ (y.1 = x.1 ∧ y.2 = x.2) := fun h => e (Prod.ext h.1.symm h.2.symm)
      simp [this, e]
  have u2 : P a c * (P a c)ᴴ = 1 := mul_eq_one_comm.mp u1
  have key : X i' j' φ * P a c = P a c * X i j φ := by
    ext ⟨s', p⟩ ⟨t, q⟩
    obtain ⟨s, rfl⟩ : ∃ s, s' = s + a := ⟨s' - a, by simp⟩
    rw [mul_apply, mul_apply, sum_eq_single (t + a, q) (fun z _ hz => by rw [show P a c z (t, q) = 0 from ite_eq_right hz, mul_zero]) (by simp),
      sum_eq_single (s, p) (fun z _ hz => by
        rw [show P a c (s + a, p) z = 0 from ite_eq_right fun h => hz (by
          rw [Prod.mk.injEq, add_left_inj] at h; exact Prod.ext h.1.symm h.2.symm), zero_mul]) (by simp)]
    have t1 : t + a = s + a + 1 ↔ t = s + 1 := by rw [add_right_comm, add_left_inj]
    have t2 : s + a = t + a + 1 ↔ s = t + 1 := by rw [add_right_comm, add_left_inj]
    simp only [P, ite_true, X, build, hm, Prod.mk.injEq, add_left_inj, t1, t2, add_mul, mul_add]
    congr 1
    · congr 1
      · congr 1
        · split_ifs with h
          · rw [h.1, mul_comm]
          · simp
        · split_ifs with h
          all_goals first | (rw [h, mul_comm]) | simp
      · split_ifs with h
        · rw [h]; linear_combination (-(1 / 2) * !![(1 : ℂ), -1; -1, 1] p q * cexp (φ / 8 * I)) * cs s
        · simp
    · split_ifs with h
      · rw [h]; linear_combination (-(1 / 2) * !![(1 : ℂ), 1; 1, 1] p q * cexp (-(φ / 8) * I)) * cs' t
      · simp
  have e : X i' j' φ = P a c * X i j φ * (P a c)ᴴ := by rw [← key, Matrix.mul_assoc, u2, Matrix.mul_one]
  rw [D_eq, e, det_ov_conj u1 u2, D_eq]

/-- **K is symmetric**: the pairs (0, 1) and (1, 0) differ by one step round the ring. -/
theorem K_symm : K 0 1 = K 1 0 := by
  have h : ∀ φ, (D 0 1 φ).det = (D 1 0 φ).det := fun φ => move (a := 1) (c := fun s => sg s)
    (fun s => by simp only [sg]; split_ifs <;> simp) (fun s => by simp only [sg]; split_ifs <;> simp)
    (fun s => by rw [mul_comm]; have : (sg (s + 1) : ℂ) * sg (s + 1) = 1 := by { simp only [sg]; split_ifs <;> simp }
                 have : (sg s : ℂ) * sg s = 1 := by { simp only [sg]; split_ifs <;> simp }
                 simp_all) (by decide) φ
  simp only [K, h]

/-- The two diagonal entries are equal: the pairs (0, 0) and (1, 1) differ by half the ring. -/
theorem K_diag : K 1 1 = K 0 0 := by
  have h : ∀ φ, (D 1 1 φ).det = (D 0 0 φ).det := fun φ => move (a := 4) (c := fun s => if s.val < 4 then 1 else -1)
    (fun s => by split_ifs <;> simp) (fun s => by split_ifs <;> simp)
    (fun s => by fin_cases s <;> simp [sg]) (by decide) φ
  simp only [K, h]

end Witness

#print axioms Witness.K_real
#print axioms Witness.K_symm
#print axioms Witness.K_diag
#print axioms Witness.det_neg_angle
