import Sound

/-! # From a passed check to det D -/

open Complex Matrix Finset
open scoped Matrix.Norms.L2Operator ComplexConjugate

namespace Witness

/-! ## The check's matrix against the real one -/

theorem build_close {f f' fb fb' u u' uc uc' m m' : ℂ} {ε : ℝ} (hε : 0 ≤ ε) (h1 : ‖f - f'‖ ≤ ε) (h2 : ‖fb - fb'‖ ≤ ε) (h3 : ‖u - u'‖ ≤ ε)
    (h4 : ‖uc - uc'‖ ≤ ε) (h5 : ‖m - m'‖ ≤ ε) (i j : Fin 2) (x y : Idx) :
    ‖build (1 / 2) I f fb u uc m i j x y - build (1 / 2) I f' fb' u' uc' m' i j x y‖ ≤ 3 * ε := by
  obtain ⟨s, p⟩ := x
  obtain ⟨t, q⟩ := y
  have sgn : ∀ s : Fin 8, ‖(sg s : ℂ)‖ = 1 := fun s => by unfold sg; split_ifs <;> simp
  have half : ‖(1 / 2 : ℂ)‖ = 1 / 2 := by norm_num
  have a1 : ‖(if ((s, p) : Idx) = (t, q) then 2 - m else 0) - (if ((s, p) : Idx) = (t, q) then 2 - m' else 0)‖ ≤ ε := by
    split_ifs
    · rw [show 2 - m - (2 - m') = -(m - m') by ring, norm_neg]; exact h5
    · simpa using hε
  have link : ∀ a a' b b' c d : ℂ, ‖a - a'‖ ≤ ε → ‖b - b'‖ ≤ ε → ‖c‖ = 1 / 2 → ‖d‖ = 1 / 2 → ‖(c * a + d * b) - (c * a' + d * b')‖ ≤ ε := by
    intro a a' b b' c d ha hb hc hd
    rw [show c * a + d * b - (c * a' + d * b') = c * (a - a') + d * (b - b') by ring]
    refine (norm_add_le _ _).trans ?_
    rw [norm_mul, norm_mul, hc, hd]; linarith
  have hU : ‖(if marked i j s then u else 1) - (if marked i j s then u' else 1)‖ ≤ ε := by split_ifs; exacts [h3, by simpa using hε]
  have hUc : ‖(if marked i j s then uc else 1) - (if marked i j s then uc' else 1)‖ ≤ ε := by split_ifs; exacts [h4, by simpa using hε]
  have a2 : ‖(if t = s then !![-(1 / 2) * (if marked i j s then u else 1) - 1 / 2 * (if marked i j s then uc else 1),
          -(1 / 2) * I * (if marked i j s then u else 1) + 1 / 2 * I * (if marked i j s then uc else 1);
          1 / 2 * I * (if marked i j s then u else 1) - 1 / 2 * I * (if marked i j s then uc else 1),
          -(1 / 2) * (if marked i j s then u else 1) - 1 / 2 * (if marked i j s then uc else 1)] p q else 0)
      - (if t = s then !![-(1 / 2) * (if marked i j s then u' else 1) - 1 / 2 * (if marked i j s then uc' else 1),
          -(1 / 2) * I * (if marked i j s then u' else 1) + 1 / 2 * I * (if marked i j s then uc' else 1);
          1 / 2 * I * (if marked i j s then u' else 1) - 1 / 2 * I * (if marked i j s then uc' else 1),
          -(1 / 2) * (if marked i j s then u' else 1) - 1 / 2 * (if marked i j s then uc' else 1)] p q else 0)‖ ≤ ε := by
    generalize (if marked i j s then u else 1) = U at hU ⊢
    generalize (if marked i j s then u' else 1) = U' at hU ⊢
    generalize (if marked i j s then uc else 1) = V at hUc ⊢
    generalize (if marked i j s then uc' else 1) = V' at hUc ⊢
    split_ifs
    · fin_cases p <;> fin_cases q
      · have := link U U' V V' (-(1 / 2)) (-(1 / 2)) hU hUc (by norm_num) (by norm_num)
        simpa [sub_eq_add_neg] using this
      · have := link U U' V V' (-(1 / 2) * I) (1 / 2 * I) hU hUc (by norm_num) (by norm_num)
        simpa using this
      · have := link U U' V V' (1 / 2 * I) (-(1 / 2 * I)) hU hUc (by norm_num) (by norm_num)
        simpa [sub_eq_add_neg] using this
      · have := link U U' V V' (-(1 / 2)) (-(1 / 2)) hU hUc (by norm_num) (by norm_num)
        simpa [sub_eq_add_neg] using this
    · simpa using hε
  have one : ∀ a a' c d : ℂ, ‖a - a'‖ ≤ ε → ‖c‖ = 1 / 2 → ‖d‖ = 1 → ‖c * (a * d) - c * (a' * d)‖ ≤ ε / 2 := by
    intro a a' c d ha hc hd
    rw [show c * (a * d) - c * (a' * d) = c * ((a - a') * d) by ring, norm_mul, norm_mul, hc, hd]; linarith
  have a3 : ‖(if t = s + 1 then -(1 / 2) * !![(1 : ℂ), -1; -1, 1] p q * (f * sg s) else 0)
      - (if t = s + 1 then -(1 / 2) * !![(1 : ℂ), -1; -1, 1] p q * (f' * sg s) else 0)‖ ≤ ε / 2 := by
    split_ifs
    · refine one _ _ _ _ h1 ?_ (sgn s)
      fin_cases p <;> fin_cases q <;> norm_num
    · rw [sub_self, norm_zero]; linarith
  have a4 : ‖(if s = t + 1 then -(1 / 2) * !![(1 : ℂ), 1; 1, 1] p q * (fb * sg t) else 0)
      - (if s = t + 1 then -(1 / 2) * !![(1 : ℂ), 1; 1, 1] p q * (fb' * sg t) else 0)‖ ≤ ε / 2 := by
    split_ifs
    · refine one _ _ _ _ h2 ?_ (sgn t)
      fin_cases p <;> fin_cases q <;> norm_num
    · rw [sub_self, norm_zero]; linarith
  simp only [build]
  rw [add_sub_add_comm, add_sub_add_comm, add_sub_add_comm]
  have n1 := norm_add_le ((if ((s, p) : Idx) = (t, q) then 2 - m else 0) - (if ((s, p) : Idx) = (t, q) then 2 - m' else 0)) _ |>.trans (add_le_add a1 a2)
  have n2 := (norm_add_le _ _).trans (add_le_add n1 a3)
  have n3 := (norm_add_le _ _).trans (add_le_add n2 a4)
  exact n3.trans (by linarith)

seal d₀ d₁ e₁ in
/-- X of the paper and X' of the whole numbers differ by at most 48e-16. -/
theorem X_close (i j : Fin 2) (φ : ℝ) (z : GI) (hz : ‖cexp (φ / 8 * I) - z.c / 2 ^ 69‖ ≤ 1 / 10 ^ 16) :
    ‖X i j φ - X' i j z‖ ≤ 48 / 10 ^ 16 := by
  have l := spaceLink
  have cj : ∀ x y : ℂ, ‖conj x - conj y‖ = ‖x - y‖ := fun x y => by rw [← map_sub, Complex.norm_conj]
  have h := norm_le_entry (M := X i j φ - X' i j z) (r := 3 * (1 / 10 ^ 16)) (by positivity) fun x y => by
    refine build_close (by positivity) hz ?_ ?_ ?_ ?_ i j x y
    · rw [← cj] at hz
      rwa [← Complex.exp_conj, map_mul, map_div₀, conj_I, conj_ofReal, Complex.conj_ofNat, map_div₀, map_pow, Complex.conj_ofNat,
        show (φ : ℂ) / 8 * -I = -(φ / 8) * I by ring] at hz
    · push_cast at l; exact l
    · rw [← cj] at l
      rw [← Complex.exp_conj] at l
      simp only [map_mul, map_add, conj_I, conj_ofReal] at l
      have e : conj (0.2 : ℂ) = 0.2 := by
        have : (0.2 : ℂ) = ((0.2 : ℝ) : ℂ) := by push_cast; norm_num
        rw [this, conj_ofReal]
      rw [e, show (0.2 : ℂ) * -I = -0.2 * I by ring] at l
      push_cast at l
      rw [sub_eq_add_neg _ ((e₁ : ℂ) / 2 ^ 70 * I), ← mul_neg]; exact l
    · have m := mass
      rw [← Real.norm_eq_abs, ← Complex.norm_real] at m
      have e : (0.7 : ℂ) - (1 - (d₀ : ℂ) / 2 ^ 70) = -(((0.3 : ℝ) - (d₀ : ℝ) / 2 ^ 70 : ℝ) : ℂ) := by push_cast; ring
      rw [e, norm_neg]; exact m
  refine h.trans ?_
  simp only [Idx, Fintype.card_prod, Fintype.card_fin]
  norm_num

/-! ## The five parts of the check -/

theorem c_two (k : ℕ) : (⟨.ofNat (Nat.pow 2 k), .ofNat 0⟩ : GI).c = 2 ^ k := by
  change (((2 ^ k : ℕ) : ℤ) : ℂ) + ((0 : ℤ) : ℂ) * I = _
  push_cast; ring

theorem int_two (k : ℕ) : ((Int.ofNat (Nat.pow 2 k) : ℤ) : ℂ) = 2 ^ k := by
  change (((2 ^ k : ℕ) : ℤ) : ℂ) = _
  push_cast; rfl

theorem cast_two (k : ℕ) : ((Nat.pow 2 k : ℕ) : ℝ) = 2 ^ k := by
  change ((2 ^ k : ℕ) : ℝ) = _
  push_cast; rfl

variable {c : Cert}

/-- Q of the check, as a matrix. -/
noncomputable def Q' (c : Cert) : Matrix Idx Idx ℂ := (1 / 2 ^ 60 : ℂ) • mat c.Q

theorem herm_of (h : herm c.Q = true) : (Q' c).IsHermitian := by
  have key : (mat c.Q)ᴴ = mat c.Q := by
    ext x y
    have n := near_le (all16_le (all16_le h (idx_lt y)) (idx_lt x))
    rw [c_sub, c_conj, Nat.cast_zero] at n
    have e := sub_eq_zero.mp (norm_le_zero_iff.mp n)
    change star (at' c.Q (idx y) (idx x)).c = (at' c.Q (idx x) (idx y)).c
    rw [e, Complex.star_def, Complex.conj_conj]
  rw [IsHermitian, Q', conjTranspose_smul, key]
  congr 1
  simp

theorem row_sum {M : List (List GI)} (hM : Full M) (x y : Idx) : (dotc (nth M (idx x) []) (nth M (idx y) []) GI.zero).c = (mat M * (mat M)ᴴ) x y := by
  rw [dotc_eq _ _ _ 16 (hM _ (idx_lt x)).le, c_zero, zero_add, mul_apply]
  exact (sum_idx fun k => (at' M (idx x) k).c * conj (at' M (idx y) k).c).symm

theorem mid_of (h : mid c.Q = true) : ‖((1.1 : ℝ) : ℂ) • (1 : Matrix Idx Idx ℂ) - Q' c‖ ≤ 1.1 := by
  refine norm_le_frob (by norm_num) ?_
  have e : ∀ x y : Idx, ‖(((1.1 : ℝ) : ℂ) • (1 : Matrix Idx Idx ℂ) - Q' c) x y‖ ^ 2
      = ‖mat c.Q x y‖ ^ 2 / 2 ^ 120 + if x = y then 1.21 - 2.2 * (mat c.Q x y).re / 2 ^ 60 else 0 := by
    intro x y
    rw [Matrix.sub_apply, Matrix.smul_apply, Q', Matrix.smul_apply, Matrix.one_apply, Complex.sq_norm, Complex.sq_norm, normSq_apply, normSq_apply]
    have r : ((1 / 2 ^ 60 : ℂ) • mat c.Q x y).re = (mat c.Q x y).re / 2 ^ 60 := by
      rw [smul_eq_mul, show (1 / 2 ^ 60 : ℂ) = ((1 / 2 ^ 60 : ℝ) : ℂ) by push_cast; ring, re_ofReal_mul]; ring
    have i : ((1 / 2 ^ 60 : ℂ) • mat c.Q x y).im = (mat c.Q x y).im / 2 ^ 60 := by
      rw [smul_eq_mul, show (1 / 2 ^ 60 : ℂ) = ((1 / 2 ^ 60 : ℝ) : ℂ) by push_cast; ring, im_ofReal_mul]; ring
    rw [sub_re, sub_im, r, i]
    split_ifs
    · simp only [smul_eq_mul, mul_one, ofReal_re, ofReal_im]; ring
    · simp only [smul_zero, zero_re, zero_im]; ring
  simp only [e, sum_add_distrib, sum_ite_eq, mem_univ, ite_true]
  have g : ∀ x : Idx, ∑ y, ‖mat c.Q x y‖ ^ 2 = ((dotc (nth c.Q (idx x) []) (nth c.Q (idx x) []) GI.zero).re : ℝ) := by
    intro x
    rw [← c_re, row_sum (full_Q c), mul_apply, Complex.re_sum]
    refine sum_congr rfl fun y _ => ?_
    rw [conjTranspose_apply, Complex.star_def, Complex.mul_conj, ofReal_re, Complex.sq_norm]
  have k := of_decide_eq_true h
  have p : ∀ a b : ℤ, Int.add a b = a + b := fun _ _ => rfl
  have m : ∀ a b : ℤ, Int.mul a b = a * b := fun _ _ => rfl
  have o : ∀ a : ℕ, Int.ofNat a = (a : ℤ) := fun _ => rfl
  have q1 : Nat.mul 363 (Nat.pow 2 120) = 363 * 2 ^ 120 := rfl
  have q2 : Nat.mul 44 (Nat.pow 2 60) = 44 * 2 ^ 60 := rfl
  rw [p, m, m, sum16_eq, sum16_eq, o, o, o, q1, q2] at k
  have k' : (20 : ℝ) * ∑ a ∈ range 16, ((dotc (nth c.Q a []) (nth c.Q a []) GI.zero).re : ℝ) + 363 * 2 ^ 120
      ≤ 44 * 2 ^ 60 * ∑ a ∈ range 16, ((at' c.Q a a).re : ℝ) := by
    have := (Int.cast_le (R := ℝ)).mpr k
    push_cast at this
    refine le_trans (le_of_eq ?_) (this.trans (le_of_eq ?_)) <;> norm_num
  have sr : ∀ F : ℕ → ℝ, ∑ y : Idx, F (idx y) = ∑ k ∈ range 16, F k := by
    intro F
    have := sum_idx fun k => (F k : ℂ)
    exact_mod_cast this
  simp only [← sum_div, g]
  rw [sr fun a => ((dotc (nth c.Q a []) (nth c.Q a []) GI.zero).re : ℝ)]
  have d : ∀ x : Idx, (mat c.Q x x).re = ((at' c.Q (idx x) (idx x)).re : ℝ) := fun x => c_re _
  simp only [d, sum_sub_distrib, sum_const, card_univ, ← sum_div, ← mul_sum]
  rw [sr fun a => ((at' c.Q a a).re : ℝ)]
  simp only [Idx, Fintype.card_prod, Fintype.card_fin, nsmul_eq_mul]
  set S := ∑ a ∈ range 16, ((dotc (nth c.Q a []) (nth c.Q a []) GI.zero).re : ℝ)
  set T := ∑ a ∈ range 16, ((at' c.Q a a).re : ℝ)
  have : S / 2 ^ 120 ≤ 2.2 * T / 2 ^ 60 - 18.15 := by
    rw [div_le_iff₀ (by positivity)]
    have : (2.2 * T / 2 ^ 60 - 18.15) * 2 ^ 120 = (44 * 2 ^ 60 * T - 363 * 2 ^ 120) / 20 := by ring
    rw [this]; linarith
  norm_num at this ⊢
  linarith

set_option exponentiation.threshold 300 in
theorem gram_of {V : List (List GI)} (hV : Full V) (h : gram V = true) :
    ‖((1 / 2 ^ 130 : ℂ) • mat V) * ((1 / 2 ^ 130 : ℂ) • mat V)ᴴ - 1‖ ≤ 16 / 2 ^ 54 := by
  have s : star (1 / 2 ^ 130 : ℂ) = 1 / 2 ^ 130 := by simp
  have key : ∀ x y : Idx, idx y ≤ idx x → ‖(((1 / 2 ^ 130 : ℂ) • mat V) * ((1 / 2 ^ 130 : ℂ) • mat V)ᴴ - 1) x y‖ ≤ 1 / 2 ^ 54 := by
    intro x y hxy
    have n := all16_le (all16_le h (idx_lt x)) (idx_lt y)
    rw [show Nat.ble (idx y) (idx x) = true from Nat.ble_eq_true_of_le hxy, Bool.cond_true] at n
    have n := near_le n
    rw [c_sub, row_sum hV, c_ite, c_zero] at n
    have o : (if Nat.beq (idx x) (idx y) = true then (⟨.ofNat (Nat.pow 2 260), .ofNat 0⟩ : GI).c else 0)
        = 2 ^ 260 * (1 : Matrix Idx Idx ℂ) x y := by
      rw [Matrix.one_apply]
      by_cases e : x = y
      · rw [ite_eq_left e, ite_eq_left (by rw [e]; exact Nat.beq_refl _), c_two, mul_one]
      · rw [ite_eq_right e, ite_eq_right fun b => e (idx_inj.mp (Nat.eq_of_beq_eq_true b)), mul_zero]
    rw [o] at n
    have : (((1 / 2 ^ 130 : ℂ) • mat V) * ((1 / 2 ^ 130 : ℂ) • mat V)ᴴ - 1) x y
        = ((mat V * (mat V)ᴴ) x y - 2 ^ 260 * (1 : Matrix Idx Idx ℂ) x y) / 2 ^ 260 := by
      rw [conjTranspose_smul, s, smul_mul_smul_comm, Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul]; ring
    rw [this, norm_div, show ‖(2 ^ 260 : ℂ)‖ = 2 ^ 260 by norm_num, div_le_iff₀ (by positivity)]
    rw [cast_two] at n; exact n.trans (by norm_num)
  refine (norm_le_entry (r := 1 / 2 ^ 54) (by positivity) fun x y => ?_).trans (le_of_eq ?_)
  · rcases le_total (idx y) (idx x) with l | l
    · exact key x y l
    · have H : (((1 / 2 ^ 130 : ℂ) • mat V) * ((1 / 2 ^ 130 : ℂ) • mat V)ᴴ - 1).IsHermitian := (isHermitian_mul_conjTranspose_self _).sub isHermitian_one
      rw [← H.apply x y, norm_star]
      exact key y x l
  · simp only [Idx, Fintype.card_prod, Fintype.card_fin]; norm_num

/-- L U of the check, as a matrix. -/
noncomputable def LU (c : Cert) : Matrix Idx Idx ℂ := (1 / 2 ^ 131 : ℂ) • (mat c.L * (mat c.U)ᵀ)

theorem len_L {k : ℕ} (hk : k < 16) : (nth c.L k []).length = k + 1 := by rw [Cert.L, nth_tab _ _ hk, unpack_length]

theorem len_U {k : ℕ} (hk : k < 16) : (nth c.U k []).length = k + 1 := by rw [Cert.U, nth_tab _ _ hk, unpack_length]

theorem lu_of {V : List (List GI)} (h : lu V c.L c.U = true) : ‖(1 / 2 : ℂ) • (1 + (1 / 2 ^ 130 : ℂ) • mat V) - LU c‖ ≤ 16 / 2 ^ 54 := by
  refine (norm_le_entry (r := 1 / 2 ^ 54) (by positivity) fun x y => ?_).trans (le_of_eq ?_)
  · have n := near_le (all16_le (all16_le h (idx_lt x)) (idx_lt y))
    rw [c_sub, c_add, c_ite, c_zero, dot_eq _ _ _ 16 (by rw [len_L (idx_lt x)]; have := idx_lt x; omega), c_zero, zero_add] at n
    have o : (if Nat.beq (idx x) (idx y) = true then (⟨.ofNat (Nat.pow 2 130), .ofNat 0⟩ : GI).c else 0)
        = 2 ^ 130 * (1 : Matrix Idx Idx ℂ) x y := by
      rw [Matrix.one_apply]
      by_cases e : x = y
      · rw [ite_eq_left e, ite_eq_left (by rw [e]; exact Nat.beq_refl _), c_two, mul_one]
      · rw [ite_eq_right e, ite_eq_right fun b => e (idx_inj.mp (Nat.eq_of_beq_eq_true b)), mul_zero]
    have p : ∑ k ∈ range 16, (nth (nth c.L (idx x) []) k GI.zero).c * (nth (nth c.U (idx y) []) k GI.zero).c = (mat c.L * (mat c.U)ᵀ) x y := by
      rw [mul_apply]
      exact (sum_idx fun k => (at' c.L (idx x) k).c * (at' c.U (idx y) k).c).symm
    rw [o, p] at n
    have : ((1 / 2 : ℂ) • (1 + (1 / 2 ^ 130 : ℂ) • mat V) - LU c) x y
        = -(((mat c.L * (mat c.U)ᵀ) x y - (mat V x y + 2 ^ 130 * (1 : Matrix Idx Idx ℂ) x y)) / 2 ^ 131) := by
      rw [LU, Matrix.sub_apply, Matrix.smul_apply, Matrix.add_apply, Matrix.smul_apply, Matrix.smul_apply, smul_eq_mul, smul_eq_mul, smul_eq_mul]; ring
    rw [this, norm_neg, norm_div, show ‖(2 ^ 131 : ℂ)‖ = 2 ^ 131 by norm_num, div_le_iff₀ (by positivity)]
    rw [cast_two] at n; exact n.trans (by norm_num)
  · simp only [Idx, Fintype.card_prod, Fintype.card_fin]; norm_num

/-- The determinant of a matrix of lists whose row k stops at k is the product of its diagonal. -/
theorem det_tri {M : List (List GI)} (h : ∀ k < 16, (nth M k []).length = k + 1) : (mat M).det = ∏ k ∈ range 16, (at' M k k).c := by
  let e : Fin 16 ≃ Idx := (finProdFinEquiv (m := 8) (n := 2)).symm
  have ie : ∀ a : Fin 16, idx (e a) = a.val := by decide
  rw [← det_submatrix_equiv_self e, det_of_isLowerTriangular, prod_range fun k => (at' M k k).c]
  · refine prod_congr rfl fun a _ => ?_
    rw [submatrix_apply, mat, ie]
  · intro a b hab
    have hab : a < b := hab
    rw [submatrix_apply, mat, ie, ie, at', nth_ge _ _ _ (by rw [h _ a.isLt]; exact hab), c_zero]

theorem diag_of {t : GI} (h : diag c.L c.U t = true) : ‖(LU c).det - t.c / 2 ^ 60‖ ≤ 1 / 2 ^ 58 := by
  have n := near_le h
  rw [c_sub, c_mul, c_smul, prod16_eq, prod16_eq, ← det_tri fun k hk => len_L hk, ← det_tri fun k hk => len_U hk] at n
  have e : (LU c).det - t.c / 2 ^ 60 = ((mat c.L).det * (mat c.U).det - ((2 : ℂ) ^ 2036) * t.c) / 2 ^ 2096 := by
    rw [LU, det_smul, det_mul, det_transpose]
    simp only [Idx, Fintype.card_prod, Fintype.card_fin, Nat.reduceMul]
    have a : (1 / 2 ^ 131 : ℂ) ^ 16 = 1 / 2 ^ 2096 := by rw [div_pow, one_pow, ← pow_mul]
    have b : (2 : ℂ) ^ 2096 = 2 ^ 2036 * 2 ^ 60 := by rw [← pow_add]
    rw [a, sub_div, b]
    have : (2 : ℂ) ^ 2036 ≠ 0 := pow_ne_zero _ two_ne_zero
    field_simp
  rw [e, norm_div, norm_pow, Complex.norm_ofNat, div_le_iff₀ (by positivity)]
  rw [int_two, cast_two] at n
  refine n.trans (le_of_eq ?_)
  rw [show 2096 = 58 + 2038 from rfl, pow_add, ← mul_assoc, one_div, inv_mul_cancel₀ (by positivity), one_mul]

/-- **A passed check gives det D at that angle**, within 1.3e-12. -/
theorem sound (i j : Fin 2) (φ : ℝ) (z : GI) (hz : ‖cexp (φ / 8 * I) - z.c / 2 ^ 69‖ ≤ 1 / 10 ^ 16) (c : Cert)
    (h : check i.val j.val z c = true) : ‖(D i j φ).det - c.t.c / 2 ^ 60‖ ≤ 13 / 10 ^ 13 := by
  simp only [check, Bool.and_eq_true] at h
  obtain ⟨h1, h2, h3, h4, h5⟩ := h
  set V := applyX (mark i.val j.val) z c.Q
  have hV : Full V := full_applyX _ _ (full_Q c)
  have m := mid_of h2
  have e : X' i j z * Q' c = (1 / 2 ^ 130 : ℂ) • mat V := by
    rw [Q', Matrix.mul_smul, applyX_eq i j z (full_Q c), smul_smul]; congr 1; norm_num
  have q : ‖Q' c‖ ≤ 2.2 := by
    have a := norm_sub_le (((1.1 : ℝ) : ℂ) • (1 : Matrix Idx Idx ℂ)) (((1.1 : ℝ) : ℂ) • (1 : Matrix Idx Idx ℂ) - Q' c)
    rw [sub_sub_cancel, norm_smul, Complex.norm_real, Real.norm_eq_abs, abs_of_pos (by norm_num)] at a
    nlinarith [one_norm_le (n := Idx)]
  have η : ‖X i j φ * Q' c - (1 / 2 ^ 130 : ℂ) • mat V‖ ≤ 1056 / 10 ^ 17 := by
    rw [← e, ← Matrix.sub_mul]
    refine (norm_mul_le _ _).trans ((mul_le_mul (X_close i j φ z hz) q (norm_nonneg _) (by positivity)).trans (by norm_num))
  have g := guess i j φ (herm_of h1) m η (gram_of hV h3) (by norm_num) (by norm_num)
  have d := guess_det i j φ g (lu_of h4) (by norm_num)
  have t := norm_add_le ((D i j φ).det - (LU c).det) ((LU c).det - c.t.c / 2 ^ 60)
  rw [sub_add_sub_cancel] at t
  refine t.trans ((add_le_add d (diag_of h5)).trans (by norm_num))

end Witness

#print axioms Witness.sound
