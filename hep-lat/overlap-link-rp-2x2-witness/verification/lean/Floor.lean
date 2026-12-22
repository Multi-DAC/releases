import Mathlib

/-!
# A floor and a ceiling for the singular values of the overlap witness, at every angle

`X i j φ` is the 16 x 16 matrix that `certify_2x2_iv.py` (release overlap-link-rp-2x2-witness) calls `X_iv(i, j, phi)`.
The release certifies X†X ≥ 0.4679 with interval arithmetic at 512 angles for each pair and a Lipschitz step between them.
`floor` proves X†X ≥ 0.468 for all four pairs and every real φ, `ceiling` proves X†X ≤ 1.75, each from one small inequality per time
slice (`low`, `high`).
-/

open Complex Matrix Finset
open scoped ComplexConjugate

namespace Witness

/-- A time slice (`s = t + 3` for the script's `t = -3, …, 4`) and a spin component. -/
abbrev Idx := Fin 8 × Fin 2

/-- The two slices whose space link is e^{0.2 i}: the script's `t = tA` and `t = tB`. -/
def marked (i j : Fin 2) (s : Fin 8) : Prop := s.val + i.val = 2 ∨ s.val = 5 + j.val

instance (i j : Fin 2) (s : Fin 8) : Decidable (marked i j s) := by unfold marked; infer_instance

/-- The antiperiodic sign: -1 on the link from the last slice to the first. -/
def sg {R : Type*} [CommRing R] (s : Fin 8) : R := if s = 7 then -1 else 1

/-- The script's matrix, over any commutative ring: `h` is 1/2, `J` the imaginary unit, `f` and `fb` the twists of a forward and a
backward time link, `u` and `uc` the marked space link and its conjugate, `m` the mass. -/
def build {R : Type*} [CommRing R] (h J f fb u uc m : R) (i j : Fin 2) : Matrix Idx Idx R := fun x y =>
  let U : R := if marked i j x.1 then u else 1
  let Uc : R := if marked i j x.1 then uc else 1
  (if x = y then 2 - m else 0)
    + (if y.1 = x.1 then !![-h * U - h * Uc, -h * J * U + h * J * Uc; h * J * U - h * J * Uc, -h * U - h * Uc] x.2 y.2 else 0)
    + (if y.1 = x.1 + 1 then -h * !![1, -1; -1, 1] x.2 y.2 * (f * sg x.1) else 0)
    + (if x.1 = y.1 + 1 then -h * !![1, 1; 1, 1] x.2 y.2 * (fb * sg y.1) else 0)

/-- X = D_w - m for the pair (i, j), with the twist e^{iφ/8} on every time link. -/
noncomputable def X (i j : Fin 2) (φ : ℝ) : Matrix Idx Idx ℂ :=
  build (1 / 2) I (cexp (φ / 8 * I)) (cexp (-(φ / 8) * I)) (cexp (0.2 * I)) (cexp (-0.2 * I)) 0.7 i j

/-! ## The certificate -/

/-- The floor's certificate: one quadratic form p|x|² + 2q Re(x̄y) + r|y|² for each time link, in thousandths. -/
def low : Fin 2 → Fin 2 → Fin 8 → ℤ × ℤ × ℤ
  | 0, 0 => ![(-670, -47, 696), (-658, -41, 710), (-696, -47, 670), (-683, -49, 683), (-670, -47, 696), (-710, -41, 658), (-696, -47, 670), (-683, -49, 683)]
  | 0, 1 => ![(-676, -48, 689), (-664, -44, 703), (-703, -44, 664), (-689, -48, 676), (-676, -48, 689), (-664, -44, 703), (-703, -44, 664), (-689, -48, 676)]
  | 1, 0 => ![(-664, -44, 703), (-703, -44, 664), (-689, -48, 676), (-676, -48, 689), (-664, -44, 703), (-703, -44, 664), (-689, -48, 676), (-676, -48, 689)]
  | 1, 1 => ![(-670, -47, 696), (-710, -41, 658), (-696, -47, 670), (-683, -49, 683), (-670, -47, 696), (-658, -41, 710), (-696, -47, 670), (-683, -49, 683)]

/-- The ceiling's certificate, of the same kind. -/
def high : Fin 2 → Fin 2 → Fin 8 → ℤ × ℤ × ℤ
  | 0, 0 => ![(-1364, -48, 1283), (-1401, -33, 1250), (-1283, -48, 1364), (-1323, -55, 1323), (-1364, -48, 1283), (-1250, -33, 1401), (-1283, -48, 1364), (-1323, -55, 1323)]
  | 0, 1 => ![(-1344, -52, 1303), (-1383, -40, 1266), (-1266, -40, 1383), (-1303, -52, 1344), (-1344, -52, 1303), (-1383, -40, 1266), (-1266, -40, 1383), (-1303, -52, 1344)]
  | 1, 0 => ![(-1383, -40, 1266), (-1266, -40, 1383), (-1303, -52, 1344), (-1344, -52, 1303), (-1383, -40, 1266), (-1266, -40, 1383), (-1303, -52, 1344), (-1344, -52, 1303)]
  | 1, 1 => ![(-1364, -48, 1283), (-1250, -33, 1401), (-1283, -48, 1364), (-1323, -55, 1323), (-1364, -48, 1283), (-1401, -33, 1250), (-1283, -48, 1364), (-1323, -55, 1323)]

/-- The test for one slice, on rational numbers: `c` and `e` stand for the cosine and the sine of its space link, `L` for the bound, and
`σ` is 1 for a floor, -1 for a ceiling. -/
def ok (σ L c e : ℚ) (T₀ T₁ : ℤ × ℤ × ℤ) : Prop :=
  let d : ℚ := σ * (13 / 10 - c)
  let k : ℚ := 269 / 100 - 26 / 10 * c - L
  let A : ℚ := σ * (1 + T₀.1 / 1000) - 1 / 100000
  let D : ℚ := σ * (1 - T₁.2.2 / 1000) - 1 / 100000
  let B : ℚ := σ * (k - T₁.1 / 1000) - 1 / 100000
  let C : ℚ := σ * (k + T₀.2.2 / 1000) - 1 / 100000
  let f : ℚ := σ * (e + T₀.2.1 / 1000)
  let g : ℚ := σ * (e + T₁.2.1 / 1000)
  let P : ℚ := A * D * B - D * d ^ 2 - A * g ^ 2
  0 < A ∧ 0 < D ∧ 0 < P ∧ 0 ≤ (A * D * C - D * f ^ 2 - A * d ^ 2) * P - (D * d * f - A * g * d) ^ 2

instance (σ L c e : ℚ) (T₀ T₁ : ℤ × ℤ × ℤ) : Decidable (ok σ L c e T₀ T₁) := by unfold ok; infer_instance

/-- Rational cosine and sine: of 0.2 to six places on the marked slices, of 0 elsewhere. -/
def c₀ (i j : Fin 2) (s : Fin 8) : ℚ := if marked i j s then 980067 / 1000000 else 1
def s₀ (i j : Fin 2) (s : Fin 8) : ℚ := if marked i j s then 198669 / 1000000 else 0

theorem low_ok : ∀ (i j : Fin 2) (s : Fin 8), ok 1 (468 / 1000) (c₀ i j s) (s₀ i j s) (low i j (s - 1)) (low i j s) := by
  decide +kernel

theorem high_ok : ∀ (i j : Fin 2) (s : Fin 8), ok (-1) (175 / 100) (c₀ i j s) (s₀ i j s) (high i j (s - 1)) (high i j s) := by
  decide +kernel

/-! ## What passing the test proves -/

theorem form_nonneg {A B C D d f g : ℝ} (hA : 0 < A) (hD : 0 < D)
    (hP : 0 < A * D * B - D * d ^ 2 - A * g ^ 2)
    (hR : 0 ≤ (A * D * C - D * f ^ 2 - A * d ^ 2) * (A * D * B - D * d ^ 2 - A * g ^ 2) - (D * d * f - A * g * d) ^ 2)
    (a b b' c : ℝ) :
    0 ≤ A * a ^ 2 + B * b ^ 2 + C * b' ^ 2 + D * c ^ 2 - 2 * d * a * b + 2 * f * a * b' - 2 * g * b * c - 2 * d * b' * c := by
  set P := A * D * B - D * d ^ 2 - A * g ^ 2 with hPdef
  have key : A * D * P * (A * a ^ 2 + B * b ^ 2 + C * b' ^ 2 + D * c ^ 2 - 2 * d * a * b + 2 * f * a * b' - 2 * g * b * c
      - 2 * d * b' * c) = D * P * (A * a - d * b + f * b') ^ 2 + A * P * (D * c - g * b - d * b') ^ 2
      + (P * b + (D * d * f - A * g * d) * b') ^ 2
      + ((A * D * C - D * f ^ 2 - A * d ^ 2) * P - (D * d * f - A * g * d) ^ 2) * b' ^ 2 := by
    rw [hPdef]; ring
  have h : 0 ≤ A * D * P * (A * a ^ 2 + B * b ^ 2 + C * b' ^ 2 + D * c ^ 2 - 2 * d * a * b + 2 * f * a * b' - 2 * g * b * c
      - 2 * d * b' * c) := by rw [key]; positivity
  exact nonneg_of_mul_nonneg_right h (by positivity)

theorem cross {x ε : ℝ} (h : |x| ≤ ε) (a b : ℝ) : -(ε * (a ^ 2 + b ^ 2)) ≤ 2 * x * a * b := by
  obtain ⟨h1, h2⟩ := abs_le.mp h
  nlinarith [mul_nonneg (by linarith : 0 ≤ ε + x) (sq_nonneg (a + b)), mul_nonneg (by linarith : 0 ≤ ε - x) (sq_nonneg (a - b))]

/-- The inequality of one slice, for real numbers: `C`, `S` are the cosine and sine of its space link. -/
theorem slice_real {C S : ℝ} {σ L c s : ℚ} (hσ : σ = 1 ∨ σ = -1) (hCS : C ^ 2 + S ^ 2 = 1) (hC : |C - c| ≤ 2 / 1000000)
    (hS : |S - s| ≤ 2 / 1000000) {T₀ T₁ : ℤ × ℤ × ℤ} (h : ok σ L c s T₀ T₁) (a b b' c' : ℝ) :
    0 ≤ σ * (((13 / 10 - C) * b - S * b' - a) ^ 2 + ((13 / 10 - C) * b' + S * b - c') ^ 2
      - L * (b ^ 2 + b' ^ 2)
      - (T₁.1 / 1000 * b ^ 2 + 2 * (T₁.2.1 / 1000) * (b * c') + T₁.2.2 / 1000 * c' ^ 2)
      + (T₀.1 / 1000 * a ^ 2 + 2 * (T₀.2.1 / 1000) * (a * b') + T₀.2.2 / 1000 * b' ^ 2)) := by
  obtain ⟨hA, hD, hP, hR⟩ := h
  have hA' := (Rat.cast_pos (K := ℝ)).mpr hA
  have hD' := (Rat.cast_pos (K := ℝ)).mpr hD
  have hP' := (Rat.cast_pos (K := ℝ)).mpr hP
  have hR' := (Rat.cast_nonneg (K := ℝ)).mpr hR
  push_cast at hA' hD' hP' hR'
  have F := form_nonneg hA' hD' hP' hR' a b b' c'
  have hk : ((13 / 10 - C) * b - S * b' - a) ^ 2 + ((13 / 10 - C) * b' + S * b - c') ^ 2
      = (269 / 100 - 26 / 10 * C) * (b ^ 2 + b' ^ 2) + a ^ 2 + c' ^ 2 - 2 * (13 / 10 - C) * a * b + 2 * S * a * b'
        - 2 * S * b * c' - 2 * (13 / 10 - C) * b' * c' := by linear_combination (b ^ 2 + b' ^ 2) * hCS
  have hC' : |-(C - c)| ≤ 2 / 1000000 := by rwa [abs_neg]
  have hS' : |-(S - s)| ≤ 2 / 1000000 := by rwa [abs_neg]
  obtain ⟨h1, h2⟩ := abs_le.mp hC
  have e5 : 0 ≤ (2 / 1000000 - (C - c)) * (b ^ 2 + b' ^ 2) := mul_nonneg (by linarith) (by positivity)
  have e6 : 0 ≤ (2 / 1000000 + (C - c)) * (b ^ 2 + b' ^ 2) := mul_nonneg (by linarith) (by positivity)
  clear hA hD hP hR hA' hD' hP' hR'
  rw [hk]
  rcases hσ with rfl | rfl <;> push_cast at F ⊢
  · linarith [cross hC a b, cross hC b' c', cross hS a b', cross hS' b c', sq_nonneg a, sq_nonneg b, sq_nonneg b', sq_nonneg c']
  · linarith [cross hC' a b, cross hC' b' c', cross hS' a b', cross hS b c', sq_nonneg a, sq_nonneg b, sq_nonneg b', sq_nonneg c']

/-! ## The cosine and the sine of 0.2 -/

theorem cos_sin_bound : |Real.cos 0.2 - 980067 / 1000000| ≤ 2 / 1000000 ∧ |Real.sin 0.2 - 198669 / 1000000| ≤ 2 / 1000000 := by
  have hx : ‖((0.2 : ℝ) : ℂ) * I‖ = 0.2 := by
    rw [norm_mul, norm_I, mul_one, Complex.norm_real]; norm_num
  have h := Complex.exp_bound (x := ((0.2 : ℝ) : ℂ) * I) (by rw [hx]; norm_num) (n := 6) (by norm_num)
  rw [hx] at h
  have hsum : ∑ m ∈ range 6, (((0.2 : ℝ) : ℂ) * I) ^ m / (m.factorial : ℂ)
      = ((1 - 0.2 ^ 2 / 2 + 0.2 ^ 4 / 24 : ℝ) : ℂ) + ((0.2 - 0.2 ^ 3 / 6 + 0.2 ^ 5 / 120 : ℝ) : ℂ) * I := by
    have i2 : I ^ 2 = -1 := I_sq
    have i3 : I ^ 3 = -I := I_pow_three
    have i4 : I ^ 4 = 1 := I_pow_four
    have i5 : I ^ 5 = I := by rw [pow_succ, i4, one_mul]
    simp only [sum_range_succ, range_zero, sum_empty, mul_pow, i2, i3, i4, i5, Nat.factorial]
    push_cast; ring
  rw [hsum, Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin] at h
  have hre := (Complex.abs_re_le_norm _).trans h
  have him := (Complex.abs_im_le_norm _).trans h
  simp only [sub_re, add_re, mul_re, ofReal_re, ofReal_im, I_re, I_im, sub_im, add_im, mul_im, mul_zero, mul_one,
    sub_zero, add_zero, zero_add, Nat.factorial] at hre him
  rw [abs_le] at hre him ⊢
  rw [abs_le]
  norm_num at hre him ⊢
  refine ⟨⟨?_, ?_⟩, ?_, ?_⟩ <;> linarith [hre.1, hre.2, him.1, him.2]

/-! ## From the slices to the matrix -/

/-- The quadratic form of one time link, for complex numbers. -/
noncomputable def form (T : ℤ × ℤ × ℤ) (x y : ℂ) : ℝ :=
  T.1 / 1000 * normSq x + 2 * (T.2.1 / 1000) * (conj x * y).re + T.2.2 / 1000 * normSq y

theorem form_twist (T : ℤ × ℤ × ℤ) {g : ℂ} (hg : normSq g = 1) (x y : ℂ) : form T (conj g * x) y = form T x (g * y) := by
  simp only [form, map_mul, conj_conj, normSq_conj, hg, one_mul]
  rw [show g * conj x * y = conj x * (g * y) by ring]

theorem slice_complex {C S : ℝ} {σ L c s : ℚ} (hσ : σ = 1 ∨ σ = -1) (hCS : C ^ 2 + S ^ 2 = 1) (hC : |C - c| ≤ 2 / 1000000)
    (hS : |S - s| ≤ 2 / 1000000) {T₀ T₁ : ℤ × ℤ × ℤ} (h : ok σ L c s T₀ T₁) (a b b' c' : ℂ) :
    0 ≤ σ * (normSq (((13 / 10 - C : ℝ) : ℂ) * b - (S : ℂ) * b' - a) + normSq (((13 / 10 - C : ℝ) : ℂ) * b' + (S : ℂ) * b - c')
      - L * (normSq b + normSq b') - form T₁ b c' + form T₀ a b') := by
  have e1 := slice_real hσ hCS hC hS h a.re b.re b'.re c'.re
  have e2 := slice_real hσ hCS hC hS h a.im b.im b'.im c'.im
  simp only [form, normSq_apply, sub_re, sub_im, add_re, add_im, mul_re, mul_im, conj_re, conj_im, ofReal_re, ofReal_im]
  linarith

theorem build_mulVec {R : Type*} [CommRing R] (h J f fb u uc m : R) (i j : Fin 2) (v : Idx → R) (s : Fin 8) (p : Fin 2) :
    (build h J f fb u uc m i j *ᵥ v) (s, p) =
      (2 - m) * v (s, p)
      + ∑ q, !![-h * (if marked i j s then u else 1) - h * (if marked i j s then uc else 1),
            -h * J * (if marked i j s then u else 1) + h * J * (if marked i j s then uc else 1);
            h * J * (if marked i j s then u else 1) - h * J * (if marked i j s then uc else 1),
            -h * (if marked i j s then u else 1) - h * (if marked i j s then uc else 1)] p q * v (s, q)
      + ∑ q, -h * !![1, -1; -1, 1] p q * (f * sg s) * v (s + 1, q)
      + ∑ q, -h * !![1, 1; 1, 1] p q * (fb * sg (s - 1)) * v (s - 1, q) := by
  have back : ∀ r : Fin 8, (s = r + 1) ↔ (r = s - 1) := by revert s; decide
  simp only [mulVec, dotProduct, build, add_mul, sum_add_distrib, ite_mul, zero_mul, Fintype.sum_prod_type, back]
  congr 1
  · congr 1
    · congr 1
      · rw [← Fintype.sum_prod_type (fun x : Idx => if (s, p) = x then (2 - m) * v x else 0)]
        simp
      · rw [Finset.sum_comm]; simp
    · rw [Finset.sum_comm]; simp
  · rw [Finset.sum_comm]; simp

section
variable (i j : Fin 2) (φ : ℝ)

/-- The twist of the link from slice s to s + 1, with the antiperiodic sign. -/
noncomputable def g (s : Fin 8) : ℂ := cexp (φ / 8 * I) * sg s

noncomputable def cosL (s : Fin 8) : ℝ := if marked i j s then Real.cos 0.2 else 1
noncomputable def sinL (s : Fin 8) : ℝ := if marked i j s then Real.sin 0.2 else 0

theorem g_normSq (s : Fin 8) : normSq (g φ s) = 1 := by
  have h : ‖cexp (φ / 8 * I)‖ = 1 := by
    have := Complex.norm_exp_ofReal_mul_I (φ / 8); push_cast at this; exact this
  rw [normSq_eq_norm_sq, g, norm_mul, h, sg]; split_ifs <;> simp

theorem g_conj (s : Fin 8) : conj (g φ s) = cexp (-(φ / 8) * I) * sg s := by
  have h : conj (cexp (φ / 8 * I)) = cexp (-(φ / 8) * I) := by
    rw [← Complex.exp_conj]; congr 1; simp [Complex.conj_ofNat]
  rw [g, map_mul, h, sg]; split_ifs <;> simp

theorem link (s : Fin 8) : (if marked i j s then cexp (0.2 * I) else 1) = cosL i j s + sinL i j s * I
    ∧ (if marked i j s then cexp (-0.2 * I) else 1) = cosL i j s - sinL i j s * I := by
  have h1 : cexp (0.2 * I) = Real.cos 0.2 + Real.sin 0.2 * I := by
    rw [Complex.exp_mul_I, Complex.ofReal_cos, Complex.ofReal_sin]; norm_num
  have h2 : cexp (-0.2 * I) = Real.cos 0.2 - Real.sin 0.2 * I := by
    rw [Complex.exp_mul_I, Complex.cos_neg, Complex.sin_neg, Complex.ofReal_cos, Complex.ofReal_sin]; norm_num; ring
  unfold cosL sinL; split_ifs
  · exact ⟨h1, h2⟩
  · simp

theorem plus (v : Idx → ℂ) (s : Fin 8) : (X i j φ *ᵥ v) (s, 0) + (X i j φ *ᵥ v) (s, 1)
    = ((13 / 10 - cosL i j s : ℝ) : ℂ) * (v (s, 0) + v (s, 1)) - (sinL i j s : ℂ) * (v (s, 0) - v (s, 1))
      - conj (g φ (s - 1)) * (v (s - 1, 0) + v (s - 1, 1)) := by
  obtain ⟨h1, h2⟩ := link i j s
  rw [X, build_mulVec, build_mulVec, h1, h2, g_conj]
  simp only [Fin.sum_univ_two, of_apply, cons_val', cons_val_zero, cons_val_one, cons_val_fin_one]
  push_cast
  linear_combination (sinL i j s : ℂ) * (v (s, 0) - v (s, 1)) * I_sq

theorem minus (v : Idx → ℂ) (s : Fin 8) : (X i j φ *ᵥ v) (s, 0) - (X i j φ *ᵥ v) (s, 1)
    = ((13 / 10 - cosL i j s : ℝ) : ℂ) * (v (s, 0) - v (s, 1)) + (sinL i j s : ℂ) * (v (s, 0) + v (s, 1))
      - g φ s * (v (s + 1, 0) - v (s + 1, 1)) := by
  obtain ⟨h1, h2⟩ := link i j s
  rw [X, build_mulVec, build_mulVec, h1, h2, g]
  simp only [Fin.sum_univ_two, of_apply, cons_val', cons_val_zero, cons_val_one, cons_val_fin_one]
  push_cast
  linear_combination -(sinL i j s : ℂ) * (v (s, 0) + v (s, 1)) * I_sq

theorem link_bounds (s : Fin 8) : cosL i j s ^ 2 + sinL i j s ^ 2 = 1
    ∧ |cosL i j s - c₀ i j s| ≤ 2 / 1000000 ∧ |sinL i j s - s₀ i j s| ≤ 2 / 1000000 := by
  unfold cosL sinL c₀ s₀; split_ifs
  · exact ⟨Real.cos_sq_add_sin_sq _, by push_cast; exact cos_sin_bound.1, by push_cast; exact cos_sin_bound.2⟩
  · norm_num

/-- What a certificate proves about the whole matrix: the forms of the links cancel round the ring. -/
theorem bound {σ L : ℚ} (hσ : σ = 1 ∨ σ = -1) (T : Fin 8 → ℤ × ℤ × ℤ)
    (hT : ∀ s, ok σ L (c₀ i j s) (s₀ i j s) (T (s - 1)) (T s)) (v : Idx → ℂ) :
    0 ≤ σ * (∑ x, ‖(X i j φ *ᵥ v) x‖ ^ 2 - L * ∑ x, ‖v x‖ ^ 2) := by
  set w := X i j φ *ᵥ v with hw
  let τ : Fin 8 → ℝ := fun s => form (T s) (v (s, 0) + v (s, 1)) (g φ s * (v (s + 1, 0) - v (s + 1, 1)))
  have hs : ∀ s, 0 ≤ σ * ((normSq (w (s, 0) + w (s, 1)) + normSq (w (s, 0) - w (s, 1)))
      - L * (normSq (v (s, 0) + v (s, 1)) + normSq (v (s, 0) - v (s, 1))) - τ s + τ (s - 1)) := by
    intro s
    obtain ⟨h1, h2, h3⟩ := link_bounds i j s
    have h := slice_complex hσ h1 h2 h3 (hT s) (conj (g φ (s - 1)) * (v (s - 1, 0) + v (s - 1, 1)))
      (v (s, 0) + v (s, 1)) (v (s, 0) - v (s, 1)) (g φ s * (v (s + 1, 0) - v (s + 1, 1)))
    rw [form_twist _ (g_normSq φ (s - 1))] at h
    rw [hw, plus, minus]
    simpa only [τ, sub_add_cancel] using h
  have cancel : ∑ s, τ (s - 1) = ∑ s, τ s := Equiv.sum_comp (Equiv.subRight 1) τ
  have par : ∀ x y : ℂ, normSq (x + y) + normSq (x - y) = 2 * (‖x‖ ^ 2 + ‖y‖ ^ 2) := by
    intro x y; rw [← normSq_eq_norm_sq, ← normSq_eq_norm_sq]; simp only [normSq_apply, add_re, add_im, sub_re, sub_im]; ring
  have total := Finset.sum_nonneg fun s (_ : s ∈ univ) => hs s
  simp only [par, ← mul_sum, sum_add_distrib, sum_sub_distrib, cancel] at total
  simp only [Fintype.sum_prod_type, Fin.sum_univ_two, sum_add_distrib]
  linarith

/-- **The floor.** For each of the four pairs, every real angle φ and every complex vector v: 0.468 |v|² ≤ |X v|². -/
theorem floor (v : Idx → ℂ) : 0.468 * ∑ x, ‖v x‖ ^ 2 ≤ ∑ x, ‖(X i j φ *ᵥ v) x‖ ^ 2 := by
  have h := bound i j φ (Or.inl rfl) (low i j) (low_ok i j) v
  push_cast at h; linarith

/-- **The ceiling.** For the same: |X v|² ≤ 1.75 |v|². -/
theorem ceiling (v : Idx → ℂ) : ∑ x, ‖(X i j φ *ᵥ v) x‖ ^ 2 ≤ 1.75 * ∑ x, ‖v x‖ ^ 2 := by
  have h := bound i j φ (Or.inr rfl) (high i j) (high_ok i j) v
  push_cast at h; linarith

theorem normSq_sum (w : Idx → ℂ) : star w ⬝ᵥ w = ((∑ x, ‖w x‖ ^ 2 : ℝ) : ℂ) := by
  simp only [dotProduct, Pi.star_apply, Complex.star_def, Complex.conj_mul', Complex.ofReal_sum, Complex.ofReal_pow]

theorem quadratic (v : Idx → ℂ) : star v ⬝ᵥ (((X i j φ)ᴴ * X i j φ) *ᵥ v) = ((∑ x, ‖(X i j φ *ᵥ v) x‖ ^ 2 : ℝ) : ℂ) := by
  rw [← mulVec_mulVec, dotProduct_mulVec, ← star_mulVec, normSq_sum]

open scoped ComplexOrder in
/-- The same as a matrix inequality: X†X - 0.468 is positive semidefinite. -/
theorem floor_posSemidef : ((X i j φ)ᴴ * X i j φ - (0.468 : ℝ) • (1 : Matrix Idx Idx ℂ)).PosSemidef := by
  have hH : ((X i j φ)ᴴ * X i j φ).IsHermitian := isHermitian_conjTranspose_mul_self _
  refine PosSemidef.of_dotProduct_mulVec_nonneg (hH.sub ?_) fun v => ?_
  · rw [IsHermitian, conjTranspose_smul, conjTranspose_one]; simp
  · rw [sub_mulVec, dotProduct_sub, smul_mulVec, one_mulVec, dotProduct_smul, normSq_sum, quadratic, Complex.real_smul]
    exact_mod_cast sub_nonneg.mpr (floor i j φ v)

/-- Every eigenvalue of X†X lies between 0.468 and 1.75. -/
theorem eigenvalues_bounds (k : Idx) : 0.468 ≤ (isHermitian_conjTranspose_mul_self (X i j φ)).eigenvalues k
    ∧ (isHermitian_conjTranspose_mul_self (X i j φ)).eigenvalues k ≤ 1.75 := by
  set hH := isHermitian_conjTranspose_mul_self (X i j φ)
  have lo := floor i j φ (hH.eigenvectorBasis k).ofLp
  have hi := ceiling i j φ (hH.eigenvectorBasis k).ofLp
  have one : ∑ x, ‖(hH.eigenvectorBasis k).ofLp x‖ ^ 2 = 1 := by
    rw [← EuclideanSpace.norm_sq_eq, hH.eigenvectorBasis.orthonormal.1 k, one_pow]
  rw [hH.eigenvalues_eq, quadratic]
  rw [one, mul_one] at lo hi
  exact ⟨lo.trans_eq (Complex.ofReal_re _).symm, (Complex.ofReal_re _).trans_le hi⟩

end

end Witness
