import Floor
import Twist

/-! # The table of twists, and cos 0.2 and sin 0.2, against the real numbers -/

open Complex Finset
open scoped Real

namespace Witness

/-- The complex number of a pair. -/
noncomputable def GI.c (x : GI) : ℂ := (x.re : ℂ) + (x.im : ℂ) * I

theorem near_le {b : ℕ} {x : GI} (h : near b x = true) : ‖x.c‖ ≤ b := by
  have h' : x.re.natAbs + x.im.natAbs ≤ b := Nat.le_of_ble_eq_true h
  have a : ‖x.c‖ ≤ ‖(x.re : ℂ)‖ + ‖(x.im : ℂ) * I‖ := norm_add_le _ _
  rw [norm_mul, norm_I, mul_one, Complex.norm_intCast, Complex.norm_intCast] at a
  refine a.trans ?_
  have : ((x.re.natAbs + x.im.natAbs : ℕ) : ℝ) ≤ b := by exact_mod_cast h'
  rwa [Nat.cast_add, Nat.cast_natAbs, Nat.cast_natAbs, Int.cast_abs, Int.cast_abs] at this

theorem cis_bound {x : ℝ} (hx : |x| ≤ 1 / 4) :
    ‖cexp (x * I) - (((1 - x ^ 2 / 2 + x ^ 4 / 24 - x ^ 6 / 720 + x ^ 8 / 40320 - x ^ 10 / 3628800 : ℝ) : ℂ)
      + ((x - x ^ 3 / 6 + x ^ 5 / 120 - x ^ 7 / 5040 + x ^ 9 / 362880 - x ^ 11 / 39916800 : ℝ) : ℂ) * I)‖ ≤ |x| ^ 12 / 10 ^ 8 := by
  have n : ‖(x : ℂ) * I‖ = |x| := by rw [norm_mul, norm_I, mul_one, Complex.norm_real, Real.norm_eq_abs]
  have h := Complex.exp_bound (x := (x : ℂ) * I) (by rw [n]; linarith) (n := 12) (by norm_num)
  rw [n] at h
  have e : ∑ m ∈ range 12, ((x : ℂ) * I) ^ m / (m.factorial : ℂ)
      = ((1 - x ^ 2 / 2 + x ^ 4 / 24 - x ^ 6 / 720 + x ^ 8 / 40320 - x ^ 10 / 3628800 : ℝ) : ℂ)
      + ((x - x ^ 3 / 6 + x ^ 5 / 120 - x ^ 7 / 5040 + x ^ 9 / 362880 - x ^ 11 / 39916800 : ℝ) : ℂ) * I := by
    have i2 : I ^ 2 = -1 := I_sq
    have i3 : I ^ 3 = -I := I_pow_three
    have i4 : I ^ 4 = 1 := I_pow_four
    have i5 : I ^ 5 = I := by rw [pow_succ, i4, one_mul]
    have i6 : I ^ 6 = -1 := by rw [pow_succ, i5, ← pow_two, i2]
    have i7 : I ^ 7 = -I := by rw [pow_succ, i6]; ring
    have i8 : I ^ 8 = 1 := by rw [pow_succ, i7, neg_mul, ← pow_two, i2, neg_neg]
    have i9 : I ^ 9 = I := by rw [pow_succ, i8, one_mul]
    have i10 : I ^ 10 = -1 := by rw [pow_succ, i9, ← pow_two, i2]
    have i11 : I ^ 11 = -I := by rw [pow_succ, i10]; ring
    simp only [sum_range_succ, range_zero, sum_empty, mul_pow, i2, i3, i4, i5, i6, i7, i8, i9, i10, i11, Nat.factorial]
    push_cast; ring
  rw [e] at h
  refine h.trans ?_
  rw [div_eq_mul_inv]
  refine mul_le_mul_of_nonneg_left ?_ (by positivity)
  norm_num [Nat.factorial]

/-- Close to a + bi once both parts of the series are. -/
theorem cis_near {x a b r : ℝ} (hx : |x| ≤ 1 / 4) (ha : |1 - x ^ 2 / 2 + x ^ 4 / 24 - x ^ 6 / 720 + x ^ 8 / 40320 - x ^ 10 / 3628800 - a| ≤ r)
    (hb : |x - x ^ 3 / 6 + x ^ 5 / 120 - x ^ 7 / 5040 + x ^ 9 / 362880 - x ^ 11 / 39916800 - b| ≤ r) :
    ‖cexp (x * I) - ((a : ℂ) + (b : ℂ) * I)‖ ≤ |x| ^ 12 / 10 ^ 8 + 2 * r := by
  have h := cis_bound hx
  set A : ℝ := 1 - x ^ 2 / 2 + x ^ 4 / 24 - x ^ 6 / 720 + x ^ 8 / 40320 - x ^ 10 / 3628800
  set B : ℝ := x - x ^ 3 / 6 + x ^ 5 / 120 - x ^ 7 / 5040 + x ^ 9 / 362880 - x ^ 11 / 39916800
  have e : cexp (x * I) - ((a : ℂ) + (b : ℂ) * I) = (cexp (x * I) - ((A : ℂ) + (B : ℂ) * I)) + (((A - a : ℝ) : ℂ) + ((B - b : ℝ) : ℂ) * I) := by
    push_cast; ring
  rw [e]
  refine (norm_add_le _ _).trans (add_le_add h ((norm_add_le _ _).trans ?_))
  rw [norm_mul, norm_I, mul_one, Complex.norm_real, Complex.norm_real, Real.norm_eq_abs, Real.norm_eq_abs]
  linarith

/-- cos 0.2 and sin 0.2. -/
theorem spaceLink : ‖cexp (0.2 * I) - ((1 + ((d₀ : ℝ) - d₁) / 2 ^ 70 : ℝ) + ((e₁ : ℝ) / 2 ^ 70 : ℝ) * I)‖ ≤ 1 / 10 ^ 16 := by
  have h := cis_near (x := 0.2) (a := 1 + ((d₀ : ℝ) - d₁) / 2 ^ 70) (b := (e₁ : ℝ) / 2 ^ 70) (r := 1 / 10 ^ 17) (by norm_num [abs_le])
    (by norm_num [d₀, d₁, abs_le]) (by norm_num [e₁, abs_le])
  have e : (((0.2 : ℝ) : ℂ)) = 0.2 := by push_cast; norm_num
  rw [e] at h
  exact h.trans (by norm_num [abs_of_pos])

theorem mass : |(0.3 : ℝ) - (d₀ : ℝ) / 2 ^ 70| ≤ 1 / 10 ^ 16 := by norm_num [d₀, abs_le]

/-- The first twist. -/
theorem first : ‖cexp ((π / 432 : ℝ) * I) - (zs 1).c / 2 ^ 69‖ ≤ 5 / 10 ^ 21 := by
  set x : ℝ := 3.14159265358979323846 / 432
  have p1 := Real.pi_gt_d20
  have p2 := Real.pi_lt_d20
  have hz : (zs 1).c / 2 ^ 69 = (((zs 1).re / 2 ^ 69 : ℝ) : ℂ) + (((zs 1).im / 2 ^ 69 : ℝ) : ℂ) * I := by rw [GI.c]; push_cast; ring
  have h := cis_near (x := x) (a := (zs 1).re / 2 ^ 69) (b := (zs 1).im / 2 ^ 69) (r := 1 / 10 ^ 21) (by norm_num [x, abs_le])
    (by norm_num [x, zs, zlist, nth, abs_le]) (by norm_num [x, zs, zlist, nth, abs_le])
  have t : |x| ^ 12 / 10 ^ 8 ≤ 1 / 10 ^ 21 := by norm_num [x, abs_of_pos]
  have d : ‖cexp ((π / 432 : ℝ) * I) - cexp (x * I)‖ ≤ 1 / 10 ^ 21 := by
    have s : ((π / 432 : ℝ) : ℂ) * I = x * I + ((π / 432 - x : ℝ) : ℂ) * I := by push_cast; ring
    have b : |π / 432 - x| ≤ 1 / 10 ^ 22 := by rw [abs_le]; constructor <;> norm_num [x] <;> linarith
    have n : ‖((π / 432 - x : ℝ) : ℂ) * I‖ ≤ 1 / 10 ^ 22 := by rwa [norm_mul, norm_I, mul_one, Complex.norm_real, Real.norm_eq_abs]
    rw [s, Complex.exp_add, ← mul_sub_one, norm_mul, Complex.norm_exp_ofReal_mul_I, one_mul]
    have := Complex.norm_exp_sub_one_le (x := ((π / 432 - x : ℝ) : ℂ) * I) (n.trans (by norm_num))
    linarith
  rw [hz]
  have := norm_add_le (cexp ((π / 432 : ℝ) * I) - cexp (x * I)) (cexp (x * I) - ((((zs 1).re / 2 ^ 69 : ℝ) : ℂ) + (((zs 1).im / 2 ^ 69 : ℝ) : ℂ) * I))
  rw [sub_add_sub_cancel] at this
  linarith

/-- Every twist of the table is the one before times the first, up to 2 units. -/
def chain : Bool := (List.range 54).all fun k => near (2 ^ 70) (GI.sub (GI.mul (zs k) (zs 1)) (GI.smul (2 ^ 69) (zs (k + 1))))

theorem chain_ok : chain = true := by decide +kernel

/-- **The table of twists**: entry k is e^{2πik/864} up to 1e-16. -/
theorem twist {k : ℕ} (hk : k < 55) : ‖cexp ((π / 432 * k : ℝ) * I) - (zs k).c / 2 ^ 69‖ ≤ 1 / 10 ^ 16 := by
  have main : ∀ k : ℕ, k < 55 → ‖cexp ((π / 432 * k : ℝ) * I) - (zs k).c / 2 ^ 69‖ ≤ k * (1 / 10 ^ 20) := by
    intro k
    induction k with
    | zero => intro _; norm_num [zs, zlist, nth, GI.c]
    | succ k ih =>
      intro hk
      have a := ih (by omega)
      have c := near_le (List.all_eq_true.mp chain_ok k (List.mem_range.mpr (by omega)))
      have e : (GI.sub (GI.mul (zs k) (zs 1)) (GI.smul (2 ^ 69) (zs (k + 1)))).c = (zs k).c * (zs 1).c - 2 ^ 69 * (zs (k + 1)).c := by
        simp only [GI.c, GI.sub, GI.mul, GI.smul]
        have s : ∀ x y : ℤ, Int.sub x y = x - y := fun _ _ => rfl
        have m : ∀ x y : ℤ, Int.mul x y = x * y := fun _ _ => rfl
        have p : ∀ x y : ℤ, Int.add x y = x + y := fun _ _ => rfl
        simp only [s, m, p]; push_cast
        linear_combination (-((zs k).im : ℂ) * (zs 1).im) * I_sq
      rw [e] at c
      have u : ‖cexp ((π / 432 * k : ℝ) * I)‖ = 1 := Complex.norm_exp_ofReal_mul_I _
      have w : ‖(zs 1).c / 2 ^ 69‖ ≤ 1 + 5 / 10 ^ 21 := by
        have := norm_sub_le (cexp ((π / 432 : ℝ) * I)) (cexp ((π / 432 : ℝ) * I) - (zs 1).c / 2 ^ 69)
        rw [sub_sub_cancel, Complex.norm_exp_ofReal_mul_I] at this
        linarith [first]
      have d : cexp ((π / 432 * (k + 1 : ℕ) : ℝ) * I) - (zs (k + 1)).c / 2 ^ 69
          = cexp ((π / 432 * k : ℝ) * I) * (cexp ((π / 432 : ℝ) * I) - (zs 1).c / 2 ^ 69)
            + (cexp ((π / 432 * k : ℝ) * I) - (zs k).c / 2 ^ 69) * ((zs 1).c / 2 ^ 69)
            + ((zs k).c * (zs 1).c - 2 ^ 69 * (zs (k + 1)).c) / 2 ^ 138 := by
        have : ((π / 432 * (k + 1 : ℕ) : ℝ) : ℂ) * I = (π / 432 * k : ℝ) * I + (π / 432 : ℝ) * I := by push_cast; ring
        rw [this, Complex.exp_add]; ring
      rw [d]
      refine (norm_add_le _ _).trans ?_
      have n1 := norm_add_le (cexp ((π / 432 * k : ℝ) * I) * (cexp ((π / 432 : ℝ) * I) - (zs 1).c / 2 ^ 69))
        ((cexp ((π / 432 * k : ℝ) * I) - (zs k).c / 2 ^ 69) * ((zs 1).c / 2 ^ 69))
      rw [norm_mul, norm_mul, u, one_mul] at n1
      have n2 := mul_le_mul a w (norm_nonneg _) (by positivity)
      have n3 : ‖((zs k).c * (zs 1).c - 2 ^ 69 * (zs (k + 1)).c) / 2 ^ 138‖ ≤ 4 / 10 ^ 21 * (1.1 : ℝ) := by
        rw [norm_div, show ‖(2 ^ 138 : ℂ)‖ = 2 ^ 138 by norm_num, div_le_iff₀ (by positivity)]
        exact c.trans (by norm_num)
      have kk : (k : ℝ) ≤ 54 := by exact_mod_cast (by omega : k ≤ 54)
      have n4 : (k : ℝ) * (1 / 10 ^ 20) * (1 + 5 / 10 ^ 21) ≤ k * (1 / 10 ^ 20) + 1 / 10 ^ 35 := by nlinarith
      rw [Nat.cast_succ]
      linarith [first]
  refine (main k hk).trans ?_
  have : (k : ℝ) ≤ 55 := by exact_mod_cast hk.le
  linarith

end Witness
