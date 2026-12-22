import Symm
import Check
import P00_0
import P00_1
import P00_2
import P00_3
import P00_4
import P01_0
import P01_1
import P01_2
import P01_3
import P01_4

/-! # Proposition 2: the four numbers K i j, and the negative value K₀₀ + K₁₁ - K₀₁ - K₁₀

The angles 2πk/108 with k = 0, …, 54 are checked; the other 53 have the same determinants (`det_neg_angle`). The pairs (0, 0) and (0, 1) are
checked; the other two have the same means (`K_diag`, `K_symm`). -/

open Complex Matrix Finset
open scoped Real

namespace Witness

theorem Chk_append {i j : ℕ} : ∀ {k : ℕ} {xs ys : List Cert}, Chk i j k xs → Chk i j (k + xs.length) ys → Chk i j k (xs ++ ys)
  | _, [], _, _, h => h
  | k, x :: xs, ys, h, h' => ⟨h.1, Chk_append h.2 (by rwa [List.length_cons, ← add_assoc, add_right_comm] at h')⟩

/-- A list of passed checks gives the sum of det D over its angles. -/
theorem sum_of_Chk (i j : Fin 2) : ∀ (cs : List Cert) (k : ℕ), k + cs.length ≤ 55 → Chk i.val j.val k cs →
    ‖∑ m ∈ range cs.length, (D i j (2 * π * (k + m : ℕ) / (108 : ℕ))).det - (total cs).c / 2 ^ 60‖ ≤ cs.length * (13 / 10 ^ 13)
  | [], k, _, _ => by simp [total, c_zero]
  | c :: cs, k, l, h => by
    rw [List.length_cons] at l
    have a := sum_of_Chk i j cs (k + 1) (by omega) h.2
    have e : ((2 * π * (k : ℕ) / (108 : ℕ) : ℝ) : ℂ) / 8 * I = (π / 432 * k : ℝ) * I := by push_cast; ring
    have b := sound i j (2 * π * (k : ℕ) / (108 : ℕ)) (zs k) (by rw [e]; exact twist (by omega)) c h.1
    rw [List.length_cons, sum_range_succ', total, c_add]
    have s : ∑ m ∈ range cs.length, (D i j (2 * π * (k + (m + 1) : ℕ) / (108 : ℕ))).det
        = ∑ m ∈ range cs.length, (D i j (2 * π * (k + 1 + m : ℕ) / (108 : ℕ))).det :=
      sum_congr rfl fun m _ => by rw [show k + (m + 1) = k + 1 + m by omega]
    rw [s, add_zero]
    have n := (norm_add_le _ _).trans (add_le_add a b)
    refine le_trans (le_of_eq ?_) (n.trans (le_of_eq ?_))
    · congr 1; ring
    · push_cast; ring

/-- The angles k and 108 - k have the same determinant. -/
theorem det_mirror (i j : Fin 2) {k l : ℕ} (h : k + l = 108) :
    (D i j (2 * π * k / (108 : ℕ))).det = (D i j (2 * π * l / (108 : ℕ))).det := by
  have r : (k : ℝ) = 108 - l := by rw [eq_sub_iff_add_eq]; exact_mod_cast h
  have p := det_periodic i j (-(2 * π * l / (108 : ℕ)))
  simp only at p
  rw [← det_neg_angle i j (2 * π * l / (108 : ℕ)), ← p, r]
  congr 2; push_cast; ring

/-- K_ij from the passed checks at the angles 0, …, 54: `m` holds those at 1, …, 53, which count twice. -/
theorem K_of_Chk (i j : Fin 2) (a m : List Cert) (la : a.length = 55) (lm : m.length = 53) (ha : Chk i.val j.val 0 a) (hm : Chk i.val j.val 1 m) :
    ‖K i j - (GI.add (total a) (total m)).c / 2 ^ 60 / 108‖ ≤ 25 / 10 ^ 13 := by
  have A := sum_of_Chk i j a 0 (by omega) ha
  have M := sum_of_Chk i j m 1 (by omega) hm
  rw [la] at A; rw [lm] at M
  simp only [zero_add] at A
  have s : ∑ k ∈ range 108, (D i j (2 * π * (k : ℕ) / (108 : ℕ))).det
      = ∑ k ∈ range 55, (D i j (2 * π * (k : ℕ) / (108 : ℕ))).det + ∑ k ∈ range 53, (D i j (2 * π * (1 + k : ℕ) / (108 : ℕ))).det := by
    generalize hf : (fun k : ℕ => (D i j (2 * π * (k : ℕ) / (108 : ℕ))).det) = f
    have v : ∀ k : ℕ, (D i j (2 * π * (k : ℕ) / (108 : ℕ))).det = f k := fun k => congrFun hf k
    have w : ∀ {k l : ℕ}, k + l = 108 → f k = f l := fun {k l} h => by rw [← v, ← v]; exact det_mirror i j h
    simp only [v]
    rw [show range 108 = range (55 + 53) from rfl, sum_range_add, ← sum_range_reflect (fun x => f (55 + x)) 53]
    congr 1
    refine sum_congr rfl fun k hk => w ?_
    have := mem_range.mp hk
    omega
  have e : mean 108 (fun φ => (D i j φ).det) - (GI.add (total a) (total m)).c / 2 ^ 60 / 108
      = ((∑ k ∈ range 55, (D i j (2 * π * (k : ℕ) / (108 : ℕ))).det - (total a).c / 2 ^ 60)
        + (∑ k ∈ range 53, (D i j (2 * π * (1 + k : ℕ) / (108 : ℕ))).det - (total m).c / 2 ^ 60)) / 108 := by
    rw [mean, s, c_add]; push_cast; ring
  have b : ‖mean 108 (fun φ => (D i j φ).det) - (GI.add (total a) (total m)).c / 2 ^ 60 / 108‖ ≤ 13 / 10 ^ 13 := by
    rw [e, norm_div, Complex.norm_ofNat, div_le_iff₀ (by norm_num)]
    exact ((norm_add_le _ _).trans (add_le_add A M)).trans (by norm_num)
  have c := norm_sub_le (mean 108 (fun φ => (D i j φ).det) - (GI.add (total a) (total m)).c / 2 ^ 60 / 108)
    (mean 108 (fun φ => (D i j φ).det) - K i j)
  rw [sub_sub_sub_cancel_left] at c
  linarith [K_108 i j]

def m00 : List Cert := cs00_1 ++ (cs00_2 ++ cs00_3)
def m01 : List Cert := cs01_1 ++ (cs01_2 ++ cs01_3)
def a00 : List Cert := cs00_0 ++ (m00 ++ cs00_4)
def a01 : List Cert := cs01_0 ++ (m01 ++ cs01_4)

theorem chk_m00 : Chk 0 0 1 m00 := Chk_append chk00_1 (Chk_append chk00_2 chk00_3)
theorem chk_m01 : Chk 0 1 1 m01 := Chk_append chk01_1 (Chk_append chk01_2 chk01_3)
theorem chk_a00 : Chk 0 0 0 a00 := Chk_append chk00_0 (Chk_append chk_m00 chk00_4)
theorem chk_a01 : Chk 0 1 0 a01 := Chk_append chk01_0 (Chk_append chk_m01 chk01_4)

/-- The sums of the 108 certified values t, in units of 2^-60. -/
theorem totals : GI.add (total a00) (total m00) = ⟨47123002777634183, 0⟩ ∧ GI.add (total a01) (total m01) = ⟨47123516309154247, 0⟩ := by
  constructor <;> rfl

/-- K as a real number near a given one. -/
theorem near_real (i j : Fin 2) {t : ℤ} {r v : ℝ} (h : ‖K i j - (⟨t, 0⟩ : GI).c / 2 ^ 60 / 108‖ ≤ 25 / 10 ^ 13)
    (e : |(t : ℝ) / 2 ^ 60 / 108 - v| ≤ r) : |(K i j).re - v| ≤ 25 / 10 ^ 13 + r := by
  have c : K i j - (⟨t, 0⟩ : GI).c / 2 ^ 60 / 108 = (((K i j).re - (t : ℝ) / 2 ^ 60 / 108 : ℝ) : ℂ) := by
    apply Complex.ext
    · rw [ofReal_re, sub_re, show (⟨t, 0⟩ : GI).c / 2 ^ 60 / 108 = (((t : ℝ) / 2 ^ 60 / 108 : ℝ) : ℂ) by rw [GI.c]; push_cast; ring, ofReal_re]
    · rw [ofReal_im, sub_im, K_real, show (⟨t, 0⟩ : GI).c / 2 ^ 60 / 108 = (((t : ℝ) / 2 ^ 60 / 108 : ℝ) : ℂ) by rw [GI.c]; push_cast; ring,
        ofReal_im, sub_zero]
  rw [c, Complex.norm_real, Real.norm_eq_abs] at h
  have := abs_add_le ((K i j).re - (t : ℝ) / 2 ^ 60 / 108) ((t : ℝ) / 2 ^ 60 / 108 - v)
  rw [sub_add_sub_cancel] at this
  linarith

/-- The entry K₀₀, up to 2.51e-12. -/
theorem entry_00 : |(K 0 0).re - 3784508295226 / 10 ^ 16| ≤ 251 / 10 ^ 14 := by
  have h := K_of_Chk 0 0 a00 m00 rfl rfl chk_a00 chk_m00
  rw [totals.1] at h
  exact (near_real 0 0 h (r := 1 / 10 ^ 14) (by norm_num [abs_le])).trans (by norm_num)

/-- The entry K₀₁, up to 2.51e-12. -/
theorem entry_01 : |(K 0 1).re - 3784549537596 / 10 ^ 16| ≤ 251 / 10 ^ 14 := by
  have h := K_of_Chk 0 1 a01 m01 rfl rfl chk_a01 chk_m01
  rw [totals.2] at h
  exact (near_real 0 1 h (r := 1 / 10 ^ 14) (by norm_num [abs_le])).trans (by norm_num)

/-- v†Kv for v = (1, -1), up to 1.01e-11. -/
theorem violation : |(K 0 0 + K 1 1 - K 0 1 - K 1 0).re + 8248474 / 10 ^ 15| ≤ 101 / 10 ^ 13 := by
  have a := abs_le.mp entry_00
  have b := abs_le.mp entry_01
  rw [K_diag, ← K_symm, sub_re, sub_re, add_re, abs_le]
  norm_num at a b ⊢
  constructor <;> linarith

/-- **Proposition 2 of the paper.** The kernel K is real and symmetric with equal diagonal entries, its entries are those printed there
up to 2.51e-12, and v†Kv for v = (1, -1) lies in the interval printed there, which is below zero. -/
theorem proposition_two :
    (∀ i j, (K i j).im = 0) ∧ K 1 1 = K 0 0 ∧ K 1 0 = K 0 1
    ∧ |(K 0 0).re - 3.784508295226e-4| ≤ 2.51e-12 ∧ |(K 0 1).re - 3.784549537596e-4| ≤ 2.51e-12
    ∧ (K 0 0 + K 1 1 - K 0 1 - K 1 0).re ∈ Set.Icc (-8.264675148e-9 : ℝ) (-8.232272695e-9) := by
  refine ⟨K_real, K_diag, K_symm.symm, ?_, ?_, ?_⟩
  · have := entry_00; norm_num at this ⊢; exact this
  · have := entry_01; norm_num at this ⊢; exact this
  · have v := abs_le.mp violation
    norm_num at v ⊢
    constructor <;> linarith

/-- K as a matrix is Hermitian. -/
theorem hermitian : (Matrix.of fun i j => K i j).IsHermitian := by
  ext i j
  rw [conjTranspose_apply, of_apply, of_apply]
  have s : ∀ i j, K j i = K i j := by simp [Fin.forall_fin_two, K_symm]
  rw [s]
  exact Complex.ext rfl (by simp [K_real])

/-- Its quadratic form at v = (1, -1) is negative. -/
theorem negative : (star ![(1 : ℂ), -1] ⬝ᵥ ((Matrix.of fun i j => K i j) *ᵥ ![1, -1])).re < 0 := by
  have e : star ![(1 : ℂ), -1] ⬝ᵥ ((Matrix.of fun i j => K i j) *ᵥ ![1, -1]) = K 0 0 + K 1 1 - K 0 1 - K 1 0 := by
    simp [dotProduct, mulVec, Fin.sum_univ_two]; ring
  rw [e]
  have v := abs_le.mp violation
  norm_num at v ⊢
  linarith

open scoped ComplexOrder in
/-- **The kernel K is not positive semidefinite.** By `hermitian` and `negative` the quadratic form is what fails. -/
theorem not_posSemidef : ¬ (Matrix.of fun i j => K i j).PosSemidef := fun h =>
  absurd (Complex.le_def.mp (h.dotProduct_mulVec_nonneg ![1, -1])).1 (not_le.mpr negative)

end Witness

#print axioms Witness.proposition_two
#print axioms Witness.hermitian
#print axioms Witness.negative
#print axioms Witness.not_posSemidef
