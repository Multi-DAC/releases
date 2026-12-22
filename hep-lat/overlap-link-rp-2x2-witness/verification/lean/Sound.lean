import Point
import Roots

/-! # What a passed check means -/

open Complex Matrix Finset
open scoped Matrix.Norms.L2Operator ComplexConjugate

namespace Witness

/-! ## Norms from entries -/

section general
variable {n : Type*} [Fintype n] [DecidableEq n]

theorem norm_le_frob {M : Matrix n n ℂ} {r : ℝ} (hr : 0 ≤ r) (h : ∑ x, ∑ y, ‖M x y‖ ^ 2 ≤ r ^ 2) : ‖M‖ ≤ r := by
  refine norm_le_of_sum hr fun v => ?_
  have e : ∀ x, ‖(M *ᵥ v) x‖ ^ 2 ≤ (∑ y, ‖M x y‖ ^ 2) * ∑ y, ‖v y‖ ^ 2 := fun x => by
    refine (pow_le_pow_left₀ (norm_nonneg _) (norm_sum_le _ _) 2).trans ?_
    simp only [norm_mul]
    exact sum_mul_sq_le_sq_mul_sq _ _ _
  refine (sum_le_sum fun x _ => e x).trans ?_
  rw [← sum_mul]
  exact mul_le_mul_of_nonneg_right h (by positivity)

theorem norm_le_entry {M : Matrix n n ℂ} {r : ℝ} (hr : 0 ≤ r) (h : ∀ x y, ‖M x y‖ ≤ r) : ‖M‖ ≤ Fintype.card n * r := by
  refine norm_le_frob (by positivity) ((sum_le_sum fun x _ => sum_le_sum fun y _ => pow_le_pow_left₀ (norm_nonneg _) (h x y) 2).trans ?_)
  simp only [sum_const, card_univ, nsmul_eq_mul]
  exact le_of_eq (by ring)

end general

/-! ## The operations -/

theorem c_zero : GI.zero.c = 0 := by simp [GI.c, GI.zero]

theorem c_add (x y : GI) : (GI.add x y).c = x.c + y.c := by
  change ((x.re + y.re : ℤ) : ℂ) + ((x.im + y.im : ℤ) : ℂ) * I = _
  simp only [GI.c]; push_cast; ring

theorem c_sub (x y : GI) : (GI.sub x y).c = x.c - y.c := by
  change ((x.re - y.re : ℤ) : ℂ) + ((x.im - y.im : ℤ) : ℂ) * I = _
  simp only [GI.c]; push_cast; ring

theorem c_neg (x : GI) : (GI.neg x).c = -x.c := by
  change ((-x.re : ℤ) : ℂ) + ((-x.im : ℤ) : ℂ) * I = _
  simp only [GI.c]; push_cast; ring

theorem c_conj (x : GI) : (GI.conj x).c = conj x.c := by
  change ((x.re : ℤ) : ℂ) + ((-x.im : ℤ) : ℂ) * I = _
  simp only [GI.c, map_add, map_mul, conj_I, map_intCast]; push_cast; ring

theorem c_smul (r : ℤ) (x : GI) : (GI.smul r x).c = r * x.c := by
  change ((r * x.re : ℤ) : ℂ) + ((r * x.im : ℤ) : ℂ) * I = _
  simp only [GI.c]; push_cast; ring

theorem c_mul (x y : GI) : (GI.mul x y).c = x.c * y.c := by
  change ((x.re * y.re - x.im * y.im : ℤ) : ℂ) + ((x.re * y.im + x.im * y.re : ℤ) : ℂ) * I = _
  simp only [GI.c]; push_cast; linear_combination (-(x.im : ℂ) * y.im) * I_sq

theorem c_mulc (x y : GI) : (GI.mulc x y).c = x.c * conj y.c := by
  change ((x.re * y.re + x.im * y.im : ℤ) : ℂ) + ((x.im * y.re - x.re * y.im : ℤ) : ℂ) * I = _
  simp only [GI.c, map_add, map_mul, conj_I, map_intCast]; push_cast; linear_combination ((x.im : ℂ) * y.im) * I_sq

theorem c_re (x : GI) : x.c.re = x.re := by simp [GI.c]

theorem c_ite (p : Bool) (x y : GI) : (bif p then x else y).c = if p = true then x.c else y.c := by cases p <;> rfl

/-! ## The lists -/

theorem nth_nil {α : Type} (k : ℕ) (d : α) : nth [] k d = d := by cases k <;> rfl

theorem nth_ge {α : Type} (l : List α) (k : ℕ) (d : α) (h : l.length ≤ k) : nth l k d = d := by
  induction l generalizing k with
  | nil => exact nth_nil _ _
  | cons x xs ih =>
    cases k with
    | zero => simp at h
    | succ k => exact ih k (by simpa using h)

theorem nth_tab {α : Type} (f : ℕ → α) (d : α) {k : ℕ} (h : k < 16) : nth (tab f) k d = f k := by interval_cases k <;> rfl

theorem all16_le {p : ℕ → Bool} (h : all16 p = true) {k : ℕ} (hk : k < 16) : p k = true := by
  simp only [all16, Bool.and_eq_true] at h
  obtain ⟨h0, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, h11, h12, h13, h14, h15⟩ := h
  interval_cases k <;> assumption

theorem sum16_eq (f : ℕ → ℤ) : sum16 f = ∑ k ∈ range 16, f k := by
  have : ∀ a b : ℤ, Int.add a b = a + b := fun _ _ => rfl
  simp only [sum16, this, sum_range_succ, range_zero, sum_empty]; ring

theorem prod16_eq (f : ℕ → GI) : (prod16 f).c = ∏ k ∈ range 16, (f k).c := by
  simp only [prod16, c_mul, prod_range_succ, prod_range_zero]; ring

theorem dotc_eq (xs ys : List GI) (s : GI) (n : ℕ) (h : xs.length ≤ n) :
    (dotc xs ys s).c = s.c + ∑ k ∈ range n, (nth xs k GI.zero).c * conj (nth ys k GI.zero).c := by
  induction xs generalizing ys s n with
  | nil => simp [dotc, nth_nil, c_zero]
  | cons x xs ih =>
    cases ys with
    | nil => simp [dotc, nth_nil, c_zero]
    | cons y ys =>
      cases n with
      | zero => simp at h
      | succ n =>
        rw [dotc, ih _ _ n (by simpa using h), sum_range_succ', c_add, c_mulc]
        simp only [nth]; ring

theorem dot_eq (xs ys : List GI) (s : GI) (n : ℕ) (h : xs.length ≤ n) :
    (dot xs ys s).c = s.c + ∑ k ∈ range n, (nth xs k GI.zero).c * (nth ys k GI.zero).c := by
  induction xs generalizing ys s n with
  | nil => simp [dot, nth_nil, c_zero]
  | cons x xs ih =>
    cases ys with
    | nil => simp [dot, nth_nil, c_zero]
    | cons y ys =>
      cases n with
      | zero => simp at h
      | succ n =>
        rw [dot, ih _ _ n (by simpa using h), sum_range_succ', c_add, c_mul]
        simp only [nth]; ring

theorem unpack_length (n x : ℕ) : (unpack n x).length = n := by
  induction n generalizing x with
  | zero => rfl
  | succ n ih => simp [unpack, ih]

theorem slice_eq (d e : ℤ) (g g' : GI) (n : ℕ) : ∀ a₀ a₁ b₀ b₁ c₀ c₁ : List GI, a₀.length = n → a₁.length = n → b₀.length = n →
    b₁.length = n → c₀.length = n → c₁.length = n →
    (slice d e g g' a₀ a₁ b₀ b₁ c₀ c₁).1.length = n ∧ (slice d e g g' a₀ a₁ b₀ b₁ c₀ c₁).2.length = n ∧ ∀ k < n,
      (nth (slice d e g g' a₀ a₁ b₀ b₁ c₀ c₁).1 k GI.zero).c = d * (nth b₀ k GI.zero).c + e * (nth b₁ k GI.zero).c
        - g.c * ((nth c₀ k GI.zero).c - (nth c₁ k GI.zero).c) - g'.c * ((nth a₀ k GI.zero).c + (nth a₁ k GI.zero).c) ∧
      (nth (slice d e g g' a₀ a₁ b₀ b₁ c₀ c₁).2 k GI.zero).c = d * (nth b₁ k GI.zero).c - e * (nth b₀ k GI.zero).c
        + g.c * ((nth c₀ k GI.zero).c - (nth c₁ k GI.zero).c) - g'.c * ((nth a₀ k GI.zero).c + (nth a₁ k GI.zero).c) := by
  induction n with
  | zero =>
    intro a₀ a₁ b₀ b₁ c₀ c₁ h1 h2 h3 h4 h5 h6
    simp only [List.length_eq_zero_iff] at h1 h2 h3 h4 h5 h6
    subst h1 h2 h3 h4 h5 h6
    exact ⟨rfl, rfl, fun k hk => absurd hk (Nat.not_lt_zero k)⟩
  | succ n ih =>
    intro a₀ a₁ b₀ b₁ c₀ c₁ h1 h2 h3 h4 h5 h6
    obtain ⟨a, as, rfl⟩ := List.exists_cons_of_length_eq_add_one h1
    obtain ⟨a', as', rfl⟩ := List.exists_cons_of_length_eq_add_one h2
    obtain ⟨b, bs, rfl⟩ := List.exists_cons_of_length_eq_add_one h3
    obtain ⟨b', bs', rfl⟩ := List.exists_cons_of_length_eq_add_one h4
    obtain ⟨c, cs, rfl⟩ := List.exists_cons_of_length_eq_add_one h5
    obtain ⟨c', cs', rfl⟩ := List.exists_cons_of_length_eq_add_one h6
    simp only [List.length_cons, Nat.add_right_cancel_iff] at h1 h2 h3 h4 h5 h6
    obtain ⟨l1, l2, r⟩ := ih as as' bs bs' cs cs' h1 h2 h3 h4 h5 h6
    refine ⟨by simp [slice, l1], by simp [slice, l2], fun k hk => ?_⟩
    cases k with
    | zero => simp only [slice, nth, c_sub, c_add, c_smul, c_mul]; exact ⟨trivial, trivial⟩
    | succ k => simpa only [slice, nth] using r k (by omega)

/-! ## The matrices -/

/-- The place of (slice, spin) in the lists. -/
def idx (x : Idx) : ℕ := 2 * x.1.val + x.2.val

theorem idx_lt (x : Idx) : idx x < 16 := by unfold idx; omega

theorem idx_inj {x y : Idx} : idx x = idx y ↔ x = y := by
  refine ⟨fun h => ?_, fun h => h ▸ rfl⟩
  unfold idx at h; ext <;> omega

/-- The matrix of a list of rows. -/
noncomputable def mat (M : List (List GI)) : Matrix Idx Idx ℂ := fun x y => (at' M (idx x) (idx y)).c

theorem sum_idx (F : ℕ → ℂ) : ∑ y : Idx, F (idx y) = ∑ k ∈ range 16, F k := by
  simp only [Fintype.sum_prod_type, Fin.sum_univ_eight, Fin.sum_univ_two, idx, sum_range_succ, range_zero, sum_empty]
  simp; ring

/-- Full rows. -/
def Full (M : List (List GI)) : Prop := ∀ k < 16, (nth M k []).length = 16

theorem full_Q (c : Cert) : Full c.Q := fun k hk => by rw [Cert.Q, nth_tab _ _ hk, unpack_length]

theorem applyX_rows (mk : ℕ → Bool) (z : GI) (M : List (List GI)) (s : Fin 8) :
    (nth (applyX mk z M) (2 * s.val) [], nth (applyX mk z M) (2 * s.val + 1) [])
      = two (mk s.val) (if s = 7 then GI.neg z else z) (if s = 0 then GI.neg (GI.conj z) else GI.conj z) M (s - 1).val s.val (s + 1).val := by
  fin_cases s <;> rfl

theorem two_eq (mk : Bool) (g g' : GI) {M : List (List GI)} (hM : Full M) (p s n : Fin 8) :
    (two mk g g' M p.val s.val n.val).1.length = 16 ∧ (two mk g g' M p.val s.val n.val).2.length = 16 ∧ ∀ y : Idx,
      (nth (two mk g g' M p.val s.val n.val).1 (idx y) GI.zero).c
        = ((if mk = true then d₁ else d₀ : ℤ) : ℂ) * mat M (s, 0) y + ((if mk = true then e₁ else 0 : ℤ) : ℂ) * mat M (s, 1) y
          - g.c * (mat M (n, 0) y - mat M (n, 1) y) - g'.c * (mat M (p, 0) y + mat M (p, 1) y) ∧
      (nth (two mk g g' M p.val s.val n.val).2 (idx y) GI.zero).c
        = ((if mk = true then d₁ else d₀ : ℤ) : ℂ) * mat M (s, 1) y - ((if mk = true then e₁ else 0 : ℤ) : ℂ) * mat M (s, 0) y
          + g.c * (mat M (n, 0) y - mat M (n, 1) y) - g'.c * (mat M (p, 0) y + mat M (p, 1) y) := by
  obtain ⟨l1, l2, r⟩ := slice_eq (bif mk then d₁ else d₀) (bif mk then e₁ else .ofNat 0) g g' 16
    (nth M (2 * p.val) []) (nth M (2 * p.val + 1) []) (nth M (2 * s.val) []) (nth M (2 * s.val + 1) []) (nth M (2 * n.val) []) (nth M (2 * n.val + 1) [])
    (hM _ (by omega)) (hM _ (by omega)) (hM _ (by omega)) (hM _ (by omega)) (hM _ (by omega)) (hM _ (by omega))
  refine ⟨l1, l2, fun y => ?_⟩
  have := r (idx y) (idx_lt y)
  have m0 : ∀ t : Fin 8, mat M (t, 0) y = (nth (nth M (2 * t.val) []) (idx y) GI.zero).c := fun _ => rfl
  have m1 : ∀ t : Fin 8, mat M (t, 1) y = (nth (nth M (2 * t.val + 1) []) (idx y) GI.zero).c := fun _ => rfl
  simp only [m0, m1]
  cases mk <;> exact this

theorem full_applyX (mk : ℕ → Bool) (z : GI) {M : List (List GI)} (hM : Full M) : Full (applyX mk z M) := by
  intro k hk
  have key : ∀ s : Fin 8, (nth (applyX mk z M) (2 * s.val) []).length = 16 ∧ (nth (applyX mk z M) (2 * s.val + 1) []).length = 16 := fun s => by
    have e := applyX_rows mk z M s
    obtain ⟨a, b, _⟩ := two_eq (mk s.val) (if s = 7 then GI.neg z else z) (if s = 0 then GI.neg (GI.conj z) else GI.conj z) hM (s - 1) s (s + 1)
    rw [← e] at a b
    exact ⟨a, b⟩
  have h := key ⟨k / 2, by omega⟩
  rcases Nat.mod_two_eq_zero_or_one k with m | m
  · have : k = 2 * (k / 2) := by omega
    rw [this]; exact h.1
  · have : k = 2 * (k / 2) + 1 := by omega
    rw [this]; exact h.2

/-- The release's matrix with the numbers of the check in the place of the real ones. -/
noncomputable def X' (i j : Fin 2) (z : GI) : Matrix Idx Idx ℂ :=
  build (1 / 2) I (z.c / 2 ^ 69) (conj z.c / 2 ^ 69) ((1 + ((d₀ : ℂ) - d₁) / 2 ^ 70) + (e₁ : ℂ) / 2 ^ 70 * I)
    ((1 + ((d₀ : ℂ) - d₁) / 2 ^ 70) - (e₁ : ℂ) / 2 ^ 70 * I) (1 - (d₀ : ℂ) / 2 ^ 70) i j

theorem mark_iff (i j : Fin 2) (s : Fin 8) : mark i.val j.val s.val = true ↔ marked i j s := by revert i j s; decide

theorem sg_prev (s : Fin 8) : (sg (s - 1) : ℂ) = if s = 0 then -1 else 1 := by
  have : s - 1 = 7 ↔ s = 0 := by revert s; decide
  simp only [sg, this]

/-- The check's product is the matrix product. -/
theorem applyX_eq (i j : Fin 2) (z : GI) {M : List (List GI)} (hM : Full M) :
    X' i j z * mat M = (1 / 2 ^ 70 : ℂ) • mat (applyX (mark i j) z M) := by
  ext ⟨s, p⟩ y
  have e := applyX_rows (mark i j) z M s
  obtain ⟨_, _, r⟩ := two_eq (mark i j s.val) (if s = 7 then GI.neg z else z) (if s = 0 then GI.neg (GI.conj z) else GI.conj z) hM (s - 1) s (s + 1)
  have r := r y
  rw [← e] at r
  have l : (X' i j z * mat M) (s, p) y = (X' i j z *ᵥ fun x => mat M x y) (s, p) := rfl
  have g1 : (if s = 7 then GI.neg z else z).c = z.c * sg s := by
    simp only [sg]; split_ifs <;> simp [c_neg]
  have g2 : (if s = 0 then GI.neg (GI.conj z) else GI.conj z).c = conj z.c * sg (s - 1) := by
    rw [sg_prev]; split_ifs <;> simp [c_neg, c_conj]
  rw [g1, g2] at r
  simp only [mark_iff] at r
  rw [l, X', build_mulVec, Matrix.smul_apply, smul_eq_mul]
  obtain ⟨r0, r1⟩ := r
  have i2 : I * I = -1 := I_mul_I
  by_cases hm : marked i j s
  · simp only [hm, ite_true] at r0 r1 ⊢
    fin_cases p
    · have : mat (applyX (mark i j) z M) (s, 0) y = _ := r0
      simp only [Fin.zero_eta, this, Fin.sum_univ_two, Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val', Matrix.empty_val', Matrix.cons_val_fin_one]
      linear_combination (-((e₁ : ℂ) / 2 ^ 70) * mat M (s, 1) y) * i2
    · have : mat (applyX (mark i j) z M) (s, 1) y = _ := r1
      simp only [Fin.mk_one, this, Fin.sum_univ_two, Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val', Matrix.empty_val', Matrix.cons_val_fin_one]
      linear_combination (((e₁ : ℂ) / 2 ^ 70) * mat M (s, 0) y) * i2
  · simp only [hm, ite_false] at r0 r1 ⊢
    fin_cases p
    · have : mat (applyX (mark i j) z M) (s, 0) y = _ := r0
      simp only [Fin.zero_eta, this, Fin.sum_univ_two, Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val', Matrix.empty_val', Matrix.cons_val_fin_one]
      push_cast; ring
    · have : mat (applyX (mark i j) z M) (s, 1) y = _ := r1
      simp only [Fin.mk_one, this, Fin.sum_univ_two, Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val', Matrix.empty_val', Matrix.cons_val_fin_one]
      push_cast; ring

end Witness
