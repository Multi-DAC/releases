/-
FermatGaussPatch.lean — gaussfeas lane, 2026-12-15.
Closes the engine gap of FermatGaussSkeleton.lean: `bound'`, i.e. OpenAI's `Fiber.bound`
(Cyclic/FiberGlobal.lean:144) for `Fiber.four` with `Pays.one` (FiberLocal.lean:77) weakened to a
valuation, `Pays'`. Private engine lemmas are copied (marked with their source lines); the active
branch is reduced to OpenAI's public `Fiber.Input.gain` (FiberLocal.lean:215).
Not part of OpenAI's repo; nothing under repo/ or existing build-beal files is edited.
-/
import OAI.NumberTheory.Beal.Cyclic.FiberNumbers
import OAI.NumberTheory.Beal.Cyclic.LocalRoot
import OAI.NumberTheory.Beal.Numerics

set_option autoImplicit false
noncomputable section

namespace FermatGauss

open OAI.NumberTheory.Beal OAI.NumberTheory.Beal.Cyclic OAI.NumberTheory.Beal.Cyclic.Fiber
open Real

section Patch

variable {p : ℕ} [Fact p.Prime]

/-- `Fiber.Pays` for `four` with `one : JExact X x (x - 1)` replaced by `val : VExact p X x`,
plus `tax_le : tax ≤ 1`. -/
structure Pays' (X : PadicAlgCl p) (x tax : ℝ) : Prop where
  nonneg : 0 ≤ x
  val : VExact p X x
  rebate : JExact X x (x - (tax + x / four.d))
  tax_le : tax ≤ 1

theorem Pays.toPays' {X : PadicAlgCl p} {x tax : ℝ} (h : four.Pays X x tax) (ht : tax ≤ 1) :
    Pays' X x tax :=
  ⟨h.nonneg, h.one.val, h.rebate, ht⟩

/-- At a unit (x = 0) `Pays'` gives back the engine's `Pays`. -/
theorem Pays'.toPays_unit {X : PadicAlgCl p} {tax : ℝ} (h : Pays' X 0 tax) :
    four.Pays X 0 tax :=
  ⟨le_rfl, h.rebate.mono (by rw [zero_div, add_zero]; linarith [h.tax_le]), h.rebate⟩

/-- `Fiber.Input` (FiberLocal.lean:89) for `four` with `Pays'`. -/
inductive Input' (M j : ℝ) (X Y : PadicAlgCl p) (g : ℝ) : Prop where
  | mk {t x y tax : ℝ}
      (hx : Pays' X x tax) (hy : Pays' Y y tax) (cop : min x y = 0)
      (ht : JExact (X - Y) t (t - 1)) (hm : t = 0 ∨ M ≤ t)
      (nonneg : 0 ≤ tax) (le : g ≤ j * t - tax)

end Patch

section Gain

variable {p : Nat.Primes} {M j : ℝ} {X Y r : PadicAlgCl p.val} {x y tax t : ℝ}

/-- Copy of `Input.padMin` (FiberLocal.lean:95), using `val` for `one.val`. -/
theorem Input'.padMin {g : ℝ} (h : Input' M j X Y g) {a b : PadicAlgCl p.val}
    (ha : a ^ four.k = X) (hb : b ^ four.k = Y) :
    four.s.padMin a b = 0 := by
  subst X Y
  obtain ⟨hx,hy,cop,-,-,-,-⟩ := h
  have vx := hx.val.of_pow four.k_pos.ne'
  have vy := hy.val.of_pow four.k_pos.ne'
  rw [Shape.padMin, vx.padVal, vy.padVal, min_div_div_right (Nat.cast_nonneg _)]
  rw [cop, zero_div, mul_zero]

/-- Copy of the private `Fiber.inactive` (FiberLocal.lean:137) for `four`, from `Pays'`;
the private `Safe` facts it uses (FiberLocal.lean:119-132) are re-checked for `four`. -/
theorem inactive' (hx : Pays' X x tax) (hy : Pays' Y y tax) (cop : min x y = 0)
    (nn : 0 ≤ tax) (hr : r ^ four.k = X / Y) :
    four.s.Local p four.q r (-tax - four.loss p.val) := by
  have k2 : four.k = 2 := by simp [Fiber.k]
  have hk : VExact p.val (four.k : PadicAlgCl p.val) (if p.val = 2 then 1 else 0) := by
    rw [k2, Nat.cast_ofNat]; exact .two
  have base : four.s.vd p.val ≤ four.loss p.val := by simp [Fiber.loss]
  have cost : four.s.wild p.val + (if p.val = 2 then 1 else 0) ≤
      four.s.vd p.val + four.loss p.val := by
    simp only [Fiber.loss, Fiber.s, Shape.vd, Shape.wild, Shape.n]
    split_ifs <;> norm_num
  have vu : (0:ℝ) ≤ (if p.val = 2 then 1 else 0) := by split_ifs <;> norm_num
  have vx := hx.nonneg
  have vy := hy.nonneg
  have vd := four.d_pos
  have hp : JExact (r ^ four.k) (x-y) (x-y - (tax + (x+y)/four.d)) := by
    rw [hr]
    exact JExact.div_loss (hx.rebate.mono (by gcongr; linarith))
      (hy.rebate.mono (by gcongr; linarith))
  have h := hp.of_pow hk
  rw [sub_sub _ (tax + _) _] at h
  refine .inactive h (by positivity) (le_min ?_ ?_)
  · linarith only [nn, base]
  · have abs_eq : |x - y| = x + y := by
      rcases le_total x y with h | h
      · rw [abs_of_nonpos (by linarith)]
        linarith only [cop, min_eq_left h]
      · rw [abs_of_nonneg (by linarith)]
        linarith only [cop, min_eq_right h]
    rw [abs_div, abs_eq, abs_of_nonneg (Nat.cast_nonneg _), div_div, Fiber.d]
    linarith only [cost]

/-- `Input.gain` (FiberLocal.lean:215) for `Input'`. Inactive branch: the copied `inactive'`.
Active branch: both terms are units, so `Pays'.toPays_unit` rebuilds an engine `Input`. -/
theorem Input'.gain (h : four.Valid M j) {g : ℝ} (inp : Input' M j X Y g)
    (hr : r ^ four.k = X / Y) :
    ∃ a b, four.s.Local p four.q r a ∧ four.s.Local p four.q (four.mate r) b ∧
      2 * (g - four.loss p.val) ≤ a + b := by
  obtain @⟨t,x,y,tax,hx,hy,cop,ht,hm,nn,le⟩ := inp
  rcases hm with h0 | hm
  · refine ⟨_, _, inactive' hx hy cop nn hr,
      inactive' hx hy cop nn ((four.mate_pow r).trans hr), ?_⟩
    rw [h0] at le
    linarith only [le]
  have ht3 := h.min_three.trans hm
  have vy : y = 0 := by
    by_cases eq : x = y
    · rwa [eq, min_self] at cop
    · have e := hx.val.sub_of_ne hy.val eq
      rw [cop] at e
      linarith only [ht3, ht.val.unique e]
  subst vy
  have vx : x = 0 := by
    by_contra hx0
    have e := hx.val.sub_of_ne hy.val hx0
    rw [min_eq_right hx.nonneg] at e
    linarith only [ht3, ht.val.unique e]
  subst vx
  exact (Fiber.Input.mk hx.toPays_unit hy.toPays_unit cop ht (.inr hm) nn le).gain h hr

end Gain

/-! ### Copies of the private global layer (FiberGlobal.lean:24-141) -/

variable {ι : Type} {F : Fiber} {X Y : ι → Qbar}

/-- FiberGlobal.lean:24 `sum_loss`, case `four`. -/
theorem sum_loss4 : HasPrimeSum (fun p => four.loss p.val) four.totalLoss := by
  simpa [loss, s, Shape.vd, Shape.wild, Shape.n, totalLoss] using HasPrimeSum.two

/-- FiberGlobal.lean:44 -/
def OK' (r : Qbar) := r ≠ 0 ∧ r ≠ 1 ∧ r ≠ -1

theorem OK'.inv {r : Qbar} (h : OK' r) : OK' r⁻¹ := by
  simp [OK', inv_eq_iff_eq_inv] at *
  exact h

/-- FiberGlobal.lean:50 -/
theorem avoids' (fam : F.Family X Y) (i : ι)
    {r : Qbar} (h : r ^ F.k = X i / Y i) : OK' r := by
  have eq := (div_eq_iff (fam.y i)).mp h.symm
  refine ⟨?_, ?_, ?_⟩ <;> rintro rfl
  · exact fam.x i (by rwa [zero_pow F.k_pos.ne', zero_mul] at eq)
  · exact fam.xy i (by simpa using eq)
  · unfold k at eq
    split at eq
    · exact fam.opp ‹_› i (by simpa using eq)
    · exact fam.xy i (by simpa using eq)

/-- FiberGlobal.lean:61 -/
theorem envelope' [Fintype ι] (fam : F.Family X Y) (w : Qbar) :
    ∃ R : Finset Qbar,
      (∀ i r, r ^ F.k = X i / Y i → r ∈ R) ∧
      R.card ≤ 2 * (Fintype.card ι * F.k) ∧
      (∀ r ∈ R, OK' r) ∧ inverseStable w R := by
  classical
  let S := Finset.univ.biUnion fun i => Polynomial.nthRootsFinset F.k (X i / Y i)
  have card : S.card ≤ Fintype.card ι * F.k :=
    Finset.card_biUnion_le_card_mul _ _ _ fun _ _ =>
      (Multiset.toFinset_card_le _).trans (Polynomial.card_nthRoots _ _)
  have mem (r : Qbar) : r ∈ S ↔ ∃ i, r ^ F.k = X i / Y i := by
    simp [S, Polynomial.mem_nthRootsFinset F.k_pos]
  have ok (r : Qbar) (hr : r ∈ S) : OK' r := by
    obtain ⟨i,eq⟩ := (mem r).mp hr
    exact avoids' fam i eq
  refine ⟨S ∪ S.image Inv.inv, ?_, ?_, ?_, ?_⟩
  · exact fun i r h => Finset.mem_union_left _ ((mem r).mpr ⟨i,h⟩)
  · rw [two_mul]
    exact (Finset.card_union_le _ _).trans
      (Nat.add_le_add card (Finset.card_image_le.trans card))
  · intro r hr
    simp only [Finset.mem_union, Finset.mem_image] at hr
    rcases hr with h|⟨r,h,rfl⟩
    · exact ok r h
    · exact (ok r h).inv
  · intro r hr σ
    have map (z : Qbar) (hz : z ∈ S) : σ z ∈ S := by
      obtain ⟨i,eq⟩ := (mem z).mp hz
      rw [mem, ← map_pow, eq]
      exact fam.map σ i
    simp only [Finset.mem_union, Finset.mem_image] at hr ⊢
    rcases hr with h|⟨r,h,rfl⟩
    · exact ⟨fun _ => .inl (map _ h), fun _ => .inr ⟨_, map _ h, rfl⟩⟩
    · rw [map_inv₀, inv_inv]
      exact ⟨fun _ => .inr ⟨_, map _ h, rfl⟩, fun _ => .inl (map _ h)⟩

/-- FiberGlobal.lean:100 -/
theorem arch_pow' (F : Fiber) (z : ℂ) :
    ‖z‖ ^ ((2:ℝ)/F.s.n) = ‖z ^ F.k‖ ^ (2 / F.d) := by
  have kn : (F.k : ℝ) ≠ 0 := by exact_mod_cast F.k_pos.ne'
  rw [norm_pow, ← rpow_natCast_mul (norm_nonneg _), d, ← div_div,
    ← mul_div_assoc, mul_div_cancel₀ _ kn]

/-- FiberGlobal.lean:106 -/
structure Roots' (F : Fiber) (X Y : Qbar) where
  a : Bool → Qbar
  b : Bool → Qbar
  ha : ∀ i, (a i)^F.k = X
  hb : ∀ i, (b i)^F.k = Y
  mate : a false / b false = F.mate (a true / b true)

/-- FiberGlobal.lean:113 -/
theorem roots' (F : Fiber) (X Y : Qbar) : Nonempty (Roots' F X Y) := by
  obtain ⟨a,ha⟩ := IsAlgClosed.exists_pow_nat_eq X F.k_pos
  obtain ⟨b,hb⟩ := IsAlgClosed.exists_pow_nat_eq Y F.k_pos
  refine ⟨⟨fun i => bif i then a else F.mate a, fun _ => b, ?_, fun _ => hb, ?_⟩⟩
  · rintro (_|_) <;> simp [mate_pow, ha]
  · unfold mate; split <;> simp [neg_div]

/-- FiberGlobal.lean:120 `localPair`, for `four` and `Input'`. -/
theorem localPair' {M j : ℝ} (h : four.Valid M j) (p : Nat.Primes)
    (σ : Qbar →+* PadicAlgCl p.val) {X Y : Qbar} (rt : Roots' four X Y) {g : ℝ}
    (inp : Input' M j (σ X) (σ Y) g) :
    ∃ f : Bool → ℝ,
      (∀ i, four.s.Local p four.q (σ (rt.a i) / σ (rt.b i)) (f i) ∧
        four.s.padMin (σ (rt.a i)) (σ (rt.b i)) = 0) ∧
      2 * (g - four.loss p.val) ≤ ∑ i, f i := by
  have xa i : (σ (rt.a i))^four.k = σ X := by rw [← map_pow, rt.ha]
  have xb i : (σ (rt.b i))^four.k = σ Y := by rw [← map_pow, rt.hb]
  obtain ⟨a,b,ha,hb,ge⟩ :=
    inp.gain h (show (σ (rt.a true) / σ (rt.b true))^four.k = σ X / σ Y
      from by rw [div_pow, xa, xb])
  refine ⟨fun i => bif i then a else b, fun i => ⟨?_, inp.padMin (xa i) (xb i)⟩, ?_⟩
  · cases i
    · have mapMate (z : Qbar) : σ (four.mate z) = four.mate (σ z) := by
        unfold mate
        split <;> simp
      rw [← map_div₀, rt.mate, mapMate, map_div₀]
      exact hb
    · exact ha
  · rw [Fintype.sum_bool]
    exact ge

/-- `Fiber.bound` (FiberGlobal.lean:144) for `four` with `Input'` (proof copied). -/
theorem bound' [Fintype ι] [Nonempty ι] {M j : ℝ}
    (global : Global Shape.Local) (h : four.Valid M j) (fam : four.Family X Y)
    {A G : ℝ} {g : Nat.Primes → ℝ} (sum : HasPrimeSum g G)
    (big : 9 ≤ A)
    (atInfinity : ∀ (σ : Qbar →+* ℂ) i, four.arch (σ (X i)) (σ (Y i)) ≤ A)
    (atFinite : ∀ (p : Nat.Primes) (σ : Qbar →+* PadicAlgCl p.val),
      ∃ u : ι → ℝ, (∀ i, Input' M j (σ (X i)) (σ (Y i)) (u i)) ∧
        Fintype.card ι * g p ≤ ∑ i, u i) :
    G ≤ A + four.expense (Fintype.card ι) := by
  let t (i : ι) := (roots' four (X i) (Y i)).some
  let a (i : ι × Bool) := (t i.1).a i.2
  let b (i : ι × Bool) := (t i.1).b i.2
  obtain ⟨w,hw⟩ := four.s.exists_root Qbar
  obtain ⟨R,mem,card,avoid,stable⟩ := envelope' fam w
  have ab (i : ι × Bool) : a i / b i ∈ R := by
    apply mem i.1
    unfold a b
    rw [div_pow, Roots'.ha, Roots'.hb]
  have net := sum.sub sum_loss4
  rw [expense, ← add_assoc, ← add_assoc, ← sub_le_iff_le_add, ← net.eq]
  refine (global four.s w R a b four.q A _ _ hw stable avoid ab four.one_lt_q
    net.fin HasPrimeSum.zero.fin ?_ ?_ (by rwa [HasPrimeSum.zero.eq, add_zero])).trans ?_
  · intro i σ
    unfold a b
    rw [arch_pow', arch_pow', ← map_pow, ← map_pow, Roots'.ha, Roots'.hb]
    exact atInfinity σ i.1
  · intro p σ
    obtain ⟨u,inp,ge⟩ := atFinite p σ
    choose f loc total using fun i => localPair' h p σ (t i) (inp i)
    refine ⟨fun i => f i.1 i.2,
      fun i => ⟨(loc _ _).1, (loc _ _).2.le⟩, ?_⟩
    have e (i : ι × Bool) : four.s.padMin (σ (a i)) (σ (b i)) = 0 := (loc _ _).2
    simp only [e, add_zero, Fintype.card_prod, Fintype.card_bool]
    rw [Fintype.sum_prod_type]
    refine le_trans ?_ (Finset.sum_le_sum (fun i _ => total i))
    rw [← Finset.mul_sum, Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
    push_cast
    linarith only [ge]
  · have n_pos := four.s.n_pos
    have c_pos : 0 < R.card := Finset.card_pos.mpr ⟨_,ab (Classical.ofNonempty)⟩
    gcongr
    rw [d, div_le_iff₀ (by norm_num : (0:ℝ)<2)]
    have le : (R.card : ℝ) ≤ 2 * (Fintype.card ι * four.k : ℝ) := by exact_mod_cast card
    linarith only [mul_le_mul_of_nonneg_left le (Nat.cast_nonneg four.s.n)]

end FermatGauss

#print axioms FermatGauss.Input'.gain
#print axioms FermatGauss.bound'
