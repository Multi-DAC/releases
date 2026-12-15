/-
FermatGaussFull.lean — gaussfeas lane, 2026-12-15. FermatGaussPatch.lean (engine patch, proved)
+ the ℤ[i] part of FermatGaussSkeleton.lean, so that `Diff.bound` rests only on the Gaussian
obligations. All obligations proved here (no sorry), plus the corollary Triple.false_of_large.
Not part of OpenAI's repo.
-/
import OAI.NumberTheory.Beal.Cyclic.FiberNumbers
import OAI.NumberTheory.Beal.Cyclic.LocalRoot
import OAI.NumberTheory.Beal.Cyclic.Bridge
import OAI.NumberTheory.Beal.Cyclic.LocalEstimate
import OAI.NumberTheory.Beal.SpectralBound.Inequality
import OAI.NumberTheory.Beal.Numerics
import Mathlib.NumberTheory.Zsqrtd.GaussianInt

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

theorem global : Global Shape.Local := global_of_spectral @Spectral.inequality localBridge

theorem valid5 : four.Valid 5 0.56758 := by
  constructor <;> simp [unitGain, Fiber.q, minM, Fiber.s, Shape.score, Shape.weightLog, same, cap] <;>
    beal_num

theorem enough192 :
    log 2 + 0.56758 * log 2 + log 2 + four.expense 2 ≤
      (0.56758 / 2 - 1 / 4) * (192 * log 2) := by
  simp [expense, Fiber.s, Shape.delta, Shape.e, d_four, budget, Fiber.q, totalLoss]
  beal_num

/-- Control: the same chain cannot give 2^191. -/
theorem not_enough191 :
    (0.56758 / 2 - 1 / 4) * (191 * log 2) <
      log 2 + 0.56758 * log 2 + log 2 + four.expense 2 := by
  simp [expense, Fiber.s, Shape.delta, Shape.e, d_four, budget, Fiber.q, totalLoss]
  beal_num

/-! ## ℤ[i] -/

/-- The two embeddings attached to `f`: `f` and `f ∘ conj`. -/
def emb {K : Type*} [CommRing K] (f : GaussianInt →+* K) (b : Bool) : GaussianInt →+* K :=
  bif b then f else f.comp (starRingEnd GaussianInt)

/-- The prime above 2. -/
def pi1 : GaussianInt := ⟨1, 1⟩

def I' : GaussianInt := ⟨0, 1⟩

theorem I_sq : I' * I' = -1 := by ext <;> simp [I']

theorem pi1_sq : pi1 * pi1 = 2 * I' := by ext <;> simp [pi1, I']

theorem expand (a : GaussianInt) : a = (a.re : GaussianInt) + (a.im : GaussianInt) * I' := by
  ext <;> simp [I']

theorem root {K : Type*} [Field K] (f : GaussianInt →+* K) : Shape.square.Root (f I') := by
  simp only [Shape.Root, Shape.e, Nat.cast_zero, zero_mul, add_zero]
  rw [sq, ← map_mul, I_sq, map_neg, map_one]; ring

theorem vd_two : Shape.square.vd 2 = 1 := by simp [Shape.vd, Shape.wild, Shape.n]
theorem vd_ne {p : ℕ} (h : p ≠ 2) : Shape.square.vd p = 0 := by
  simp [Shape.vd, Shape.wild, Shape.n, h]

/-- Jets of ℤ[i] lose `square.vd p` (FermatEis.basic with the square root i). -/
theorem gbasic {p : ℕ} [Fact p.Prime] (g : GaussianInt →+* PadicAlgCl p) (a : GaussianInt) :
    JBound (g a) 0 (-Shape.square.vd p) := by
  have int (z : ℤ) : JBound (z : PadicAlgCl p) 0 (-Shape.square.vd p) :=
    (JBound.intCast z).mono le_rfl (neg_nonpos.mpr (Shape.square.vd_nonneg p))
  rw [expand a, map_add, map_mul, map_intCast, map_intCast]
  exact (int a.re).add (by simpa using (int a.im).mul (root g).jet.bound)

theorem map_ne {p : ℕ} [Fact p.Prime] (g : GaussianInt →+* PadicAlgCl p) {z : GaussianInt}
    (hz : z ≠ 0) : g z ≠ 0 := by
  intro h
  have hn : ((z.norm : ℤ) : PadicAlgCl p) = g z * g (star z) := by
    rw [← map_mul, ← Zsqrtd.norm_eq_mul_conj, map_intCast]
  rw [h, zero_mul] at hn
  exact (GaussianInt.norm_pos.mpr hz).ne' (by exact_mod_cast hn)

theorem val_sum {p : ℕ} [Fact p.Prime] (g : GaussianInt →+* PadicAlgCl p) {b : GaussianInt}
    (hb : b ≠ 0) {x y : ℝ} (hx : VExact p (g b) x) (hy : VExact p (g (star b)) y) :
    x + y = padicValInt p b.norm := by
  have h := hx.mul hy
  rw [← map_mul, ← Zsqrtd.norm_eq_mul_conj, map_intCast] at h
  exact h.unique (VExact.intCast (GaussianInt.norm_pos.mpr hb).ne')

/-- The jet of 1+i at p = 2: valuation 1/2, loss 3/2. -/
theorem jet_pi1 {p : ℕ} [Fact p.Prime] (g : GaussianInt →+* PadicAlgCl p) (h2 : p = 2) :
    JExact (g pi1) (1/2) (1/2 - 3/2) := by
  subst h2
  have v2 : VExact 2 ((g pi1) ^ 2) 1 := by
    rw [← map_pow, sq, pi1_sq, map_mul, map_ofNat]
    have := (VExact.two (p := 2)).mul (root g).padicUnit
    simpa using this
  have hv : VExact 2 (g pi1) (1/2) := by
    have := v2.of_pow (by norm_num)
    simpa using this
  have := (gbasic g pi1).exact hv
  rw [vd_two] at this
  exact this.mono (by norm_num)

theorem jet_zero {p : ℕ} [Fact p.Prime] (g : GaussianInt →+* PadicAlgCl p) {a : GaussianInt}
    (ha : VExact p (g a) 0) : JExact (g a) 0 (0 - (1 + Shape.square.vd p / 2)) :=
  ((gbasic g a).exact ha).mono (by linarith [Shape.square.vd_le p])

theorem sub_star_eq (b : GaussianInt) : b - star b = (b.im : GaussianInt) * (2 * I') := by
  ext <;> simp [I'] <;> ring

theorem split2 (b : GaussianInt) (h : (2:ℤ) ∣ b.re + b.im) :
    b = pi1 * ⟨(b.re + b.im) / 2, (b.im - b.re) / 2⟩ := by
  obtain ⟨k, hk⟩ := h
  ext <;> simp [pi1] <;> omega

theorem splitp (b : GaussianInt) (p : ℤ) (hr : p ∣ b.re) (hi : p ∣ b.im) :
    b = (p : GaussianInt) * ⟨b.re / p, b.im / p⟩ := by
  ext <;> simp [Int.mul_ediv_cancel' hr, Int.mul_ediv_cancel' hi]

theorem two_dvd (b : GaussianInt) (h : (2:ℤ) ∣ b.norm) : (2:ℤ) ∣ b.re + b.im := by
  have e : b.norm = (b.re + b.im) ^ 2 - 2 * (b.re * b.im) := by rw [Zsqrtd.norm_def]; ring
  rw [e] at h
  have h2 : (2:ℤ) ∣ (b.re + b.im) ^ 2 := by
    have := dvd_add h (dvd_mul_right 2 (b.re * b.im))
    simpa using this
  exact Int.Prime.dvd_pow' Nat.prime_two h2

theorem p_dvd_re (b : GaussianInt) {p : ℕ} (hp : p.Prime) (hN : (p:ℤ) ∣ b.norm)
    (hd : (p:ℤ) ∣ b.im) : (p:ℤ) ∣ b.re := by
  have e : b.re * b.re = b.norm - b.im * b.im := by rw [Zsqrtd.norm_def]; ring
  have h : (p:ℤ) ∣ b.re * b.re := by
    rw [e]
    exact dvd_sub hN (dvd_mul_of_dvd_left hd _)
  rcases (Nat.prime_iff_prime_int.mp hp).dvd_or_dvd h with h | h <;> exact h

theorem norm_pi1 : pi1.norm = 2 := by simp [pi1, Zsqrtd.norm_def]

/-- Strong induction on the norm (FermatEis.eis_jet_core with 1+i for √-3 and 2i for im·√-3). -/
theorem gauss_jet_core {p : ℕ} [Fact p.Prime] (g : GaussianInt →+* PadicAlgCl p) (m : ℕ) :
    ∀ b : GaussianInt, b.norm.toNat = m → b ≠ 0 →
    ∃ s : ℝ, JExact (g b) s (s - (1 + Shape.square.vd p / 2)) ∧ (s = 0 ∨ 1/2 ≤ s) ∧
      (p ≠ 2 → s = 0 ∨ 1 ≤ s) := by
  induction m using Nat.strong_induction_on with
  | _ m ih =>
  intro b hm hb
  have hp := (Fact.out : p.Prime)
  have hsb : star b ≠ 0 := star_ne_zero.mpr hb
  obtain ⟨x, hx⟩ := VExact.exists (p := p) (map_ne g hb)
  obtain ⟨y, hy⟩ := VExact.exists (p := p) (map_ne g hsb)
  have x0 : 0 ≤ x := hx.bound_iff.mp (gbasic g b).val
  have y0 : 0 ≤ y := hy.bound_iff.mp (gbasic g (star b)).val
  have hsum := val_sum g hb hx hy
  have Npos := GaussianInt.norm_pos.mpr hb
  have vdn := Shape.square.vd_nonneg p
  have vdl := Shape.square.vd_le p
  by_cases hx0 : x = 0
  · subst hx0
    exact ⟨0, jet_zero g hx, .inl rfl, fun _ => .inl rfl⟩
  by_cases hy0 : y = 0
  · subst hy0
    have jy := jet_zero g hy
    have jN := JExact.intCast (p := p) Npos.ne'
    rw [← map_intCast g, Zsqrtd.norm_eq_mul_conj, map_mul] at jN
    have jN' := jN.mono (show (padicValInt p b.norm : ℝ) - (1 + Shape.square.vd p / 2) ≤
      (padicValInt p b.norm : ℝ) - 1 by linarith)
    have jb := jN'.div_loss jy
    rw [mul_div_cancel_right₀ _ jy.val.ne, sub_zero] at jb
    refine ⟨_, jb, ?_, fun _ => ?_⟩
    · rcases Nat.eq_zero_or_pos (padicValInt p b.norm) with h | h
      · left; simp [h]
      · right
        have : (1:ℝ) ≤ (padicValInt p b.norm : ℝ) := by exact_mod_cast h
        linarith
    · rcases Nat.eq_zero_or_pos (padicValInt p b.norm) with h | h
      · left; simp [h]
      · right; exact_mod_cast h
  have xp : 0 < x := lt_of_le_of_ne x0 (Ne.symm hx0)
  have yp : 0 < y := lt_of_le_of_ne y0 (Ne.symm hy0)
  have hN : (p:ℤ) ∣ b.norm := by
    by_contra hnd
    have := padicValInt.eq_zero_of_not_dvd hnd
    rw [this, Nat.cast_zero] at hsum
    linarith
  by_cases h2 : p = 2
  · subst h2
    have h2N : (2:ℤ) ∣ b.norm := by exact_mod_cast hN
    set b' : GaussianInt := ⟨(b.re + b.im) / 2, (b.im - b.re) / 2⟩ with hb'
    have e := split2 b (two_dvd b h2N)
    rw [← hb'] at e
    have b'0 : b' ≠ 0 := by rintro h; rw [h, mul_zero] at e; exact hb e
    have hN' : b.norm = 2 * b'.norm := by rw [e, Zsqrtd.norm_mul, norm_pi1]
    have Np' := GaussianInt.norm_pos.mpr b'0
    obtain ⟨s', js, -, -⟩ := ih b'.norm.toNat (by omega) b' rfl b'0
    have jr := jet_pi1 g rfl
    rw [vd_two] at js
    have jr' : JExact (g pi1) (1/2) (1/2 - (1 + 1/2)) := by
      convert jr using 2; norm_num
    have jb := jr'.mul_loss js
    rw [← map_mul, ← e] at jb
    refine ⟨1/2 + s', by rw [vd_two]; exact jb, .inr ?_, fun h => absurd rfl h⟩
    linarith [js.val.bound_iff.mp (gbasic g b').val]
  · have hv0 := vd_ne h2
    have hd : (p:ℤ) ∣ b.im := by
      by_contra hnd
      have hd0 : b.im ≠ 0 := by rintro h; exact hnd (h ▸ dvd_zero _)
      have v0 : padicValInt p b.im = 0 := padicValInt.eq_zero_of_not_dvd hnd
      have v2i : VExact p (g (2 * I')) 0 := by
        rw [map_mul, map_ofNat]
        have := (VExact.two (p := p)).mul (root g).padicUnit
        simpa [h2] using this
      have hv := (VExact.intCast (p := p) hd0).mul v2i
      rw [v0, Nat.cast_zero, add_zero] at hv
      have hb'' : VBound p (g b - g (star b)) (min x y) := hx.bound.sub_min hy.bound
      rw [← map_sub, sub_star_eq, map_mul, map_intCast] at hb''
      have := hv.bound_iff.mp hb''
      have : 0 < min x y := lt_min xp yp
      linarith
    have hc := p_dvd_re b hp hN hd
    set b' : GaussianInt := ⟨b.re / p, b.im / p⟩ with hb'
    have e := splitp b p hc hd
    rw [← hb'] at e
    have b'0 : b' ≠ 0 := by rintro h; rw [h, mul_zero] at e; exact hb e
    have hN' : b.norm = (p:ℤ)^2 * b'.norm := by rw [e, Zsqrtd.norm_mul, Zsqrtd.norm_intCast]; ring
    have Np' := GaussianInt.norm_pos.mpr b'0
    have p2 : (4:ℤ) ≤ (p:ℤ)^2 := by
      have : (2:ℤ) ≤ p := by exact_mod_cast hp.two_le
      nlinarith
    obtain ⟨s', js, -, -⟩ := ih b'.norm.toNat (by
      have : b'.norm < b.norm := by nlinarith
      omega) b' rfl b'0
    rw [hv0, zero_div, add_zero] at js ⊢
    have jb := (JExact.self (p := p)).mul_loss js
    rw [show ((p : ℕ) : PadicAlgCl p) = g ((p:ℤ) : GaussianInt) by simp, ← map_mul, ← e] at jb
    refine ⟨1 + s', by simpa using jb, .inr ?_, fun _ => .inr ?_⟩ <;>
      linarith [js.val.bound_iff.mp (gbasic g b').val]


/-- A root of `w² + 1 = 0` (`Shape.square.Root`) lifts to `ℤ[i] →+* K` (via `Zsqrtd.lift`). -/
theorem lift_i {K : Type*} [Field K] {w : K} (hw : Shape.square.Root w) :
    ∃ f : GaussianInt →+* K, f ⟨0, 1⟩ = w := by
  refine ⟨Zsqrtd.lift ⟨w, ?_⟩, ?_⟩
  · simp only [Shape.Root, Shape.e, Nat.cast_zero, zero_mul, add_zero] at hw
    push_cast; linear_combination hw
  · rw [Zsqrtd.lift_apply_apply]; simp

/-- Gaussian `eis_jet`: loss 1 away from 2, loss 3/2 at 2 (3/2 is attained by (1+i)^odd:
v(1+i) = 1/2 while `Root.jet` only gives v(D i) ≥ -1 = -square.vd 2). -/
theorem gauss_jet {p : ℕ} [Fact p.Prime] (g : GaussianInt →+* PadicAlgCl p) {b : GaussianInt}
    (hb : b ≠ 0) :
    ∃ s : ℝ, JExact (g b) s (s - (1 + Shape.square.vd p / 2)) ∧ (s = 0 ∨ 1/2 ≤ s) ∧
      (p ≠ 2 → s = 0 ∨ 1 ≤ s) ∧ (p = 2 → IsCoprime b pi1 → s = 0) := by
  obtain ⟨s, js, h1, h2⟩ := gauss_jet_core g _ b rfl hb
  refine ⟨s, js, h1, h2, fun hp2 c => ?_⟩
  obtain ⟨u, v, eq⟩ := c
  have jr := jet_pi1 g hp2
  have le := ((gbasic g u).val.mul js.val.bound).add_min ((gbasic g v).val.mul jr.val.bound)
  rw [zero_add, zero_add, ← map_mul, ← map_mul, ← map_add, eq, map_one] at le
  have := VExact.one.bound_iff.mp le
  rcases h1 with h1 | h1
  · exact h1
  · exfalso
    have : min s (1/2 : ℝ) = 1/2 := min_eq_right h1
    linarith

/-- n-th powers pay tax `square.vd p` in the patched sense; loss-1 jets where needed for `T`. -/
theorem pays_pow {p : ℕ} [Fact p.Prime] (g : GaussianInt →+* PadicAlgCl p) {n : ℕ} (hn : 5 ≤ n)
    {b : GaussianInt} (hb : b ≠ 0) :
    ∃ x : ℝ, Pays' (g (b ^ n)) x (Shape.square.vd p) ∧ (p ≠ 2 → x = 0 ∨ 5 ≤ x) ∧
      (p = 2 → IsCoprime b pi1 → x = 0) ∧
      ((p ≠ 2 ∨ IsCoprime b pi1) → JExact (g (b ^ n)) x (x - 1)) := by
  obtain ⟨s, js, h1, h2, h3⟩ := gauss_jet g hb
  have jn := js.pow_loss n
  rw [← map_pow] at jn
  have nR : (5:ℝ) ≤ n := by exact_mod_cast hn
  have vdn := Shape.square.vd_nonneg p
  have vdl := Shape.square.vd_le p
  have s0 : 0 ≤ s := by rcases h1 with h | h <;> linarith
  -- unit case: the basic jet, loss square.vd p ≤ 1
  have unit (hs : s = 0) : JExact (g (b ^ n)) 0 (-Shape.square.vd p) := by
    have hv := jn.val
    rw [hs, mul_zero] at hv
    exact (gbasic g (b ^ n)).exact hv
  refine ⟨n * s, ⟨by positivity, jn.val, ?_, vdl⟩, ?_, ?_, ?_⟩
  · rcases h1 with hs | hs
    · have u := unit hs
      rw [hs, mul_zero, zero_div, add_zero, zero_sub]
      exact u
    · refine jn.mono ?_
      rw [d_four]
      by_cases hp : p = 2
      · rw [hp, vd_two] at *
        nlinarith
      · rw [vd_ne hp]
        rcases h2 hp with h | h
        · linarith
        · nlinarith
  · intro hp
    rcases h2 hp with h | h
    · left; rw [h, mul_zero]
    · right; nlinarith
  · intro hp c
    rw [h3 hp c, mul_zero]
  · rintro (hp | c)
    · rw [vd_ne hp, zero_div, add_zero] at jn
      exact jn
    · by_cases hp : p = 2
      · have hs := h3 hp c
        have u := unit hs
        rw [hs, mul_zero, zero_sub]
        exact u.mono (by linarith)
      · rw [vd_ne hp, zero_div, add_zero] at jn
        exact jn


theorem gnorm_pow (z : GaussianInt) (n : ℕ) : (z ^ n).norm = z.norm ^ n := by
  induction n with
  | zero => simp [Zsqrtd.norm_one]
  | succ n ih => rw [pow_succ, Zsqrtd.norm_mul, ih, pow_succ]

/-- Copy of FermatEis.cop with `gbasic`. -/
theorem gcop {p : ℕ} [Fact p.Prime] (g : GaussianInt →+* PadicAlgCl p) {a b : GaussianInt}
    {x y : ℝ} (c : IsCoprime a b) (ha : VExact p (g a) x) (hb : VExact p (g b) y) :
    min x y = 0 := by
  obtain ⟨u, v, eq⟩ := c
  have le := ((gbasic g u).val.mul ha.bound).add_min ((gbasic g v).val.mul hb.bound)
  rw [zero_add, zero_add, ← map_mul, ← map_mul, ← map_add, eq, map_one] at le
  exact le_antisymm (VExact.one.bound_iff.mp le) (le_min
    (ha.bound_iff.mp (gbasic g a).val)
    (hb.bound_iff.mp (gbasic g b).val))


theorem ex_hom {K : Type*} [CommRing K] (h : GaussianInt →+* K) (z : GaussianInt) :
    h z = z.re + z.im * h I' := by
  conv_lhs => rw [expand z]
  simp

/-- A ring hom out of ℤ[i] into a field is `f` or `f ∘ conj` (as FermatEis.options). -/
theorem options {K : Type*} [Field K] (f g : GaussianInt →+* K) :
    g = f ∨ g = f.comp (starRingEnd GaussianInt) := by
  by_cases eq : g I' = f I'
  · exact .inl (RingHom.ext fun z => by rw [ex_hom g z, ex_hom f z, eq])
  · right
    have e := ((root f).cases (root g)).resolve_left eq
    refine RingHom.ext fun z => ?_
    rw [RingHom.comp_apply, starRingEnd_apply, ex_hom g z, ex_hom f (star z), e]
    simp only [Shape.e, Nat.cast_zero, sub_zero, Zsqrtd.re_star, Zsqrtd.im_star, Int.cast_neg]
    ring

theorem map_emb (f : GaussianInt →+* Qbar) (σ : Qbar →+* Qbar) (i : Bool) :
    ∃ j, σ.comp (emb f i) = emb f j := by
  rcases options f (σ.comp f) with h | h
  · refine ⟨i, ?_⟩
    cases i
    · simp only [emb, Bool.cond_false]
      rw [← RingHom.comp_assoc, h]
    · simpa [emb] using h
  · refine ⟨!i, ?_⟩
    cases i
    · simp only [emb, Bool.cond_false, Bool.not_false, Bool.cond_true]
      rw [← RingHom.comp_assoc, h, RingHom.comp_assoc]
      ext z
      simp
    · simpa [emb] using h

theorem emb_ne {K : Type*} [Field K] [CharZero K] (f : GaussianInt →+* K) (i : Bool)
    {z : GaussianInt} (hz : z ≠ 0) : emb f i z ≠ 0 := by
  intro h
  have hn : ((z.norm : ℤ) : K) = emb f i z * emb f i (star z) := by
    rw [← map_mul, ← Zsqrtd.norm_eq_mul_conj, map_intCast]
  rw [h, zero_mul] at hn
  exact (GaussianInt.norm_pos.mpr hz).ne' (by exact_mod_cast hn)

/-- At every complex place `‖g z‖² = N z`. -/
theorem norm_emb (g : GaussianInt →+* ℂ) (z : GaussianInt) : ‖g z‖ ^ 2 = (z.norm : ℝ) := by
  have sw : (starRingEnd ℂ) (g z) = g (star z) := by
    rcases options g ((starRingEnd ℂ).comp g) with h | h
    · exact absurd (congrArg (fun φ => φ I') h) (by simpa using (root g).conj_ne)
    · exact congrArg (fun φ => φ z) h
  have e : (((‖g z‖ ^ 2 : ℝ)) : ℂ) = ((z.norm : ℝ) : ℂ) := by
    rw [← Complex.normSq_eq_norm_sq, ← Complex.mul_conj, sw, ← map_mul,
      ← Zsqrtd.norm_eq_mul_conj, map_intCast]
    simp
  exact_mod_cast e

theorem parallelogram (a b : GaussianInt) :
    (a + b).norm + (a - b).norm = 2 * a.norm + 2 * b.norm := by
  simp only [Zsqrtd.norm_def, Zsqrtd.re_add, Zsqrtd.im_add, Zsqrtd.re_sub, Zsqrtd.im_sub]; ring

theorem gnorm_add_le (a b : GaussianInt) : (a + b).norm ≤ 2 * a.norm + 2 * b.norm := by
  have := parallelogram a b; have := GaussianInt.norm_nonneg (a - b); linarith

theorem gnorm_sub_le (a b : GaussianInt) : (a - b).norm ≤ 2 * a.norm + 2 * b.norm := by
  have := parallelogram a b; have := GaussianInt.norm_nonneg (a + b); linarith

/-- `u^n - v^n = t^n`, `u, v` coprime, `t` prime to `1 + i`. -/
structure Diff where
  n : ℕ
  u : GaussianInt
  v : GaussianInt
  t : GaussianInt
  prime : n.Prime
  five : 5 ≤ n
  u0 : u ≠ 0
  v0 : v ≠ 0
  t0 : t ≠ 0
  cuv : IsCoprime u v
  t2 : IsCoprime t pi1
  eqn : u ^ n - v ^ n = t ^ n

namespace Diff

variable (D : Diff)

def U : GaussianInt := D.u ^ D.n
def V : GaussianInt := D.v ^ D.n
def T : GaussianInt := D.t ^ D.n

def Nmax : ℝ := max (D.U.norm : ℝ) (D.V.norm : ℝ)

theorem U0 : D.U ≠ 0 := pow_ne_zero _ D.u0
theorem V0 : D.V ≠ 0 := pow_ne_zero _ D.v0
theorem UV : D.U ≠ D.V := by
  intro h
  have := D.eqn
  rw [← U, ← V, h, sub_self] at this
  exact pow_ne_zero _ D.t0 this.symm

theorem Nmax_pos : 0 < D.Nmax :=
  lt_of_lt_of_le (by exact_mod_cast GaussianInt.norm_pos.mpr D.U0) (le_max_left _ _)

theorem family (f : GaussianInt →+* Qbar) :
    four.Family (fun i => emb f i D.U) (fun i => emb f i D.V) := by
  refine ⟨fun i => emb_ne f i D.U0, fun i => emb_ne f i D.V0, fun i h => ?_, nofun, ?_⟩
  · rw [← sub_eq_zero, ← map_sub] at h
    exact emb_ne f i (show D.U - D.V ≠ 0 from sub_ne_zero.mpr D.UV) h
  · intro σ i
    obtain ⟨j, hj⟩ := map_emb f σ i
    refine ⟨j, ?_⟩
    rw [map_div₀, ← RingHom.comp_apply, ← RingHom.comp_apply, hj]

theorem arch_le (f : GaussianInt →+* Qbar) (σ : Qbar →+* ℂ) (i : Bool) :
    four.arch (σ (emb f i D.U)) (σ (emb f i D.V)) ≤ log 2 + log D.Nmax / 4 := by
  have hN := D.Nmax_pos
  have key (z : GaussianInt) (hz : (z.norm : ℝ) ≤ D.Nmax) :
      ‖σ (emb f i z)‖ ^ ((1:ℝ) / 2) ≤ D.Nmax ^ ((1:ℝ) / 4) := by
    have e := norm_emb (σ.comp (emb f i)) z
    rw [RingHom.comp_apply] at e
    calc ‖σ (emb f i z)‖ ^ ((1:ℝ) / 2) = (‖σ (emb f i z)‖ ^ 2) ^ ((1:ℝ) / 4) := by
          rw [← Real.rpow_natCast, ← Real.rpow_mul (norm_nonneg _)]; norm_num
      _ ≤ D.Nmax ^ ((1:ℝ) / 4) := by
          rw [e]; exact Real.rpow_le_rpow (by exact_mod_cast GaussianInt.norm_nonneg z) hz
            (by norm_num)
  have pos (z : GaussianInt) (hz : z ≠ 0) : 0 < ‖σ (emb f i z)‖ ^ ((1:ℝ) / 2) :=
    Real.rpow_pos_of_pos (norm_pos_iff.mpr ((map_ne_zero σ).mpr (emb_ne f i hz))) _
  unfold Fiber.arch
  rw [show (2:ℝ) / four.d = 1 / 2 by norm_num [d_four]]
  have h1 := key D.U (le_max_left _ _)
  have h2 := key D.V (le_max_right _ _)
  calc log (‖σ (emb f i D.U)‖ ^ ((1:ℝ) / 2) + ‖σ (emb f i D.V)‖ ^ ((1:ℝ) / 2))
      ≤ log (2 * D.Nmax ^ ((1:ℝ) / 4)) :=
        log_le_log (add_pos (pos _ D.U0) (pos _ D.V0)) (by linarith)
    _ = log 2 + log D.Nmax / 4 := by
        rw [log_mul (by norm_num) (by positivity), log_rpow hN]; ring

theorem finite (f : GaussianInt →+* Qbar) (p : Nat.Primes) (σ : Qbar →+* PadicAlgCl p.val) :
    ∃ w : Bool → ℝ,
      (∀ i, Input' 5 0.56758 (σ (emb f i D.U)) (σ (emb f i D.V)) (w i)) ∧
      (Fintype.card Bool : ℝ) *
          (0.56758 * ((D.n : ℝ) * padicValInt p.val D.t.norm / 2) - Shape.square.vd p.val) ≤
        ∑ i, w i := by
  let g (i : Bool) : GaussianInt →+* PadicAlgCl p.val := σ.comp (emb f i)
  choose xu hu using fun i => pays_pow (g i) D.five D.u0
  choose xv hv using fun i => pays_pow (g i) D.five D.v0
  choose xt ht using fun i => pays_pow (g i) D.five D.t0
  have cUV : IsCoprime D.U D.V := D.cuv.pow
  have diff (i : Bool) : σ (emb f i D.U) - σ (emb f i D.V) = g i (D.t ^ D.n) := by
    rw [← map_sub, ← map_sub, U, V, D.eqn]; rfl
  refine ⟨fun i => 0.56758 * xt i - Shape.square.vd p.val, fun i => ?_, ?_⟩
  · refine .mk (hu i).1 (hv i).1 (gcop (g i) cUV (hu i).1.val (hv i).1.val) ?_ ?_
      (Shape.square.vd_nonneg _) le_rfl
    · rw [diff]; exact (ht i).2.2.2 (.inr D.t2)
    · by_cases h2 : p.val = 2
      · exact .inl ((ht i).2.2.1 h2 D.t2)
      · exact (ht i).2.1 h2
  · have hT : D.t ^ D.n ≠ 0 := pow_ne_zero _ D.t0
    have e0 := val_sum (g true) hT (ht true).1.val (ht false).1.val
    have e : xt true + xt false = (D.n : ℝ) * padicValInt p.val D.t.norm := by
      rw [e0, gnorm_pow]
      simp only [padicValInt, Int.natAbs_pow]
      rw [padicValNat.pow]
      push_cast; ring
    rw [Fintype.sum_bool, Fintype.card_bool, Nat.cast_ofNat]
    linear_combination (-(0.56758:ℝ)) * e

theorem prime_sum (j : ℝ) (tpos : 0 < D.t.norm) :
    HasPrimeSum (fun p => j * ((D.n : ℝ) * padicValInt p.val D.t.norm / 2) - Shape.square.vd p.val)
      (j * ((D.n : ℝ) * log (D.t.norm : ℝ) / 2) - log 2) := by
  have qsum := HasPrimeSum.factorization D.t.norm.natAbs
  have eq : (D.t.norm.natAbs : ℝ) = D.t.norm := by
    rw [← Int.cast_natCast, Int.natAbs_of_nonneg tpos.le]
  rw [eq] at qsum
  refine ((((qsum.const_mul D.n).div_const 2).const_mul j).sub HasPrimeSum.two).congr ?_
  intro p
  rw [Nat.factorization_def _ p.property]
  rfl

/-- The instantiation (types checked): the patched `bound'` applied to the obligations. -/
theorem bound (tpos : 0 < D.t.norm) (big : 9 ≤ log 2 + log D.Nmax / 4) :
    0.56758 * ((D.n : ℝ) * log (D.t.norm : ℝ) / 2) - log 2 ≤
      log 2 + log D.Nmax / 4 + four.expense 2 := by
  obtain ⟨w, hw⟩ := Shape.square.exists_root Qbar
  obtain ⟨f, -⟩ := lift_i hw
  have h := bound' global valid5 (D.family f) (D.prime_sum _ tpos) big
    (fun σ i => D.arch_le f σ i) (fun p σ => D.finite f p σ)
  simpa [Fintype.card_bool] using h

/-- As FermatEis `Diff.le186`, with `enough192`. -/
theorem le192 {M : ℝ} (hU : (D.U.norm : ℝ) ≤ M) (hV : (D.V.norm : ℝ) ≤ M)
    (hT : M ≤ 4 * (D.T.norm : ℝ)) : M ≤ 2 ^ 192 := by
  have tpos := GaussianInt.norm_pos.mpr D.t0
  have Upos : (0:ℝ) < D.U.norm := by exact_mod_cast GaussianInt.norm_pos.mpr D.U0
  have Tpos : (0:ℝ) < D.T.norm := by
    exact_mod_cast GaussianInt.norm_pos.mpr (pow_ne_zero D.n D.t0)
  have Mpos : 0 < M := lt_of_lt_of_le Upos hU
  have hNmax : D.Nmax ≤ M := max_le hU hV
  have Nmax_pos := D.Nmax_pos
  have hlogT : log (D.T.norm : ℝ) = (D.n : ℝ) * log (D.t.norm : ℝ) := by
    rw [Diff.T, gnorm_pow, Int.cast_pow, Real.log_pow]
  have hTUV : (D.T.norm : ℝ) ≤ 4 * D.Nmax := by
    have e : D.T = D.U - D.V := by rw [Diff.T, Diff.U, Diff.V, D.eqn]
    have h1 := gnorm_sub_le D.U D.V
    rw [← e] at h1
    have h' : (D.T.norm : ℝ) ≤ 2 * D.U.norm + 2 * D.V.norm := by exact_mod_cast h1
    have := le_max_left (D.U.norm : ℝ) D.V.norm
    have := le_max_right (D.U.norm : ℝ) D.V.norm
    unfold Diff.Nmax; linarith
  have l2 := Real.log_two_gt_d9
  have log4 : log (4:ℝ) = 2 * log 2 := by
    rw [show (4:ℝ) = 2 ^ 2 by norm_num, Real.log_pow]; norm_num
  have hlogM : log M ≤ log 4 + log (D.T.norm : ℝ) := by
    rw [← Real.log_mul (by norm_num) Tpos.ne']; exact Real.log_le_log Mpos hT
  have hlogNmax : log D.Nmax ≤ log M := Real.log_le_log Nmax_pos hNmax
  rw [← Real.log_le_log_iff Mpos (by positivity),
    show log ((2:ℝ) ^ 192) = 192 * log 2 by rw [Real.log_pow]; norm_num]
  by_cases big : 9 ≤ log 2 + log D.Nmax / 4
  · have hb := D.bound tpos big
    have e := enough192
    rw [← hlogT] at hb
    linarith
  · push Not at big
    have hlogT' : log (D.T.norm : ℝ) ≤ log 4 + log D.Nmax := by
      rw [← Real.log_mul (by norm_num) Nmax_pos.ne']; exact Real.log_le_log Tpos hTUV
    linarith

end Diff

/-- A primitive Fermat triple over ℤ[i] with prime exponent n ≥ 5. -/
structure Triple where
  n : ℕ
  x : GaussianInt
  y : GaussianInt
  z : GaussianInt
  prime : n.Prime
  five : 5 ≤ n
  x0 : x ≠ 0
  y0 : y ≠ 0
  z0 : z ≠ 0
  cxy : IsCoprime x y
  cyz : IsCoprime y z
  cxz : IsCoprime x z
  eqn : x ^ n + y ^ n = z ^ n

theorem pi1_ne : pi1 ≠ 0 := by
  intro h0; have := congrArg Zsqrtd.re h0; simp [pi1] at this

/-- `1 + i` is irreducible (its norm is the prime 2). -/
theorem irr_pi1 : Irreducible pi1 := by
  refine ⟨fun h => by
      rw [← Zsqrtd.norm_eq_one_iff' (by norm_num) pi1, norm_pi1] at h; norm_num at h,
    @fun a b h => ?_⟩
  have hn := congrArg Zsqrtd.norm h
  rw [Zsqrtd.norm_mul, norm_pi1] at hn
  have a0 : a ≠ 0 := by rintro rfl; rw [zero_mul] at h; exact pi1_ne h
  have b0 : b ≠ 0 := by rintro rfl; rw [mul_zero] at h; exact pi1_ne h
  have na := GaussianInt.norm_pos.mpr a0
  have nb := GaussianInt.norm_pos.mpr b0
  rw [← Zsqrtd.norm_eq_one_iff' (by norm_num) a, ← Zsqrtd.norm_eq_one_iff' (by norm_num) b]
  by_contra hc
  push Not at hc
  have : 2 ≤ a.norm := by omega
  have : 2 ≤ b.norm := by omega
  nlinarith

theorem cop_pi1 {t : GaussianInt} (h : ¬ pi1 ∣ t) : IsCoprime t pi1 :=
  (irr_pi1.coprime_iff_not_dvd.mpr h).symm

namespace Triple

variable (S : Triple)

theorem odd : Odd S.n := S.prime.odd_of_ne_two (by have := S.five; omega)

/-- `x^n - (-y)^n = z^n`, used when `z ⊥ 1+i`. -/
def dz (h : IsCoprime S.z pi1) : Diff where
  n := S.n
  u := S.x
  v := -S.y
  t := S.z
  prime := S.prime
  five := S.five
  u0 := S.x0
  v0 := neg_ne_zero.mpr S.y0
  t0 := S.z0
  cuv := S.cxy.neg_right
  t2 := h
  eqn := by rw [Odd.neg_pow S.odd, sub_neg_eq_add, S.eqn]

/-- `z^n - y^n = x^n`, used when `x ⊥ 1+i`. -/
def dx (h : IsCoprime S.x pi1) : Diff where
  n := S.n
  u := S.z
  v := S.y
  t := S.x
  prime := S.prime
  five := S.five
  u0 := S.z0
  v0 := S.y0
  t0 := S.x0
  cuv := S.cyz.symm
  t2 := h
  eqn := by rw [← S.eqn]; ring

/-- `z^n - x^n = y^n`, used when `y ⊥ 1+i`. -/
def dy (h : IsCoprime S.y pi1) : Diff where
  n := S.n
  u := S.z
  v := S.x
  t := S.y
  prime := S.prime
  five := S.five
  u0 := S.z0
  v0 := S.x0
  t0 := S.y0
  cuv := S.cxz.symm
  t2 := h
  eqn := by rw [← S.eqn]; ring

/-- Pairwise coprimality: at most one of x, y, z is divisible by 1+i. -/
theorem two_coprime :
    (IsCoprime S.x pi1 ∧ IsCoprime S.y pi1) ∨ (IsCoprime S.x pi1 ∧ IsCoprime S.z pi1) ∨
      (IsCoprime S.y pi1 ∧ IsCoprime S.z pi1) := by
  have nu : ¬ IsUnit pi1 := irr_pi1.not_isUnit
  by_cases hx : pi1 ∣ S.x
  · have hy : ¬ pi1 ∣ S.y := fun hy => nu (S.cxy.isUnit_of_dvd' hx hy)
    have hz : ¬ pi1 ∣ S.z := fun hz => nu (S.cxz.isUnit_of_dvd' hx hz)
    exact .inr (.inr ⟨cop_pi1 hy, cop_pi1 hz⟩)
  · by_cases hy : pi1 ∣ S.y
    · have hz : ¬ pi1 ∣ S.z := fun hz => nu (S.cyz.isUnit_of_dvd' hy hz)
      exact .inr (.inl ⟨cop_pi1 hx, cop_pi1 hz⟩)
    · exact .inl ⟨cop_pi1 hx, cop_pi1 hy⟩

end Triple

/-- Target: an explicit height bound. Choose `t` prime to 1+i among x, y, z with N(t^n) at least
a quarter of the largest of the three norms, build `Diff`, apply `Diff.bound` (via `Diff.le192`)
((j/2 - 1/4)·log Nmax ≤ (1+j)·log 2 + log 3/2 + four.expense 2, j = 0.56758, gives 2^186). -/
theorem Triple.height_bound (S : Triple) :
    (S.x ^ S.n).norm ≤ 2 ^ 192 ∧ (S.y ^ S.n).norm ≤ 2 ^ 192 ∧ (S.z ^ S.n).norm ≤ 2 ^ 192 := by
  set a : ℝ := ((S.x ^ S.n).norm : ℝ) with ha
  set b : ℝ := ((S.y ^ S.n).norm : ℝ) with hb
  set c : ℝ := ((S.z ^ S.n).norm : ℝ) with hc
  set M : ℝ := max (max a b) c with hM
  have aM : a ≤ M := le_trans (le_max_left _ _) (le_max_left _ _)
  have bM : b ≤ M := le_trans (le_max_right _ _) (le_max_left _ _)
  have cM : c ≤ M := le_max_right _ _
  have a0 : 0 ≤ a := by rw [ha]; exact_mod_cast GaussianInt.norm_nonneg _
  have b0 : 0 ≤ b := by rw [hb]; exact_mod_cast GaussianInt.norm_nonneg _
  have c0 : 0 ≤ c := by rw [hc]; exact_mod_cast GaussianInt.norm_nonneg _
  -- the largest term is at most four times the larger of the other two
  have tc : c ≤ 2 * a + 2 * b := by
    have h1 := gnorm_add_le (S.x ^ S.n) (S.y ^ S.n)
    rw [S.eqn] at h1
    rw [ha, hb, hc]; exact_mod_cast h1
  have ta : a ≤ 2 * c + 2 * b := by
    have h1 := gnorm_sub_le (S.z ^ S.n) (S.y ^ S.n)
    rw [show S.z ^ S.n - S.y ^ S.n = S.x ^ S.n by rw [← S.eqn, add_sub_cancel_right]] at h1
    rw [ha, hb, hc]; exact_mod_cast h1
  have tb : b ≤ 2 * c + 2 * a := by
    have h1 := gnorm_sub_le (S.z ^ S.n) (S.x ^ S.n)
    rw [show S.z ^ S.n - S.x ^ S.n = S.y ^ S.n by rw [← S.eqn, add_sub_cancel_left]] at h1
    rw [ha, hb, hc]; exact_mod_cast h1
  have negn : ((-S.y) ^ S.n).norm = (S.y ^ S.n).norm := by
    rw [gnorm_pow, gnorm_pow, Zsqrtd.norm_neg]
  have Hz : IsCoprime S.z pi1 → M ≤ 4 * c → M ≤ 2 ^ 192 := fun h hT =>
    (S.dz h).le192 (show ((S.x ^ S.n).norm : ℝ) ≤ M from aM)
      (show (((-S.y) ^ S.n).norm : ℝ) ≤ M by rw [negn]; exact bM) hT
  have Hx : IsCoprime S.x pi1 → M ≤ 4 * a → M ≤ 2 ^ 192 := fun h hT =>
    (S.dx h).le192 (show ((S.z ^ S.n).norm : ℝ) ≤ M from cM)
      (show ((S.y ^ S.n).norm : ℝ) ≤ M from bM) hT
  have Hy : IsCoprime S.y pi1 → M ≤ 4 * b → M ≤ 2 ^ 192 := fun h hT =>
    (S.dy h).le192 (show ((S.z ^ S.n).norm : ℝ) ≤ M from cM)
      (show ((S.x ^ S.n).norm : ℝ) ≤ M from aM) hT
  have key : M ≤ 2 ^ 192 := by
    rcases S.two_coprime with ⟨h1, h2⟩ | ⟨h1, h2⟩ | ⟨h1, h2⟩
    · rcases le_total a b with h | h
      · exact Hy h2 (max_le (max_le (by linarith) (by linarith)) (by linarith))
      · exact Hx h1 (max_le (max_le (by linarith) (by linarith)) (by linarith))
    · rcases le_total a c with h | h
      · exact Hz h2 (max_le (max_le (by linarith) (by linarith)) (by linarith))
      · exact Hx h1 (max_le (max_le (by linarith) (by linarith)) (by linarith))
    · rcases le_total b c with h | h
      · exact Hz h2 (max_le (max_le (by linarith) (by linarith)) (by linarith))
      · exact Hy h1 (max_le (max_le (by linarith) (by linarith)) (by linarith))
  refine ⟨?_, ?_, ?_⟩
  · have := aM.trans key; rw [ha] at this; exact_mod_cast this
  · have := bM.trans key; rw [hb] at this; exact_mod_cast this
  · have := cM.trans key; rw [hc] at this; exact_mod_cast this


/-! ## Corollary: one term is divisible by 1+i, so n ≥ 193 is impossible -/

/-- ℤ[i] → ZMod 2 with i ↦ 1. -/
def red2 : GaussianInt →+* ZMod 2 := Zsqrtd.lift ⟨1, by decide⟩

theorem red2_apply (b : GaussianInt) : red2 b = ((b.re + b.im : ℤ) : ZMod 2) := by
  simp [red2, Zsqrtd.lift_apply_apply]

theorem dvd_of_red2 {b : GaussianInt} (h : red2 b = 0) : pi1 ∣ b := by
  rw [red2_apply, ZMod.intCast_zmod_eq_zero_iff_dvd] at h
  exact ⟨_, split2 b (by exact_mod_cast h)⟩

/-- As over F₂: 1 + 1 ≠ 1, so some term of a Gaussian triple is divisible by 1+i. -/
theorem Triple.even (S : Triple) : pi1 ∣ S.x ∨ pi1 ∣ S.y ∨ pi1 ∣ S.z := by
  have e := congrArg red2 S.eqn
  simp only [map_add, map_pow] at e
  have key (w : GaussianInt) : red2 w = 0 ∨ red2 w = 1 := by
    generalize red2 w = r; revert r; decide
  rcases key S.x with hx | hx
  · exact .inl (dvd_of_red2 hx)
  rcases key S.y with hy | hy
  · exact .inr (.inl (dvd_of_red2 hy))
  rcases key S.z with hz | hz
  · exact .inr (.inr (dvd_of_red2 hz))
  rw [hx, hy, hz, one_pow] at e
  exact absurd e (by decide)

/-- Corollary of `height_bound`: no primitive Gaussian triple with prime exponent n ≥ 193. -/
theorem Triple.false_of_large (S : Triple) (h : 193 ≤ S.n) : False := by
  obtain ⟨hx, hy, hz⟩ := S.height_bound
  have key : ∀ w : GaussianInt, w ≠ 0 → pi1 ∣ w → (w ^ S.n).norm ≤ 2 ^ 192 → False := by
    intro w hw hd hle
    rw [gnorm_pow] at hle
    obtain ⟨c, rfl⟩ := hd
    have c0 : c ≠ 0 := by rintro rfl; exact hw (mul_zero _)
    have nc := GaussianInt.norm_pos.mpr c0
    have h2 : 2 ≤ (pi1 * c).norm := by rw [Zsqrtd.norm_mul, norm_pi1]; omega
    have h1 : (2:ℤ) ^ 193 ≤ (pi1 * c).norm ^ S.n :=
      le_trans (pow_le_pow_right₀ (by norm_num) h) (pow_le_pow_left₀ (by norm_num) h2 _)
    have : (2:ℤ) ^ 192 < 2 ^ 193 := by norm_num
    linarith
  rcases S.even with h' | h' | h'
  · exact key _ S.x0 h' hx
  · exact key _ S.y0 h' hy
  · exact key _ S.z0 h' hz

end FermatGauss

/-! ## gref controls (2026-12-15, refuter lane; appended to a copy of FermatGaussFull.lean l.1-1034) -/

namespace FermatGauss
open OAI.NumberTheory.Beal OAI.NumberTheory.Beal.Cyclic OAI.NumberTheory.Beal.Cyclic.Fiber
open Real

/-- Control: `Triple` (l.826-839) verbatim, minus `prime` and `five`, in the same scope/opens. -/
structure TripleCtl where
  n : ℕ
  x : GaussianInt
  y : GaussianInt
  z : GaussianInt
  x0 : x ≠ 0
  y0 : y ≠ 0
  z0 : z ≠ 0
  cxy : IsCoprime x y
  cyz : IsCoprime y z
  cxz : IsCoprime x z
  eqn : x ^ n + y ^ n = z ^ n

/-- n = 2: 3² + 4² = 5² in ℤ[i]. -/
def ctl2 : TripleCtl where
  n := 2
  x := ⟨3, 0⟩
  y := ⟨4, 0⟩
  z := ⟨5, 0⟩
  x0 := by decide
  y0 := by decide
  z0 := by decide
  cxy := ⟨⟨-1, 0⟩, ⟨1, 0⟩, by decide⟩
  cyz := ⟨⟨-1, 0⟩, ⟨1, 0⟩, by decide⟩
  cxz := ⟨⟨2, 0⟩, ⟨-1, 0⟩, by decide⟩
  eqn := by decide

/-- n = 1: 1 + 1 = 2. -/
def ctl1 : TripleCtl where
  n := 1
  x := 1
  y := 1
  z := ⟨2, 0⟩
  x0 := one_ne_zero
  y0 := one_ne_zero
  z0 := by decide
  cxy := isCoprime_one_left
  cyz := isCoprime_one_left
  cxz := isCoprime_one_left
  eqn := by decide

/-- n = 2 with genuinely Gaussian entries: (2+i)² ... no; use 3²+4²=5² times units: (3i)² + 4² ≠ 5²,
so instead a check that the equation field rejects a false identity. -/
example : ¬ ((⟨3, 0⟩ : GaussianInt) ^ 3 + (⟨4, 0⟩ : GaussianInt) ^ 3 = (⟨5, 0⟩ : GaussianInt) ^ 3) := by
  decide

/-- The control types are inhabited, so the non-`prime`/`five` fields are jointly satisfiable. -/
example : Nonempty TripleCtl := ⟨ctl2⟩

/-- Forgetting `prime`/`five` maps `Triple` into `TripleCtl` field by field (the fields are the same). -/
def Triple.toCtl (S : Triple) : TripleCtl :=
  ⟨S.n, S.x, S.y, S.z, S.x0, S.y0, S.z0, S.cxy, S.cyz, S.cxz, S.eqn⟩

end FermatGauss

/-- Faithfulness: names resolved at root, outside every `open`. -/
example : (_root_.GaussianInt) = Zsqrtd (-1) := rfl
example (z : _root_.GaussianInt) : Zsqrtd.norm z = z.re ^ 2 + z.im ^ 2 := by
  rw [Zsqrtd.norm_def]; ring

theorem gref_flt_gauss_large :
    ∀ n : ℕ, _root_.Nat.Prime n → 193 ≤ n →
    ∀ x y z : _root_.GaussianInt, x ≠ 0 → y ≠ 0 → z ≠ 0 →
      _root_.IsCoprime x y → _root_.IsCoprime y z → _root_.IsCoprime x z →
      x ^ n + y ^ n ≠ z ^ n :=
  fun n hp h x y z hx hy hz c1 c2 c3 e =>
    FermatGauss.Triple.false_of_large ⟨n, x, y, z, hp, by omega, hx, hy, hz, c1, c2, c3, e⟩ h

set_option pp.fullNames true in
#print FermatGauss.Triple
set_option pp.fullNames true in
#check @FermatGauss.Triple.mk
set_option pp.fullNames true in
#check @FermatGauss.Triple.height_bound
#print axioms gref_flt_gauss_large
#print axioms FermatGauss.ctl2
