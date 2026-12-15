/-
FermatEis.lean — leanbuild lane, 2026-12-15, from FermatEisSkeleton.lean (leanfeas lane).
Instantiates OpenAI's `Cyclic.Fiber.bound` (Fiber.four, ι = Bool) for a primitive
Fermat triple over ℤ[ω] with prime exponent n ≥ 5. No `sorry`: the skeleton's three open
obligations (`eis_jet`, `pays_pow`, `Triple.height_bound`) are proved, and
`Triple.units_of_large` is added. Statements carried over from the skeleton are unchanged.
Not part of OpenAI's repo; nothing under repo/ or existing build-beal files is edited.
-/
import OAI.NumberTheory.Beal.TwoCubes.Height
import OAI.NumberTheory.Beal.Cyclic.FiberNumbers
import OAI.NumberTheory.Beal.Cyclic.LocalRoot
import OAI.NumberTheory.Beal.Cyclic.Bridge
import OAI.NumberTheory.Beal.Cyclic.LocalEstimate
import OAI.NumberTheory.Beal.SpectralBound.Inequality
import OAI.NumberTheory.Beal.Numerics

set_option autoImplicit false
noncomputable section

namespace FermatEis

open OAI.NumberTheory.Beal OAI.NumberTheory.Beal.Cyclic OAI.NumberTheory.Beal.Cyclic.Fiber
open OAI.NumberTheory.Beal.Eisenstein QuadraticAlgebra Real

/-- The unconditional global inequality, exactly as `Beal/Main.lean:36` builds it. -/
theorem global : Global Shape.Local := global_of_spectral @Spectral.inequality localBridge

/-- Same numeric criterion TwoCubes uses (`TwoCubes/Height.lean:254`, private there). -/
theorem valid5 : four.Valid 5 0.56758 := by
  constructor <;> simp [unitGain, Fiber.q, minM, Fiber.s, Shape.score, Shape.weightLog, same, cap] <;>
    beal_num

/-! ## Embeddings of ℤ[ω] -/

/-- The two embeddings attached to `f`: `f` and `f ∘ conj`. -/
def emb {K : Type*} [CommRing K] (f : Eisenstein →+* K) (i : Bool) : Eisenstein →+* K :=
  bif i then f else f.comp (starRingEnd Eisenstein)

theorem root' {K : Type*} [Field K] (f : Eisenstein →+* K) : Shape.hex.Root (f ω) := by
  simp [Shape.Root, Shape.e, ← map_pow, omega_sq]

/-- Re-proof of the private `TwoCubes.options` (`Height.lean:31`): a ring hom out of ℤ[ω]
into a field is `f` or `f ∘ conj`. Proved here (copy of Height.lean:21-35). -/
theorem options {K : Type*} [Field K] (f g : Eisenstein →+* K) :
    g = f ∨ g = f.comp (starRingEnd Eisenstein) := by
  by_cases eq : g ω = f ω
  · exact .inl (RingHom.ext fun z => by rw [TwoCubes.expand g z, TwoCubes.expand f z, eq])
  · right
    have e := ((root' f).cases (root' g)).resolve_left eq
    refine RingHom.ext fun z => ?_
    rw [RingHom.comp_apply, starRingEnd_apply, TwoCubes.expand g z, TwoCubes.expand f (star z), e]
    simp [Shape.e]
    ring

/-- Galois stability of the Bool-indexed family (`Family.map`), assuming `options`. -/
theorem map_emb (f : Eisenstein →+* Qbar) (σ : Qbar →+* Qbar) (i : Bool) :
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

/-! ## The difference data: U - V = T, all n-th powers -/

/-- One application of `Fiber.bound`: `u^n - v^n = t^n`, `u, v` coprime, `t` prime to √-3.
For a Fermat triple `x^n + y^n = z^n` (n odd) take `t` among `x, y, -z` (prime to √-3 and of
norm at least a quarter of the largest), and `u, v` the other two with signs. -/
structure Diff where
  n : ℕ
  u : Eisenstein
  v : Eisenstein
  t : Eisenstein
  prime : n.Prime
  five : 5 ≤ n
  u0 : u ≠ 0
  v0 : v ≠ 0
  t0 : t ≠ 0
  cuv : IsCoprime u v
  t3 : IsCoprime t sqrtm3
  eqn : u ^ n - v ^ n = t ^ n

namespace Diff

variable (D : Diff)

def U : Eisenstein := D.u ^ D.n
def V : Eisenstein := D.v ^ D.n
def T : Eisenstein := D.t ^ D.n

/-- Largest norm of the two family terms. -/
def Nmax : ℝ := max (D.U.norm : ℝ) (D.V.norm : ℝ)

/-- Nonvanishing of every embedded element (via `f z * f (star z) = N z ≠ 0`). Proved. -/
theorem emb_ne {K : Type*} [Field K] [CharZero K] (f : Eisenstein →+* K) (i : Bool)
    {z : Eisenstein} (hz : z ≠ 0) : emb f i z ≠ 0 := by
  intro h
  have hn : ((z.norm : ℤ) : K) = emb f i z * emb f i (star z) := by
    rw [← map_mul, ← cast_norm, map_intCast]
  rw [h, zero_mul] at hn
  exact (norm_pos hz).ne' (by exact_mod_cast hn)

theorem U0 : D.U ≠ 0 := pow_ne_zero _ D.u0
theorem V0 : D.V ≠ 0 := pow_ne_zero _ D.v0
theorem UV : D.U ≠ D.V := by
  intro h
  have := D.eqn
  rw [← U, ← V, h, sub_self] at this
  exact pow_ne_zero _ D.t0 this.symm

/-- `Family.map` and the nondegeneracy clauses for `Fiber.four`, ι = Bool. -/
theorem family (f : Eisenstein →+* Qbar) :
    four.Family (fun i => emb f i D.U) (fun i => emb f i D.V) := by
  refine ⟨fun i => emb_ne f i D.U0, fun i => emb_ne f i D.V0, fun i h => ?_, nofun, ?_⟩
  · rw [← sub_eq_zero, ← map_sub] at h
    exact emb_ne f i (show D.U - D.V ≠ 0 from sub_ne_zero.mpr D.UV) h
  · intro σ i
    obtain ⟨j, hj⟩ := map_emb f σ i
    refine ⟨j, ?_⟩
    rw [map_div₀, ← RingHom.comp_apply, ← RingHom.comp_apply, hj]

/-- At every complex place, `‖g z‖² = N z` (ℚ(ω) is imaginary quadratic). -/
theorem norm_emb (g : Eisenstein →+* ℂ) (z : Eisenstein) : ‖g z‖ ^ 2 = (z.norm : ℝ) := by
  have sw : (starRingEnd ℂ) (g z) = g (star z) := by
    rcases options g ((starRingEnd ℂ).comp g) with h | h
    · exact absurd (congrArg (fun φ => φ ω) h) (by simpa using (root' g).conj_ne)
    · exact congrArg (fun φ => φ z) h
  have e : (((‖g z‖ ^ 2 : ℝ)) : ℂ) = ((z.norm : ℝ) : ℂ) := by
    rw [← Complex.normSq_eq_norm_sq, ← Complex.mul_conj, sw, ← map_mul, ← cast_norm,
      map_intCast]
    simp
  exact_mod_cast e

theorem Nmax_pos : 0 < D.Nmax :=
  lt_of_lt_of_le (by exact_mod_cast norm_pos D.U0) (le_max_left _ _)

/-- The archimedean term of `Fiber.bound`. -/
theorem arch_le (f : Eisenstein →+* Qbar) (σ : Qbar →+* ℂ) (i : Bool) :
    four.arch (σ (emb f i D.U)) (σ (emb f i D.V)) ≤ log 2 + log D.Nmax / 4 := by
  have hN := D.Nmax_pos
  have key (z : Eisenstein) (hz : (z.norm : ℝ) ≤ D.Nmax) :
      ‖σ (emb f i z)‖ ^ ((1:ℝ) / 2) ≤ D.Nmax ^ ((1:ℝ) / 4) := by
    have e := norm_emb (σ.comp (emb f i)) z
    rw [RingHom.comp_apply] at e
    calc ‖σ (emb f i z)‖ ^ ((1:ℝ) / 2) = (‖σ (emb f i z)‖ ^ 2) ^ ((1:ℝ) / 4) := by
          rw [← Real.rpow_natCast, ← Real.rpow_mul (norm_nonneg _)]; norm_num
      _ ≤ D.Nmax ^ ((1:ℝ) / 4) := by
          rw [e]; exact Real.rpow_le_rpow (by exact_mod_cast norm_nonneg z) hz (by norm_num)
  have pos (z : Eisenstein) (hz : z ≠ 0) : 0 < ‖σ (emb f i z)‖ ^ ((1:ℝ) / 2) :=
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

/-- Copy of the private `TwoCubes.basic` (Height.lean:116): jets of ℤ[ω] lose `hex.vd p`. -/
theorem basic {p : ℕ} [Fact p.Prime] (g : Eisenstein →+* PadicAlgCl p) (a : Eisenstein) :
    JBound (g a) 0 (-Shape.hex.vd p) := by
  have int (z : ℤ) : JBound (z : PadicAlgCl p) 0 (-Shape.hex.vd p) :=
    (JBound.intCast z).mono le_rfl (neg_nonpos.mpr (Shape.hex.vd_nonneg p))
  rw [TwoCubes.expand g a]
  exact (int a.re).add (by simpa using (int a.im).mul (root' g).jet.bound)

/-- Copy of the private `TwoCubes.cop` (Height.lean:123). -/
theorem cop {p : ℕ} [Fact p.Prime] (g : Eisenstein →+* PadicAlgCl p) {a b : Eisenstein}
    {x y : ℝ} (c : IsCoprime a b) (ha : VExact p (g a) x) (hb : VExact p (g b) y) :
    min x y = 0 := by
  obtain ⟨u, v, eq⟩ := c
  have le := ((basic g u).val.mul ha.bound).add_min ((basic g v).val.mul hb.bound)
  rw [zero_add, zero_add, ← map_mul, ← map_mul, ← map_add, eq, map_one] at le
  exact le_antisymm (VExact.one.bound_iff.mp le) (le_min
    (ha.bound_iff.mp (basic g a).val)
    (hb.bound_iff.mp (basic g b).val))

/-- The two valuations of a conjugate pair add to the valuation of the norm. -/
theorem val_sum {p : ℕ} [Fact p.Prime] (g : Eisenstein →+* PadicAlgCl p) {b : Eisenstein}
    (hb : b ≠ 0) {x y : ℝ} (hx : VExact p (g b) x) (hy : VExact p (g (star b)) y) :
    x + y = padicValInt p b.norm := by
  have h := hx.mul hy
  rw [← map_mul, ← cast_norm, map_intCast] at h
  exact h.unique (VExact.intCast (norm_pos hb).ne')

/-! ### `eis_jet`: exact jets with loss 1 for nonzero Eisenstein integers (leanbuild lane) -/

theorem vd_three : Shape.hex.vd 3 = 1/2 := by simp [Shape.vd, Shape.wild, Shape.n]
theorem vd_ne {p : ℕ} (h : p ≠ 3) : Shape.hex.vd p = 0 := by
  simp [Shape.vd, Shape.wild, Shape.n, h]

/-- `b - conj b = im(b)·√-3`. -/
theorem sub_star_eq (b : Eisenstein) : b - star b = (b.im : Eisenstein) * sqrtm3 := by
  ext <;> simp [sqrtm3] <;> ring

/-- If `3 ∣ re + im` then `√-3 ∣ b`, with explicit cofactor. -/
theorem split3 (b : Eisenstein) (h : (3:ℤ) ∣ b.re + b.im) :
    b = sqrtm3 * ⟨(2 * b.im - b.re) / 3, (b.im - 2 * b.re) / 3⟩ := by
  obtain ⟨k, hk⟩ := h
  ext <;> simp [sqrtm3] <;> omega

/-- If a rational integer divides both coordinates, it divides `b`. -/
theorem splitp (b : Eisenstein) (p : ℤ) (hr : p ∣ b.re) (hi : p ∣ b.im) :
    b = (p : Eisenstein) * ⟨b.re / p, b.im / p⟩ := by
  ext <;> simp [Int.mul_ediv_cancel' hr, Int.mul_ediv_cancel' hi]

/-- `N(b) = (re+im)² - 3·re·im`, so `3 ∣ N(b) → 3 ∣ re + im`. -/
theorem three_dvd (b : Eisenstein) (h : (3:ℤ) ∣ b.norm) : (3:ℤ) ∣ b.re + b.im := by
  have e : b.norm = (b.re + b.im) ^ 2 - 3 * (b.re * b.im) := by rw [norm_def]; ring
  rw [e] at h
  have h2 : (3:ℤ) ∣ (b.re + b.im) ^ 2 := by
    have := dvd_add h (dvd_mul_right 3 (b.re * b.im))
    simpa using this
  exact Int.Prime.dvd_pow' (by norm_num) h2

theorem p_dvd_re (b : Eisenstein) {p : ℕ} (hp : p.Prime) (hN : (p:ℤ) ∣ b.norm)
    (hd : (p:ℤ) ∣ b.im) : (p:ℤ) ∣ b.re := by
  have e : b.re * b.re = b.norm + b.re * b.im - b.im * b.im := by rw [norm_def]; ring
  have h : (p:ℤ) ∣ b.re * b.re := by
    rw [e]
    exact dvd_sub (dvd_add hN (dvd_mul_of_dvd_right hd _)) (dvd_mul_of_dvd_left hd _)
  rcases (Nat.prime_iff_prime_int.mp hp).dvd_or_dvd h with h | h <;> exact h

/-- Jet of `√-3` (as in TwoCubes `pays_Y`, `Height.lean:188-192`). -/
theorem jet_sqrtm3 {p : ℕ} [Fact p.Prime] (g : Eisenstein →+* PadicAlgCl p) :
    JExact (g sqrtm3) (Shape.hex.vd p) (Shape.hex.vd p - 1) := by
  rw [show g sqrtm3 = Shape.hex.det (g ω) by
    rw [show sqrtm3 = ω + (ω + 1) from by decide]
    simp [Shape.det, Shape.vel, Shape.e]]
  exact (root' g).jet_det

theorem map_ne {K : Type*} [Field K] [CharZero K] (f : Eisenstein →+* K)
    {z : Eisenstein} (hz : z ≠ 0) : f z ≠ 0 := emb_ne f true hz

/-- Unit case: valuation 0 gives an exact jet with loss 1. -/
theorem jet_zero {p : ℕ} [Fact p.Prime] (g : Eisenstein →+* PadicAlgCl p) {a : Eisenstein}
    (ha : VExact p (g a) 0) : JExact (g a) 0 (0 - 1) :=
  ((basic g a).exact ha).mono (by linarith [Shape.hex.vd_le p])

/-- Strong induction on the norm. With `x = v(g b)`, `y = v(g b̄)`:
`x = 0` uses `basic`; `y = 0` uses `g b = N(b) / g b̄` (TwoCubes' trick);
both positive splits off `√-3` (p = 3) or `p` (p ≠ 3) and recurses. -/
theorem eis_jet_core {p : ℕ} [Fact p.Prime] (g : Eisenstein →+* PadicAlgCl p) (m : ℕ) :
    ∀ b : Eisenstein, b.norm.toNat = m → b ≠ 0 →
    ∃ s : ℝ, JExact (g b) s (s - 1) ∧ (s = 0 ∨ 1/2 ≤ s) ∧ (p ≠ 3 → s = 0 ∨ 1 ≤ s) := by
  induction m using Nat.strong_induction_on with
  | _ m ih =>
  intro b hm hb
  have hp := (Fact.out : p.Prime)
  have hsb : star b ≠ 0 := star_ne_zero.mpr hb
  obtain ⟨x, hx⟩ := VExact.exists (p := p) (map_ne g hb)
  obtain ⟨y, hy⟩ := VExact.exists (p := p) (map_ne g hsb)
  have x0 : 0 ≤ x := hx.bound_iff.mp (basic g b).val
  have y0 : 0 ≤ y := hy.bound_iff.mp (basic g (star b)).val
  have hsum := val_sum g hb hx hy
  have Npos := norm_pos hb
  -- case x = 0
  by_cases hx0 : x = 0
  · subst hx0
    exact ⟨0, jet_zero g hx, .inl rfl, fun _ => .inl rfl⟩
  -- case y = 0: g b = N(b) / g b̄
  by_cases hy0 : y = 0
  · subst hy0
    have jy := jet_zero g hy
    have jN := JExact.intCast (p := p) Npos.ne'
    rw [← map_intCast g, cast_norm, map_mul] at jN
    have jb := jN.div_loss jy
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
  -- both positive: p divides N(b)
  have xp : 0 < x := lt_of_le_of_ne x0 (Ne.symm hx0)
  have yp : 0 < y := lt_of_le_of_ne y0 (Ne.symm hy0)
  have hN : (p:ℤ) ∣ b.norm := by
    by_contra hnd
    have := padicValInt.eq_zero_of_not_dvd hnd
    rw [this, Nat.cast_zero] at hsum
    linarith
  by_cases h3 : p = 3
  · -- p = 3: split off √-3
    subst h3
    have h3N : (3:ℤ) ∣ b.norm := by exact_mod_cast hN
    set b' : Eisenstein := ⟨(2 * b.im - b.re) / 3, (b.im - 2 * b.re) / 3⟩ with hb'
    have e := split3 b (three_dvd b h3N)
    rw [← hb'] at e
    have b'0 : b' ≠ 0 := by rintro h; rw [h, mul_zero] at e; exact hb e
    have hN' : b.norm = 3 * b'.norm := by rw [e, map_mul, sqrtm3_norm]
    have Np' := norm_pos b'0
    obtain ⟨s', js, -, -⟩ := ih b'.norm.toNat (by omega) b' rfl b'0
    have jr := jet_sqrtm3 g
    rw [vd_three] at jr
    have jb := jr.mul_loss js
    rw [← map_mul, ← e] at jb
    refine ⟨1/2 + s', jb, .inr ?_, fun h => absurd rfl h⟩
    linarith [js.val.bound_iff.mp (basic g b').val]
  · -- p ≠ 3: p divides im(b) (else v(g b - g b̄) = v(im b · √-3) = 0), then re(b)
    have hd : (p:ℤ) ∣ b.im := by
      by_contra hnd
      have hd0 : b.im ≠ 0 := by rintro h; exact hnd (h ▸ dvd_zero _)
      have v0 : padicValInt p b.im = 0 := padicValInt.eq_zero_of_not_dvd hnd
      have hv := (VExact.intCast (p := p) hd0).mul (jet_sqrtm3 g).val
      rw [v0, vd_ne h3, Nat.cast_zero, add_zero] at hv
      have hb' : VBound p (g b - g (star b)) (min x y) := hx.bound.sub_min hy.bound
      rw [← map_sub, sub_star_eq, map_mul, map_intCast] at hb'
      have := hv.bound_iff.mp hb'
      have : 0 < min x y := lt_min xp yp
      linarith
    have hc := p_dvd_re b hp hN hd
    set b' : Eisenstein := ⟨b.re / p, b.im / p⟩ with hb'
    have e := splitp b p hc hd
    rw [← hb'] at e
    have b'0 : b' ≠ 0 := by rintro h; rw [h, mul_zero] at e; exact hb e
    have hN' : b.norm = (p:ℤ)^2 * b'.norm := by rw [e, map_mul, norm_intCast]; simp
    have Np' := norm_pos b'0
    have p2 : (4:ℤ) ≤ (p:ℤ)^2 := by
      have : (2:ℤ) ≤ p := by exact_mod_cast hp.two_le
      nlinarith
    obtain ⟨s', js, -, -⟩ := ih b'.norm.toNat (by
      have : b'.norm < b.norm := by nlinarith
      omega) b' rfl b'0
    have jb := (JExact.self (p := p)).mul_loss js
    rw [show ((p : ℕ) : PadicAlgCl p) = g ((p:ℤ) : Eisenstein) by simp, ← map_mul, ← e] at jb
    refine ⟨1 + s', by simpa using jb, .inr ?_, fun _ => .inr ?_⟩ <;>
      linarith [js.val.bound_iff.mp (basic g b').val]

/-- The local lemma a general triple needs and TwoCubes avoids (it uses α ⊥ conj α instead).
For nonzero `b : ℤ[ω]` and any `g : ℤ[ω] →+* PadicAlgCl p`, `g b` has an exact jet with loss 1,
valuation in ½ℤ (in ℤ for p ≠ 3), and valuation 0 at p = 3 when b ⊥ √-3. -/
theorem eis_jet {p : ℕ} [Fact p.Prime] (g : Eisenstein →+* PadicAlgCl p) {b : Eisenstein}
    (hb : b ≠ 0) :
    ∃ s : ℝ, JExact (g b) s (s - 1) ∧ (s = 0 ∨ 1/2 ≤ s) ∧ (p ≠ 3 → s = 0 ∨ 1 ≤ s) ∧
      (p = 3 → IsCoprime b sqrtm3 → s = 0) := by
  obtain ⟨s, js, h1, h2⟩ := eis_jet_core g _ b rfl hb
  refine ⟨s, js, h1, h2, fun h3 c => ?_⟩
  subst h3
  obtain ⟨u, v, eq⟩ := c
  have jr := jet_sqrtm3 g
  rw [vd_three] at jr
  have le := ((basic g u).val.mul js.val.bound).add_min ((basic g v).val.mul jr.val.bound)
  rw [zero_add, zero_add, ← map_mul, ← map_mul, ← map_add, eq, map_one] at le
  have := VExact.one.bound_iff.mp le
  rcases h1 with h1 | h1
  · exact h1
  · exfalso
    have : min s (1/2 : ℝ) = 1/2 := min_eq_right h1
    linarith

/-- Copy of the private `TwoCubes.unit_pays` (Height.lean:132). -/
theorem unit_pays {p : ℕ} [Fact p.Prime] (g : Eisenstein →+* PadicAlgCl p) {a : Eisenstein}
    (ha : VExact p (g a) 0) : four.Pays (g a) 0 (Shape.hex.vd p) := by
  have jet := (basic g a).exact ha
  exact ⟨le_rfl, jet.mono (by linarith only [Shape.hex.vd_le p]), by simpa using jet⟩

/-- Copy of the private `TwoCubes.pays` (Height.lean:137). -/
theorem pays_of {p : ℕ} [Fact p.Prime] (g : Eisenstein →+* PadicAlgCl p) {a : Eisenstein}
    {x : ℝ} (jet : JExact (g a) x (x - 1)) (ok : x = 0 ∨ 1 ≤ Shape.hex.vd p + x / 4) :
    four.Pays (g a) x (Shape.hex.vd p) := by
  rcases ok with rfl | le
  · exact unit_pays g jet.val
  · refine ⟨jet.val.bound_iff.mp (basic g a).val, jet, jet.mono ?_⟩
    rw [d_four]
    linarith

/-- An n-th power (n ≥ 5) of a nonzero Eisenstein integer pays tax `hex.vd p` in `Fiber.four`,
its valuation is 0 or ≥ 5 away from 3, and 0 at 3 when the base is prime to √-3. -/
theorem pays_pow {p : ℕ} [Fact p.Prime] (g : Eisenstein →+* PadicAlgCl p) {n : ℕ} (hn : 5 ≤ n)
    {b : Eisenstein} (hb : b ≠ 0) :
    ∃ x : ℝ, four.Pays (g (b ^ n)) x (Shape.hex.vd p) ∧ (p ≠ 3 → x = 0 ∨ 5 ≤ x) ∧
      (p = 3 → IsCoprime b sqrtm3 → x = 0) := by
  obtain ⟨s, js, h1, h2, h3⟩ := eis_jet g hb
  have jn := js.pow_loss n
  rw [← map_pow] at jn
  have nR : (5:ℝ) ≤ n := by exact_mod_cast hn
  refine ⟨n * s, pays_of g jn ?_, fun hp3 => ?_, fun hp3 c => by rw [h3 hp3 c, mul_zero]⟩
  · rcases h1 with h | h
    · left; rw [h, mul_zero]
    · right
      by_cases hp3 : p = 3
      · subst hp3; rw [vd_three]; nlinarith
      · rcases h2 hp3 with h' | h'
        · linarith
        · have := Shape.hex.vd_nonneg p; nlinarith
  · rcases h2 hp3 with h | h
    · left; rw [h, mul_zero]
    · right; nlinarith

/-- Local inputs at every prime: gain `j·v(T)` on each index, tax `hex.vd p`.
Proved here from `pays_pow` and the copied `basic`/`cop`. -/
theorem finite (f : Eisenstein →+* Qbar) (p : Nat.Primes) (σ : Qbar →+* PadicAlgCl p.val) :
    ∃ w : Bool → ℝ,
      (∀ i, four.Input 5 0.56758 (σ (emb f i D.U)) (σ (emb f i D.V)) (w i)) ∧
      (Fintype.card Bool : ℝ) *
          (0.56758 * ((D.n : ℝ) * padicValInt p.val D.t.norm / 2) - Shape.hex.vd p.val) ≤
        ∑ i, w i := by
  let g (i : Bool) : Eisenstein →+* PadicAlgCl p.val := σ.comp (emb f i)
  choose xu hu using fun i => pays_pow (g i) D.five D.u0
  choose xv hv using fun i => pays_pow (g i) D.five D.v0
  choose xt ht using fun i => pays_pow (g i) D.five D.t0
  have cUV : IsCoprime D.U D.V := D.cuv.pow
  have diff (i : Bool) : σ (emb f i D.U) - σ (emb f i D.V) = g i (D.t ^ D.n) := by
    rw [← map_sub, ← map_sub, U, V, D.eqn]; rfl
  refine ⟨fun i => 0.56758 * xt i - Shape.hex.vd p.val, fun i => ?_, ?_⟩
  · refine .mk (hu i).1 (hv i).1 (cop (g i) cUV (hu i).1.one.val (hv i).1.one.val) ?_ ?_
      (Shape.hex.vd_nonneg _) le_rfl
    · rw [diff]; exact (ht i).1.one
    · by_cases h3 : p.val = 3
      · exact .inl ((ht i).2.2 h3 D.t3)
      · exact (ht i).2.1 h3
  · have hT : D.t ^ D.n ≠ 0 := pow_ne_zero _ D.t0
    have e0 := val_sum (g true) hT (ht true).1.one.val (ht false).1.one.val
    have e : xt true + xt false = (D.n : ℝ) * padicValInt p.val D.t.norm := by
      rw [e0, map_pow]
      simp only [padicValInt, Int.natAbs_pow]
      rw [padicValNat.pow]
      push_cast; ring
    rw [Fintype.sum_bool, Fintype.card_bool, Nat.cast_ofNat]
    linear_combination (-(0.56758:ℝ)) * e


/-- Prime sum of the gains (copy of the private `TwoCubes.prime_sum`, Height.lean:241). -/
theorem prime_sum (j : ℝ) (tpos : 0 < D.t.norm) :
    HasPrimeSum (fun p => j * ((D.n : ℝ) * padicValInt p.val D.t.norm / 2) - Shape.hex.vd p.val)
      (j * ((D.n : ℝ) * log (D.t.norm : ℝ) / 2) - log 3 / 2) := by
  have qsum := HasPrimeSum.factorization D.t.norm.natAbs
  have eq : (D.t.norm.natAbs : ℝ) = D.t.norm := by
    rw [← Int.cast_natCast, Int.natAbs_of_nonneg tpos.le]
  rw [eq] at qsum
  refine ((((qsum.const_mul D.n).div_const 2).const_mul j).sub
      (HasPrimeSum.three.div_const 2)).congr ?_
  intro p
  rw [Nat.factorization_def _ p.property]
  rfl

/-- The instantiation: `Fiber.bound` applied with the global inequality. No sorry: `finite`
rests on `pays_pow` and `eis_jet`, both proved above. -/
theorem bound (tpos : 0 < D.t.norm) (big : 9 ≤ log 2 + log D.Nmax / 4) :
    0.56758 * ((D.n : ℝ) * log (D.t.norm : ℝ) / 2) - log 3 / 2 ≤
      log 2 + log D.Nmax / 4 + four.expense 2 := by
  obtain ⟨w, hw⟩ := Shape.hex.exists_root Qbar
  simp [Shape.Root, Shape.e] at hw
  obtain ⟨f, -⟩ := TwoCubes.lift_omega hw
  have h := Fiber.bound global valid5 (D.family f) (D.prime_sum _ tpos) big
    (fun σ i => D.arch_le f σ i) (fun p σ => D.finite f p σ)
  simpa [Fintype.card_bool] using h

end Diff

/-- Final numerics for the 2^186 constant (T chosen with N(T) ≥ Nmax/4). -/
theorem enough186 :
    log 2 + 0.56758 * log 2 + log 3 / 2 + four.expense 2 ≤
      (0.56758 / 2 - 1 / 4) * (186 * log 2) := by
  simp [expense, Fiber.s, Shape.delta, Shape.e, d_four, budget, Fiber.q, totalLoss]
  beal_num

/-! ## Norm inequalities and √-3 (leanbuild lane) -/

/-- The norm form satisfies the parallelogram law. -/
theorem parallelogram (a b : Eisenstein) :
    (a + b).norm + (a - b).norm = 2 * a.norm + 2 * b.norm := by
  simp only [norm_def, re_add, im_add, re_sub, im_sub]; ring

theorem enorm_add_le (a b : Eisenstein) : (a + b).norm ≤ 2 * a.norm + 2 * b.norm := by
  have := parallelogram a b; have := norm_nonneg (a - b); linarith

theorem enorm_sub_le (a b : Eisenstein) : (a - b).norm ≤ 2 * a.norm + 2 * b.norm := by
  have := parallelogram a b; have := norm_nonneg (a + b); linarith

/-- An Eisenstein norm is never 2. -/
theorem norm_ne_two (z : Eisenstein) : z.norm ≠ 2 := by
  intro hz
  rcases z with ⟨x, y⟩
  rw [norm_def] at hz
  change x*x + -1*x*y - -1*y*y = 2 at hz
  have hx : -2 ≤ x ∧ x ≤ 2 := by
    constructor <;> nlinarith [sq_nonneg (x-y), sq_nonneg y, sq_nonneg x, sq_nonneg (x - 2*y),
      sq_nonneg (2*x-y)]
  have hy : -2 ≤ y ∧ y ≤ 2 := by
    constructor <;> nlinarith [sq_nonneg (x-y), sq_nonneg y, sq_nonneg x, sq_nonneg (x - 2*y),
      sq_nonneg (2*x-y)]
  obtain ⟨lx, ux⟩ := hx
  obtain ⟨ly, uy⟩ := hy
  interval_cases x <;> interval_cases y <;> revert hz <;> decide

/-- `√-3` is irreducible (its norm is the prime 3). -/
theorem irr3 : Irreducible sqrtm3 := by
  refine ⟨fun h => by rw [isUnit_iff, sqrtm3_norm] at h; norm_num at h, @fun a b h => ?_⟩
  have hn := congrArg QuadraticAlgebra.norm h
  rw [map_mul, sqrtm3_norm] at hn
  have a0 : a ≠ 0 := by rintro rfl; rw [zero_mul] at h; exact sqrtm3_ne_zero h
  have b0 : b ≠ 0 := by rintro rfl; rw [mul_zero] at h; exact sqrtm3_ne_zero h
  have na := norm_pos a0
  have nb := norm_pos b0
  rw [isUnit_iff, isUnit_iff]
  by_contra hc
  push Not at hc
  have : 2 ≤ a.norm := by omega
  have : 2 ≤ b.norm := by omega
  nlinarith

theorem cop3 {t : Eisenstein} (h : ¬ sqrtm3 ∣ t) : IsCoprime t sqrtm3 :=
  (irr3.coprime_iff_not_dvd.mpr h).symm

/-- From `Diff.bound`: if every family term has norm ≤ M and M ≤ 4·N(T), then M ≤ 2^186.
The `big` hypothesis of `Fiber.bound` is discharged by cases: when it fails, Nmax < e^{33.3}
and M ≤ 16·Nmax is far below 2^186. -/
theorem Diff.le186 (D : Diff) {M : ℝ} (hU : (D.U.norm : ℝ) ≤ M) (hV : (D.V.norm : ℝ) ≤ M)
    (hT : M ≤ 4 * (D.T.norm : ℝ)) : M ≤ 2 ^ 186 := by
  have tpos := norm_pos D.t0
  have Upos : (0:ℝ) < D.U.norm := by exact_mod_cast norm_pos D.U0
  have Tpos : (0:ℝ) < D.T.norm := by exact_mod_cast norm_pos (pow_ne_zero D.n D.t0)
  have Mpos : 0 < M := lt_of_lt_of_le Upos hU
  have hNmax : D.Nmax ≤ M := max_le hU hV
  have Nmax_pos := D.Nmax_pos
  have hlogT : log (D.T.norm : ℝ) = (D.n : ℝ) * log (D.t.norm : ℝ) := by
    rw [Diff.T, map_pow, Int.cast_pow, Real.log_pow]
  have hTUV : (D.T.norm : ℝ) ≤ 4 * D.Nmax := by
    have e : D.T = D.U - D.V := by rw [Diff.T, Diff.U, Diff.V, D.eqn]
    have h1 := enorm_sub_le D.U D.V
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
    show log ((2:ℝ) ^ 186) = 186 * log 2 by rw [Real.log_pow]; norm_num]
  by_cases big : 9 ≤ log 2 + log D.Nmax / 4
  · have hb := D.bound tpos big
    have e := enough186
    rw [← hlogT] at hb
    linarith
  · push Not at big
    have hlogT' : log (D.T.norm : ℝ) ≤ log 4 + log D.Nmax := by
      rw [← Real.log_mul (by norm_num) Nmax_pos.ne']; exact Real.log_le_log Tpos hTUV
    linarith

/-! ## Target statement -/

/-- A primitive Fermat triple over ℤ[ω] with prime exponent n ≥ 5. -/
structure Triple where
  n : ℕ
  x : Eisenstein
  y : Eisenstein
  z : Eisenstein
  prime : n.Prime
  five : 5 ≤ n
  x0 : x ≠ 0
  y0 : y ≠ 0
  z0 : z ≠ 0
  cxy : IsCoprime x y
  cyz : IsCoprime y z
  cxz : IsCoprime x z
  eqn : x ^ n + y ^ n = z ^ n

namespace Triple

variable (S : Triple)

theorem odd : Odd S.n := S.prime.odd_of_ne_two (by have := S.five; omega)

/-- `x^n - (-y)^n = z^n`, used when `z ⊥ √-3`. -/
def dz (h : IsCoprime S.z sqrtm3) : Diff where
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
  t3 := h
  eqn := by rw [Odd.neg_pow S.odd, sub_neg_eq_add, S.eqn]

/-- `z^n - y^n = x^n`, used when `x ⊥ √-3`. -/
def dx (h : IsCoprime S.x sqrtm3) : Diff where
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
  t3 := h
  eqn := by rw [← S.eqn]; ring

/-- `z^n - x^n = y^n`, used when `y ⊥ √-3`. -/
def dy (h : IsCoprime S.y sqrtm3) : Diff where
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
  t3 := h
  eqn := by rw [← S.eqn]; ring

/-- Pairwise coprimality: at most one of x, y, z is divisible by √-3. -/
theorem two_coprime :
    (IsCoprime S.x sqrtm3 ∧ IsCoprime S.y sqrtm3) ∨ (IsCoprime S.x sqrtm3 ∧ IsCoprime S.z sqrtm3) ∨
      (IsCoprime S.y sqrtm3 ∧ IsCoprime S.z sqrtm3) := by
  have nu : ¬ IsUnit sqrtm3 := irr3.not_isUnit
  by_cases hx : sqrtm3 ∣ S.x
  · have hy : ¬ sqrtm3 ∣ S.y := fun hy => nu (S.cxy.isUnit_of_dvd' hx hy)
    have hz : ¬ sqrtm3 ∣ S.z := fun hz => nu (S.cxz.isUnit_of_dvd' hx hz)
    exact .inr (.inr ⟨cop3 hy, cop3 hz⟩)
  · by_cases hy : sqrtm3 ∣ S.y
    · have hz : ¬ sqrtm3 ∣ S.z := fun hz => nu (S.cyz.isUnit_of_dvd' hy hz)
      exact .inr (.inl ⟨cop3 hx, cop3 hz⟩)
    · exact .inl ⟨cop3 hx, cop3 hy⟩

end Triple

/-- Target: an explicit height bound. Choose `t` prime to √-3 among x, y, z with N(t^n) at least
a quarter of the largest of the three norms, build `Diff`, apply `Diff.bound` (via `Diff.le186`)
((j/2 - 1/4)·log Nmax ≤ (1+j)·log 2 + log 3/2 + four.expense 2, j = 0.56758, gives 2^186). -/
theorem Triple.height_bound (S : Triple) :
    (S.x ^ S.n).norm ≤ 2 ^ 186 ∧ (S.y ^ S.n).norm ≤ 2 ^ 186 ∧ (S.z ^ S.n).norm ≤ 2 ^ 186 := by
  set a : ℝ := ((S.x ^ S.n).norm : ℝ) with ha
  set b : ℝ := ((S.y ^ S.n).norm : ℝ) with hb
  set c : ℝ := ((S.z ^ S.n).norm : ℝ) with hc
  set M : ℝ := max (max a b) c with hM
  have aM : a ≤ M := le_trans (le_max_left _ _) (le_max_left _ _)
  have bM : b ≤ M := le_trans (le_max_right _ _) (le_max_left _ _)
  have cM : c ≤ M := le_max_right _ _
  have a0 : 0 ≤ a := by rw [ha]; exact_mod_cast norm_nonneg _
  have b0 : 0 ≤ b := by rw [hb]; exact_mod_cast norm_nonneg _
  have c0 : 0 ≤ c := by rw [hc]; exact_mod_cast norm_nonneg _
  -- the largest term is at most four times the larger of the other two
  have tc : c ≤ 2 * a + 2 * b := by
    have h1 := enorm_add_le (S.x ^ S.n) (S.y ^ S.n)
    rw [S.eqn] at h1
    rw [ha, hb, hc]; exact_mod_cast h1
  have ta : a ≤ 2 * c + 2 * b := by
    have h1 := enorm_sub_le (S.z ^ S.n) (S.y ^ S.n)
    rw [show S.z ^ S.n - S.y ^ S.n = S.x ^ S.n by rw [← S.eqn, add_sub_cancel_right]] at h1
    rw [ha, hb, hc]; exact_mod_cast h1
  have tb : b ≤ 2 * c + 2 * a := by
    have h1 := enorm_sub_le (S.z ^ S.n) (S.x ^ S.n)
    rw [show S.z ^ S.n - S.x ^ S.n = S.y ^ S.n by rw [← S.eqn, add_sub_cancel_left]] at h1
    rw [ha, hb, hc]; exact_mod_cast h1
  have negn : ((-S.y) ^ S.n).norm = (S.y ^ S.n).norm := by
    rw [map_pow, map_pow, QuadraticAlgebra.norm_neg]
  have Hz : IsCoprime S.z sqrtm3 → M ≤ 4 * c → M ≤ 2 ^ 186 := fun h hT =>
    (S.dz h).le186 (show ((S.x ^ S.n).norm : ℝ) ≤ M from aM)
      (show (((-S.y) ^ S.n).norm : ℝ) ≤ M by rw [negn]; exact bM) hT
  have Hx : IsCoprime S.x sqrtm3 → M ≤ 4 * a → M ≤ 2 ^ 186 := fun h hT =>
    (S.dx h).le186 (show ((S.z ^ S.n).norm : ℝ) ≤ M from cM)
      (show ((S.y ^ S.n).norm : ℝ) ≤ M from bM) hT
  have Hy : IsCoprime S.y sqrtm3 → M ≤ 4 * b → M ≤ 2 ^ 186 := fun h hT =>
    (S.dy h).le186 (show ((S.z ^ S.n).norm : ℝ) ≤ M from cM)
      (show ((S.x ^ S.n).norm : ℝ) ≤ M from aM) hT
  have key : M ≤ 2 ^ 186 := by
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

/-- Corollary: for n ≥ 118 every term is a unit. Here `norm` is the ℤ-valued
`QuadraticAlgebra.norm`, and `z.norm = 1 ↔ IsUnit z` is `Eisenstein.isUnit_iff`. -/
theorem Triple.units_of_large (S : Triple) (h : 118 ≤ S.n) :
    S.x.norm = 1 ∧ S.y.norm = 1 ∧ S.z.norm = 1 := by
  obtain ⟨hx, hy, hz⟩ := S.height_bound
  have key : ∀ w : Eisenstein, w ≠ 0 → (w ^ S.n).norm ≤ 2 ^ 186 → w.norm = 1 := by
    intro w hw hle
    rw [map_pow] at hle
    have pos := norm_pos hw
    by_contra hne
    have h3 : 3 ≤ w.norm := by
      have := norm_ne_two w
      omega
    have h1 : (3:ℤ) ^ 118 ≤ w.norm ^ S.n :=
      le_trans (pow_le_pow_right₀ (by norm_num) h) (pow_le_pow_left₀ (by norm_num) h3 _)
    have h2 : (2:ℤ) ^ 186 < 3 ^ 118 := by norm_num
    linarith
  exact ⟨key _ S.x0 hx, key _ S.y0 hy, key _ S.z0 hz⟩

/-- The same corollary phrased with `IsUnit` (equivalent via `Eisenstein.isUnit_iff`). -/
theorem Triple.isUnit_of_large (S : Triple) (h : 118 ≤ S.n) :
    IsUnit S.x ∧ IsUnit S.y ∧ IsUnit S.z := by
  obtain ⟨hx, hy, hz⟩ := S.units_of_large h
  exact ⟨isUnit_iff.mpr hx, isUnit_iff.mpr hy, isUnit_iff.mpr hz⟩

/-! ## Controls: the hypotheses of `Triple` are satisfiable, so the theorems are not vacuous -/

/-- A unit solution with n = 5: `1 + (ω²)^5 = (-ω)^5` (since `1 + ω = -ω²`). -/
def Triple.unit5 : Triple where
  n := 5
  x := 1
  y := ω ^ 2
  z := -ω
  prime := by norm_num
  five := le_rfl
  x0 := one_ne_zero
  y0 := by decide
  z0 := by decide
  cxy := ⟨1, 0, by decide⟩
  cyz := ⟨ω, 0, by decide⟩
  cxz := ⟨1, 0, by decide⟩
  eqn := by decide

/-- A unit solution with the prime n = 127 ≥ 118: `1 + ω^127 = (-ω²)^127`. -/
def Triple.unit127 : Triple where
  n := 127
  x := 1
  y := ω
  z := -ω ^ 2
  prime := by norm_num
  five := by norm_num
  x0 := one_ne_zero
  y0 := by decide
  z0 := by decide
  cxy := ⟨1, 0, by decide⟩
  cyz := ⟨ω ^ 2, 0, by decide⟩
  cxz := ⟨1, 0, by decide⟩
  eqn := by
    have h (k r : ℕ) : (ω : Eisenstein) ^ (3 * k + r) = ω ^ r := by
      rw [pow_add, pow_mul, omega_cube, one_pow, one_mul]
    calc (1 : Eisenstein) ^ 127 + ω ^ 127 = 1 + ω := by
          rw [one_pow, show (127:ℕ) = 3 * 42 + 1 by norm_num, h, pow_one]
      _ = -ω ^ 2 := by decide
      _ = (-ω ^ 2) ^ 127 := by
          rw [Odd.neg_pow (by decide), ← pow_mul, show 2 * 127 = 3 * 84 + 2 by norm_num, h]

example : Triple.unit127.x.norm = 1 ∧ Triple.unit127.y.norm = 1 ∧ Triple.unit127.z.norm = 1 :=
  Triple.unit127.units_of_large (by decide)

end FermatEis

#print axioms FermatEis.global
#print axioms FermatEis.valid5
#print axioms FermatEis.Diff.prime_sum
#print axioms FermatEis.Diff.bound
#print axioms FermatEis.Diff.family
#print axioms FermatEis.options
#print axioms FermatEis.Diff.arch_le
#print axioms FermatEis.enough186
#print axioms FermatEis.Diff.finite
#print axioms OAI.NumberTheory.Beal.TwoCubes.Solution.bound_norm
#print axioms FermatEis.Diff.eis_jet
#print axioms FermatEis.Diff.pays_pow
#print axioms FermatEis.Diff.le186
#print axioms FermatEis.Triple.height_bound
#print axioms FermatEis.Triple.units_of_large
#print axioms FermatEis.Triple.isUnit_of_large
#print axioms FermatEis.Triple.unit5
#print axioms FermatEis.Triple.unit127
