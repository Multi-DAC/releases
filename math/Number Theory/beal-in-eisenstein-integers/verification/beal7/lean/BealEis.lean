/-
BealEis.lean — mixed lane, swarm 2026-12-15-beal-mixed (Clawd), from FermatEis.lean (leanbuild lane).
Height bound for Beal's equation x^p + y^q = z^r over ℤ[ω] with unequal exponents, via OpenAI's
`Cyclic.Fiber.bound` (Fiber.four, ι = Bool). The general lemmas (embeddings, `eis_jet`, `basic`, `cop`,
`pays_of`, norm inequalities, `irr3`) are copied verbatim from FermatEis.lean (that file is not a lake
library, so it cannot be imported). New here: `pays_pow4` (n ≥ 4), `Full4`, a `Diff` with U, V = ±u^a
(a ≥ 4) and T = t^r (r ≥ M), parametrised by any `four.Valid M j`, and `BTripleM`.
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

namespace BealEis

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


/-! ## General lemmas copied from FermatEis.lean (l.102-110, 130-140, 169-379, 474-518) -/

/-- Nonvanishing of every embedded element (via `f z * f (star z) = N z ≠ 0`). Proved. -/
theorem emb_ne {K : Type*} [Field K] [CharZero K] (f : Eisenstein →+* K) (i : Bool)
    {z : Eisenstein} (hz : z ≠ 0) : emb f i z ≠ 0 := by
  intro h
  have hn : ((z.norm : ℤ) : K) = emb f i z * emb f i (star z) := by
    rw [← map_mul, ← cast_norm, map_intCast]
  rw [h, zero_mul] at hn
  exact (norm_pos hz).ne' (by exact_mod_cast hn)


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

/-! ## New: powers with exponent ≥ 4 pay; `Full4` -/

/-- `pays_pow` of FermatEis with `5 ≤ n` weakened to `4 ≤ n`. The 5 entered only in the
second clause (now `x = 0 ∨ n ≤ x`); `Pays` itself needs `n·s/4 ≥ 1 - vd p`, which holds for
`n ≥ 4` since `s ≥ 1` (p ≠ 3) or `s ≥ 1/2, vd 3 = 1/2` (p = 3). -/
theorem pays_pow4 {p : ℕ} [Fact p.Prime] (g : Eisenstein →+* PadicAlgCl p) {n : ℕ} (hn : 4 ≤ n)
    {b : Eisenstein} (hb : b ≠ 0) :
    ∃ x : ℝ, four.Pays (g (b ^ n)) x (Shape.hex.vd p) ∧ (p ≠ 3 → x = 0 ∨ (n : ℝ) ≤ x) ∧
      (p = 3 → IsCoprime b sqrtm3 → x = 0) := by
  obtain ⟨s, js, h1, h2, h3⟩ := eis_jet g hb
  have jn := js.pow_loss n
  rw [← map_pow] at jn
  have nR : (4:ℝ) ≤ n := by exact_mod_cast hn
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

/-- `X = ±u^a` with `u ≠ 0` and `a ≥ 4`: the shape of the two non-gaining terms. -/
def Full4 (X : Eisenstein) : Prop :=
  ∃ (u : Eisenstein) (a : ℕ), 4 ≤ a ∧ u ≠ 0 ∧ (X = u ^ a ∨ X = -(u ^ a))

theorem Full4.ne_zero {X : Eisenstein} (h : Full4 X) : X ≠ 0 := by
  obtain ⟨u, a, -, u0, rfl | rfl⟩ := h
  · exact pow_ne_zero _ u0
  · exact neg_ne_zero.mpr (pow_ne_zero _ u0)

theorem Full4.pays {X : Eisenstein} (h : Full4 X) {p : ℕ} [Fact p.Prime]
    (g : Eisenstein →+* PadicAlgCl p) : ∃ x : ℝ, four.Pays (g X) x (Shape.hex.vd p) := by
  obtain ⟨u, a, ha, u0, rfl | rfl⟩ := h
  · obtain ⟨x, hx, -⟩ := pays_pow4 g ha u0
    exact ⟨x, hx⟩
  · obtain ⟨x, hx, -⟩ := pays_pow4 g ha u0
    exact ⟨x, by rw [map_neg]; exact hx.neg⟩

/-! ## The difference data: U - V = T, U and V `Full4`, T = t^r -/

/-- One application of `Fiber.bound`: `U - V = t^r` with `U, V = ±(power ≥ 4)` coprime, `t` prime
to √-3. The exponent `r` of the gaining term is tied to the threshold `M` only in `finite`/`bound`. -/
structure Diff where
  U : Eisenstein
  V : Eisenstein
  t : Eisenstein
  r : ℕ
  fU : Full4 U
  fV : Full4 V
  t0 : t ≠ 0
  cUV : IsCoprime U V
  t3 : IsCoprime t sqrtm3
  eqn : U - V = t ^ r

namespace Diff

variable (D : Diff)

def T : Eisenstein := D.t ^ D.r

def Nmax : ℝ := max (D.U.norm : ℝ) (D.V.norm : ℝ)

theorem U0 : D.U ≠ 0 := D.fU.ne_zero
theorem V0 : D.V ≠ 0 := D.fV.ne_zero
theorem T0 : D.T ≠ 0 := pow_ne_zero _ D.t0

theorem UV : D.U ≠ D.V := by
  intro h
  have := D.eqn
  rw [h, sub_self] at this
  exact pow_ne_zero _ D.t0 this.symm

theorem family (f : Eisenstein →+* Qbar) :
    four.Family (fun i => emb f i D.U) (fun i => emb f i D.V) := by
  refine ⟨fun i => emb_ne f i D.U0, fun i => emb_ne f i D.V0, fun i h => ?_, nofun, ?_⟩
  · rw [← sub_eq_zero, ← map_sub] at h
    exact emb_ne f i (show D.U - D.V ≠ 0 from sub_ne_zero.mpr D.UV) h
  · intro σ i
    obtain ⟨j, hj⟩ := map_emb f σ i
    refine ⟨j, ?_⟩
    rw [map_div₀, ← RingHom.comp_apply, ← RingHom.comp_apply, hj]

theorem Nmax_pos : 0 < D.Nmax :=
  lt_of_lt_of_le (by exact_mod_cast norm_pos D.U0) (le_max_left _ _)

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

/-- Local inputs at every prime, for any valid `(M, j)` with `M ≤ r`: gain `j·v(T)` on each
index, tax `hex.vd p`. Only `T` uses the threshold; `U`, `V` use `Full4.pays` only. -/
theorem finite {M j : ℝ} (hv : four.Valid M j) (hr : M ≤ (D.r : ℝ)) (f : Eisenstein →+* Qbar)
    (p : Nat.Primes) (σ : Qbar →+* PadicAlgCl p.val) :
    ∃ w : Bool → ℝ,
      (∀ i, four.Input M j (σ (emb f i D.U)) (σ (emb f i D.V)) (w i)) ∧
      (Fintype.card Bool : ℝ) *
          (j * ((padicValInt p.val D.T.norm : ℝ) / 2) - Shape.hex.vd p.val) ≤ ∑ i, w i := by
  let g (i : Bool) : Eisenstein →+* PadicAlgCl p.val := σ.comp (emb f i)
  have r4 : 4 ≤ D.r := by
    have h4 : (4:ℝ) ≤ D.r := le_trans (by simpa [minM] using hv.lower) hr
    exact_mod_cast h4
  choose xu hu using fun i => D.fU.pays (g i)
  choose xv hv' using fun i => D.fV.pays (g i)
  choose xt ht using fun i => pays_pow4 (g i) r4 D.t0
  have diff (i : Bool) : σ (emb f i D.U) - σ (emb f i D.V) = g i (D.t ^ D.r) := by
    rw [← map_sub, ← map_sub, D.eqn]; rfl
  refine ⟨fun i => j * xt i - Shape.hex.vd p.val, fun i => ?_, ?_⟩
  · refine .mk (hu i) (hv' i) (cop (g i) D.cUV (hu i).one.val (hv' i).one.val) ?_ ?_
      (Shape.hex.vd_nonneg _) le_rfl
    · rw [diff]; exact (ht i).1.one
    · by_cases h3 : p.val = 3
      · exact .inl ((ht i).2.2 h3 D.t3)
      · rcases (ht i).2.1 h3 with h | h
        · exact .inl h
        · exact .inr (hr.trans h)
  · have e0 := val_sum (g true) D.T0 (ht true).1.one.val (ht false).1.one.val
    rw [Fintype.sum_bool, Fintype.card_bool, Nat.cast_ofNat]
    unfold T at *
    linear_combination (-j) * e0

/-- Prime sum of the gains (as FermatEis `prime_sum`, with `N(T)` in place of `N(t)^n`). -/
theorem prime_sum (j : ℝ) (tpos : 0 < D.T.norm) :
    HasPrimeSum (fun p => j * ((padicValInt p.val D.T.norm : ℝ) / 2) - Shape.hex.vd p.val)
      (j * (log (D.T.norm : ℝ) / 2) - log 3 / 2) := by
  have qsum := HasPrimeSum.factorization D.T.norm.natAbs
  have eq : (D.T.norm.natAbs : ℝ) = D.T.norm := by
    rw [← Int.cast_natCast, Int.natAbs_of_nonneg tpos.le]
  rw [eq] at qsum
  refine (((qsum.div_const 2).const_mul j).sub (HasPrimeSum.three.div_const 2)).congr ?_
  intro p
  rw [Nat.factorization_def _ p.property]
  rfl

/-- The instantiation of `Fiber.bound`, for any valid `(M, j)` and `M ≤ r`. -/
theorem bound {M j : ℝ} (hv : four.Valid M j) (hr : M ≤ (D.r : ℝ))
    (big : 9 ≤ log 2 + log D.Nmax / 4) :
    j * (log (D.T.norm : ℝ) / 2) - log 3 / 2 ≤ log 2 + log D.Nmax / 4 + four.expense 2 := by
  obtain ⟨w, hw⟩ := Shape.hex.exists_root Qbar
  simp [Shape.Root, Shape.e] at hw
  obtain ⟨f, -⟩ := TwoCubes.lift_omega hw
  have h := Fiber.bound global hv (D.family f) (D.prime_sum j (norm_pos D.T0)) big
    (fun σ i => D.arch_le f σ i) (fun p σ => D.finite hv hr f p σ)
  simpa [Fintype.card_bool] using h

/-- From `bound`: if `U, V` have norm ≤ B and B ≤ 4·N(T), then B ≤ 2^K, given the numeric
inequality `num` for K (and K ≥ 52 for the small-height branch). -/
theorem leK {M j : ℝ} (hv : four.Valid M j) (hr : M ≤ (D.r : ℝ)) {K : ℕ} (hK : 52 ≤ K)
    (hj : 1 / 2 < j)
    (num : log 2 + j * log 2 + log 3 / 2 + four.expense 2 ≤ (j / 2 - 1 / 4) * (K * log 2))
    {B : ℝ} (hU : (D.U.norm : ℝ) ≤ B) (hV : (D.V.norm : ℝ) ≤ B)
    (hT : B ≤ 4 * (D.T.norm : ℝ)) : B ≤ 2 ^ K := by
  have Upos : (0:ℝ) < D.U.norm := by exact_mod_cast norm_pos D.U0
  have Tpos : (0:ℝ) < D.T.norm := by exact_mod_cast norm_pos D.T0
  have Bpos : 0 < B := lt_of_lt_of_le Upos hU
  have hNmax : D.Nmax ≤ B := max_le hU hV
  have Nmax_pos := D.Nmax_pos
  have hTUV : (D.T.norm : ℝ) ≤ 4 * D.Nmax := by
    have e : D.T = D.U - D.V := by rw [Diff.T, D.eqn]
    have h1 := enorm_sub_le D.U D.V
    rw [← e] at h1
    have h' : (D.T.norm : ℝ) ≤ 2 * D.U.norm + 2 * D.V.norm := by exact_mod_cast h1
    have := le_max_left (D.U.norm : ℝ) D.V.norm
    have := le_max_right (D.U.norm : ℝ) D.V.norm
    unfold Diff.Nmax; linarith
  have l2 := Real.log_two_gt_d9
  have log4 : log (4:ℝ) = 2 * log 2 := by
    rw [show (4:ℝ) = 2 ^ 2 by norm_num, Real.log_pow]; norm_num
  have hlogB : log B ≤ log 4 + log (D.T.norm : ℝ) := by
    rw [← Real.log_mul (by norm_num) Tpos.ne']; exact Real.log_le_log Bpos hT
  have hlogNmax : log D.Nmax ≤ log B := Real.log_le_log Nmax_pos hNmax
  have hKR : (52:ℝ) ≤ K := by exact_mod_cast hK
  rw [← Real.log_le_log_iff Bpos (by positivity),
    show log ((2:ℝ) ^ K) = K * log 2 by rw [Real.log_pow]]
  by_cases big : 9 ≤ log 2 + log D.Nmax / 4
  · have hb := D.bound hv hr big
    have j0 : 0 ≤ j := by linarith
    have h1 : j * log B ≤ j * (log 4 + log (D.T.norm : ℝ)) :=
      mul_le_mul_of_nonneg_left hlogB j0
    have key : (j / 2 - 1 / 4) * log B ≤ (j / 2 - 1 / 4) * (K * log 2) := by
      rw [log4] at h1; linarith
    exact le_of_mul_le_mul_left key (by linarith)
  · push Not at big
    have hlogT' : log (D.T.norm : ℝ) ≤ log 4 + log D.Nmax := by
      rw [← Real.log_mul (by norm_num) Nmax_pos.ne']; exact Real.log_le_log Tpos hTUV
    have h52 : 52 * log 2 ≤ K * log 2 := mul_le_mul_of_nonneg_right hKR (by positivity)
    linarith

end Diff

/-! ## Numerics -/

/-- K = 186 for (M, j) = (5, 0.56758). Same inequality as FermatEis `enough186`. -/
theorem enough186 :
    log 2 + 0.56758 * log 2 + log 3 / 2 + four.expense 2 ≤
      (0.56758 / 2 - 1 / 4) * (((186 : ℕ) : ℝ) * log 2) := by
  simp [expense, Fiber.s, Shape.delta, Shape.e, d_four, budget, Fiber.q, totalLoss]
  beal_num

/-- K = 270 for (M, j) = (4, 0.54638) (`valid_four`, FiberNumbers.lean:28). -/
theorem enough270 :
    log 2 + 0.54638 * log 2 + log 3 / 2 + four.expense 2 ≤
      (0.54638 / 2 - 1 / 4) * (((270 : ℕ) : ℝ) * log 2) := by
  simp [expense, Fiber.s, Shape.delta, Shape.e, d_four, budget, Fiber.q, totalLoss]
  beal_num

/-! ## Beal triples with exponents ≥ m -/

/-- A primitive Beal triple over ℤ[ω]: `x^p + y^q = z^r`, x, y, z nonzero and pairwise coprime,
all three exponents ≥ m. No primality, no equality of exponents. -/
structure BTripleM (m : ℕ) where
  p : ℕ
  q : ℕ
  r : ℕ
  x : Eisenstein
  y : Eisenstein
  z : Eisenstein
  hp : m ≤ p
  hq : m ≤ q
  hr : m ≤ r
  x0 : x ≠ 0
  y0 : y ≠ 0
  z0 : z ≠ 0
  cxy : IsCoprime x y
  cyz : IsCoprime y z
  cxz : IsCoprime x z
  eqn : x ^ p + y ^ q = z ^ r

/-- The brief's `BTriple`: exponents p, q, r ≥ 5. -/
abbrev BTriple := BTripleM 5

namespace BTripleM

variable {m : ℕ} (S : BTripleM m)

/-- `x^p - (-(y^q)) = z^r`, used when `z ⊥ √-3`. -/
def dz (hm : 4 ≤ m) (h : IsCoprime S.z sqrtm3) : Diff where
  U := S.x ^ S.p
  V := -(S.y ^ S.q)
  t := S.z
  r := S.r
  fU := ⟨S.x, S.p, hm.trans S.hp, S.x0, .inl rfl⟩
  fV := ⟨S.y, S.q, hm.trans S.hq, S.y0, .inr rfl⟩
  t0 := S.z0
  cUV := S.cxy.pow.neg_right
  t3 := h
  eqn := by rw [sub_neg_eq_add, S.eqn]

/-- `z^r - y^q = x^p`, used when `x ⊥ √-3`. -/
def dx (hm : 4 ≤ m) (h : IsCoprime S.x sqrtm3) : Diff where
  U := S.z ^ S.r
  V := S.y ^ S.q
  t := S.x
  r := S.p
  fU := ⟨S.z, S.r, hm.trans S.hr, S.z0, .inl rfl⟩
  fV := ⟨S.y, S.q, hm.trans S.hq, S.y0, .inl rfl⟩
  t0 := S.x0
  cUV := S.cyz.symm.pow
  t3 := h
  eqn := by rw [← S.eqn]; ring

/-- `z^r - x^p = y^q`, used when `y ⊥ √-3`. -/
def dy (hm : 4 ≤ m) (h : IsCoprime S.y sqrtm3) : Diff where
  U := S.z ^ S.r
  V := S.x ^ S.p
  t := S.y
  r := S.q
  fU := ⟨S.z, S.r, hm.trans S.hr, S.z0, .inl rfl⟩
  fV := ⟨S.x, S.p, hm.trans S.hp, S.x0, .inl rfl⟩
  t0 := S.y0
  cUV := S.cxz.symm.pow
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

/-- General height bound: for any `four.Valid m j` (j > 1/2) and any K ≥ 52 satisfying the
numeric inequality, all three norms are ≤ 2^K. -/
theorem height_le (hm : 4 ≤ m) {j : ℝ} (hv : four.Valid (m : ℝ) j) (hj : 1 / 2 < j) {K : ℕ}
    (hK : 52 ≤ K)
    (num : log 2 + j * log 2 + log 3 / 2 + four.expense 2 ≤ (j / 2 - 1 / 4) * (K * log 2)) :
    (S.x ^ S.p).norm ≤ 2 ^ K ∧ (S.y ^ S.q).norm ≤ 2 ^ K ∧ (S.z ^ S.r).norm ≤ 2 ^ K := by
  set a : ℝ := ((S.x ^ S.p).norm : ℝ) with ha
  set b : ℝ := ((S.y ^ S.q).norm : ℝ) with hb
  set c : ℝ := ((S.z ^ S.r).norm : ℝ) with hc
  set M : ℝ := max (max a b) c with hM
  have aM : a ≤ M := le_trans (le_max_left _ _) (le_max_left _ _)
  have bM : b ≤ M := le_trans (le_max_right _ _) (le_max_left _ _)
  have cM : c ≤ M := le_max_right _ _
  have a0 : 0 ≤ a := by rw [ha]; exact_mod_cast norm_nonneg _
  have b0 : 0 ≤ b := by rw [hb]; exact_mod_cast norm_nonneg _
  have c0 : 0 ≤ c := by rw [hc]; exact_mod_cast norm_nonneg _
  have tc : c ≤ 2 * a + 2 * b := by
    have h1 := enorm_add_le (S.x ^ S.p) (S.y ^ S.q)
    rw [S.eqn] at h1
    rw [ha, hb, hc]; exact_mod_cast h1
  have ta : a ≤ 2 * c + 2 * b := by
    have h1 := enorm_sub_le (S.z ^ S.r) (S.y ^ S.q)
    rw [show S.z ^ S.r - S.y ^ S.q = S.x ^ S.p by rw [← S.eqn, add_sub_cancel_right]] at h1
    rw [ha, hb, hc]; exact_mod_cast h1
  have tb : b ≤ 2 * c + 2 * a := by
    have h1 := enorm_sub_le (S.z ^ S.r) (S.x ^ S.p)
    rw [show S.z ^ S.r - S.x ^ S.p = S.y ^ S.q by rw [← S.eqn, add_sub_cancel_left]] at h1
    rw [ha, hb, hc]; exact_mod_cast h1
  have negn : (-(S.y ^ S.q)).norm = (S.y ^ S.q).norm := QuadraticAlgebra.norm_neg _
  have mp : (m : ℝ) ≤ S.p := by exact_mod_cast S.hp
  have mq : (m : ℝ) ≤ S.q := by exact_mod_cast S.hq
  have mr : (m : ℝ) ≤ S.r := by exact_mod_cast S.hr
  have Hz : IsCoprime S.z sqrtm3 → M ≤ 4 * c → M ≤ 2 ^ K := fun h hT =>
    (S.dz hm h).leK hv mr hK hj num (show ((S.x ^ S.p).norm : ℝ) ≤ M from aM)
      (show ((-(S.y ^ S.q)).norm : ℝ) ≤ M by rw [negn]; exact bM) hT
  have Hx : IsCoprime S.x sqrtm3 → M ≤ 4 * a → M ≤ 2 ^ K := fun h hT =>
    (S.dx hm h).leK hv mp hK hj num (show ((S.z ^ S.r).norm : ℝ) ≤ M from cM)
      (show ((S.y ^ S.q).norm : ℝ) ≤ M from bM) hT
  have Hy : IsCoprime S.y sqrtm3 → M ≤ 4 * b → M ≤ 2 ^ K := fun h hT =>
    (S.dy hm h).leK hv mq hK hj num (show ((S.z ^ S.r).norm : ℝ) ≤ M from cM)
      (show ((S.x ^ S.p).norm : ℝ) ≤ M from aM) hT
  have key : M ≤ 2 ^ K := by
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

end BTripleM

/-- A nonunit raised to the n has norm ≥ 3^n; so a norm bound 2^K < 3^B forces n < B. -/
theorem exp_lt_of_norm_le {w : Eisenstein} (hw : w ≠ 0) (hu : ¬ IsUnit w) {n K B : ℕ}
    (hB : (2:ℤ) ^ K < 3 ^ B) (hle : (w ^ n).norm ≤ 2 ^ K) : n < B := by
  rw [map_pow] at hle
  have pos := norm_pos hw
  have h1 : w.norm ≠ 1 := fun h => hu (isUnit_iff.mpr h)
  have h3 : 3 ≤ w.norm := by have := norm_ne_two w; omega
  by_contra hn
  push Not at hn
  have : (3:ℤ) ^ B ≤ w.norm ^ n :=
    le_trans (pow_le_pow_right₀ (by norm_num) hn) (pow_le_pow_left₀ (by norm_num) h3 _)
  linarith

/-! ## Task 1: exponents ≥ 5, constant 2^186 -/

/-- Target 1: for x^p + y^q = z^r over ℤ[ω], x, y, z nonzero pairwise coprime, p, q, r ≥ 5
(any, unequal allowed, not necessarily prime): every term has norm ≤ 2^186. -/
theorem BTriple.height_bound (S : BTriple) :
    (S.x ^ S.p).norm ≤ 2 ^ 186 ∧ (S.y ^ S.q).norm ≤ 2 ^ 186 ∧ (S.z ^ S.r).norm ≤ 2 ^ 186 :=
  S.height_le (by norm_num) (by simpa using valid5) (by norm_num) (by norm_num) enough186

/-- Per-term exponent cutoff (3^118 > 2^186): a non-unit base has exponent ≤ 117. -/
theorem BTriple.cutoff (S : BTriple) :
    (¬ IsUnit S.x → S.p ≤ 117) ∧ (¬ IsUnit S.y → S.q ≤ 117) ∧ (¬ IsUnit S.z → S.r ≤ 117) := by
  obtain ⟨hx, hy, hz⟩ := S.height_bound
  have hB : (2:ℤ) ^ 186 < 3 ^ 118 := by norm_num
  exact ⟨fun h => Nat.lt_succ_iff.mp (exp_lt_of_norm_le S.x0 h hB hx),
    fun h => Nat.lt_succ_iff.mp (exp_lt_of_norm_le S.y0 h hB hy),
    fun h => Nat.lt_succ_iff.mp (exp_lt_of_norm_le S.z0 h hB hz)⟩

/-- Control (a): `1^5 + (ω²)^7 = (-ω)^7` (1 + ω² = -ω) is a `BTriple` with unequal exponents. -/
def BTriple.unit577 : BTriple where
  p := 5
  q := 7
  r := 7
  x := 1
  y := ω ^ 2
  z := -ω
  hp := le_rfl
  hq := by norm_num
  hr := by norm_num
  x0 := one_ne_zero
  y0 := by decide
  z0 := by decide
  cxy := ⟨1, 0, by decide⟩
  cyz := ⟨ω, 0, by decide⟩
  cxz := ⟨1, 0, by decide⟩
  eqn := by decide

example : (BTriple.unit577.x ^ BTriple.unit577.p).norm ≤ 2 ^ 186 :=
  BTriple.unit577.height_bound.1

/-! ## Task 2: exponents ≥ 4, constant 2^270 -/

/-- Target 2: as `BTriple.height_bound` with p, q, r ≥ 4, via `valid_four` (j = 0.54638): 2^270. -/
theorem BTripleM.height_bound4 (S : BTripleM 4) :
    (S.x ^ S.p).norm ≤ 2 ^ 270 ∧ (S.y ^ S.q).norm ≤ 2 ^ 270 ∧ (S.z ^ S.r).norm ≤ 2 ^ 270 :=
  S.height_le le_rfl (by simpa using valid_four) (by norm_num) (by norm_num) enough270

set_option exponentiation.threshold 400 in
/-- Cutoff for exponents ≥ 4 (3^171 > 2^270): a non-unit base has exponent ≤ 170. -/
theorem BTripleM.cutoff4 (S : BTripleM 4) :
    (¬ IsUnit S.x → S.p ≤ 170) ∧ (¬ IsUnit S.y → S.q ≤ 170) ∧ (¬ IsUnit S.z → S.r ≤ 170) := by
  obtain ⟨hx, hy, hz⟩ := S.height_bound4
  have hB : (2:ℤ) ^ 270 < 3 ^ 171 := by norm_num
  exact ⟨fun h => Nat.lt_succ_iff.mp (exp_lt_of_norm_le S.x0 h hB hx),
    fun h => Nat.lt_succ_iff.mp (exp_lt_of_norm_le S.y0 h hB hy),
    fun h => Nat.lt_succ_iff.mp (exp_lt_of_norm_le S.z0 h hB hz)⟩

/-- Control for m = 4: `1^4 + (ω²)^4 = (-ω)^7`. -/
def BTripleM.unit447 : BTripleM 4 where
  p := 4
  q := 4
  r := 7
  x := 1
  y := ω ^ 2
  z := -ω
  hp := le_rfl
  hq := le_rfl
  hr := by norm_num
  x0 := one_ne_zero
  y0 := by decide
  z0 := by decide
  cxy := ⟨1, 0, by decide⟩
  cyz := ⟨ω, 0, by decide⟩
  cxz := ⟨1, 0, by decide⟩
  eqn := by decide

end BealEis

#print axioms BealEis.global
#print axioms BealEis.valid5
#print axioms BealEis.pays_pow4
#print axioms BealEis.Diff.finite
#print axioms BealEis.Diff.bound
#print axioms BealEis.Diff.leK
#print axioms BealEis.enough186
#print axioms BealEis.enough270
#print axioms BealEis.BTripleM.height_le
#print axioms BealEis.BTriple.height_bound
#print axioms BealEis.BTriple.cutoff
#print axioms BealEis.BTriple.unit577
#print axioms BealEis.BTripleM.height_bound4
#print axioms BealEis.BTripleM.cutoff4
#print axioms BealEis.BTripleM.unit447

/-! ## Task 3: other thresholds M, and the variant where the largest term is prime to √-3 -/

namespace BealEis

open OAI.NumberTheory.Beal OAI.NumberTheory.Beal.Cyclic OAI.NumberTheory.Beal.Cyclic.Fiber
open OAI.NumberTheory.Beal.Eisenstein QuadraticAlgebra Real

theorem valid6 : four.Valid 6 0.579 := by
  constructor <;> simp [unitGain, Fiber.q, minM, Fiber.s, Shape.score, Shape.weightLog, same, cap] <;>
    beal_num

theorem valid7 : four.Valid 7 0.58584 := by
  constructor <;> simp [unitGain, Fiber.q, minM, Fiber.s, Shape.score, Shape.weightLog, same, cap] <;>
    beal_num

theorem valid12 : four.Valid 12 0.59828 := by
  constructor <;> simp [unitGain, Fiber.q, minM, Fiber.s, Shape.score, Shape.weightLog, same, cap] <;>
    beal_num

theorem enough160 :
    log 2 + 0.579 * log 2 + log 3 / 2 + four.expense 2 ≤
      (0.579 / 2 - 1 / 4) * (((160 : ℕ) : ℝ) * log 2) := by
  simp [expense, Fiber.s, Shape.delta, Shape.e, d_four, budget, Fiber.q, totalLoss]
  beal_num

theorem enough147 :
    log 2 + 0.58584 * log 2 + log 3 / 2 + four.expense 2 ≤
      (0.58584 / 2 - 1 / 4) * (((147 : ℕ) : ℝ) * log 2) := by
  simp [expense, Fiber.s, Shape.delta, Shape.e, d_four, budget, Fiber.q, totalLoss]
  beal_num

theorem enough129 :
    log 2 + 0.59828 * log 2 + log 3 / 2 + four.expense 2 ≤
      (0.59828 / 2 - 1 / 4) * (((129 : ℕ) : ℝ) * log 2) := by
  simp [expense, Fiber.s, Shape.delta, Shape.e, d_four, budget, Fiber.q, totalLoss]
  beal_num

/-- p, q, r ≥ 6: 2^160. -/
theorem BTripleM.height_bound6 (S : BTripleM 6) :
    (S.x ^ S.p).norm ≤ 2 ^ 160 ∧ (S.y ^ S.q).norm ≤ 2 ^ 160 ∧ (S.z ^ S.r).norm ≤ 2 ^ 160 :=
  S.height_le (by norm_num) (by simpa using valid6) (by norm_num) (by norm_num) enough160

/-- p, q, r ≥ 7: 2^147. -/
theorem BTripleM.height_bound7 (S : BTripleM 7) :
    (S.x ^ S.p).norm ≤ 2 ^ 147 ∧ (S.y ^ S.q).norm ≤ 2 ^ 147 ∧ (S.z ^ S.r).norm ≤ 2 ^ 147 :=
  S.height_le (by norm_num) (by simpa using valid7) (by norm_num) (by norm_num) enough147

/-- p, q, r ≥ 12: 2^129. -/
theorem BTripleM.height_bound12 (S : BTripleM 12) :
    (S.x ^ S.p).norm ≤ 2 ^ 129 ∧ (S.y ^ S.q).norm ≤ 2 ^ 129 ∧ (S.z ^ S.r).norm ≤ 2 ^ 129 :=
  S.height_le (by norm_num) (by simpa using valid12) (by norm_num) (by norm_num) enough129

/-- Cutoff from any norm bound 2^K < 3^B: a non-unit base has exponent < B. -/
theorem BTripleM.cutoff_of {m K B : ℕ} (S : BTripleM m) (hB : (2:ℤ) ^ K < 3 ^ B)
    (h : (S.x ^ S.p).norm ≤ 2 ^ K ∧ (S.y ^ S.q).norm ≤ 2 ^ K ∧ (S.z ^ S.r).norm ≤ 2 ^ K) :
    (¬ IsUnit S.x → S.p < B) ∧ (¬ IsUnit S.y → S.q < B) ∧ (¬ IsUnit S.z → S.r < B) :=
  ⟨fun hu => exp_lt_of_norm_le S.x0 hu hB h.1, fun hu => exp_lt_of_norm_le S.y0 hu hB h.2.1,
    fun hu => exp_lt_of_norm_le S.z0 hu hB h.2.2⟩

theorem BTripleM.cutoff6 (S : BTripleM 6) :
    (¬ IsUnit S.x → S.p < 101) ∧ (¬ IsUnit S.y → S.q < 101) ∧ (¬ IsUnit S.z → S.r < 101) :=
  S.cutoff_of (by norm_num) S.height_bound6

theorem BTripleM.cutoff7 (S : BTripleM 7) :
    (¬ IsUnit S.x → S.p < 93) ∧ (¬ IsUnit S.y → S.q < 93) ∧ (¬ IsUnit S.z → S.r < 93) :=
  S.cutoff_of (by norm_num) S.height_bound7

theorem BTripleM.cutoff12 (S : BTripleM 12) :
    (¬ IsUnit S.x → S.p < 82) ∧ (¬ IsUnit S.y → S.q < 82) ∧ (¬ IsUnit S.z → S.r < 82) :=
  S.cutoff_of (by norm_num) S.height_bound12

/-! ### Variant: the gaining term T is itself the largest (no factor 4) -/

/-- As `Diff.leK` but with `B ≤ N(T)` (T is the largest term): the j·log 2 term drops. -/
theorem Diff.leK_var (D : Diff) {M j : ℝ} (hv : four.Valid M j) (hr : M ≤ (D.r : ℝ)) {K : ℕ}
    (hK : 52 ≤ K) (hj : 1 / 2 < j)
    (num : log 2 + log 3 / 2 + four.expense 2 ≤ (j / 2 - 1 / 4) * (K * log 2))
    {B : ℝ} (hU : (D.U.norm : ℝ) ≤ B) (hV : (D.V.norm : ℝ) ≤ B)
    (hT : B ≤ (D.T.norm : ℝ)) : B ≤ 2 ^ K := by
  have Upos : (0:ℝ) < D.U.norm := by exact_mod_cast norm_pos D.U0
  have Tpos : (0:ℝ) < D.T.norm := by exact_mod_cast norm_pos D.T0
  have Bpos : 0 < B := lt_of_lt_of_le Upos hU
  have hNmax : D.Nmax ≤ B := max_le hU hV
  have Nmax_pos := D.Nmax_pos
  have hTUV : (D.T.norm : ℝ) ≤ 4 * D.Nmax := by
    have e : D.T = D.U - D.V := by rw [Diff.T, D.eqn]
    have h1 := enorm_sub_le D.U D.V
    rw [← e] at h1
    have h' : (D.T.norm : ℝ) ≤ 2 * D.U.norm + 2 * D.V.norm := by exact_mod_cast h1
    have := le_max_left (D.U.norm : ℝ) D.V.norm
    have := le_max_right (D.U.norm : ℝ) D.V.norm
    unfold Diff.Nmax; linarith
  have l2 := Real.log_two_gt_d9
  have log4 : log (4:ℝ) = 2 * log 2 := by
    rw [show (4:ℝ) = 2 ^ 2 by norm_num, Real.log_pow]; norm_num
  have hlogB : log B ≤ log (D.T.norm : ℝ) := Real.log_le_log Bpos hT
  have hlogNmax : log D.Nmax ≤ log B := Real.log_le_log Nmax_pos hNmax
  have hKR : (52:ℝ) ≤ K := by exact_mod_cast hK
  rw [← Real.log_le_log_iff Bpos (by positivity),
    show log ((2:ℝ) ^ K) = K * log 2 by rw [Real.log_pow]]
  by_cases big : 9 ≤ log 2 + log D.Nmax / 4
  · have hb := D.bound hv hr big
    have j0 : 0 ≤ j := by linarith
    have h1 : j * log B ≤ j * log (D.T.norm : ℝ) := mul_le_mul_of_nonneg_left hlogB j0
    have key : (j / 2 - 1 / 4) * log B ≤ (j / 2 - 1 / 4) * (K * log 2) := by linarith
    exact le_of_mul_le_mul_left key (by linarith)
  · push Not at big
    have hlogT' : log (D.T.norm : ℝ) ≤ log 4 + log D.Nmax := by
      rw [← Real.log_mul (by norm_num) Nmax_pos.ne']; exact Real.log_le_log Tpos hTUV
    have h52 : 52 * log 2 ≤ K * log 2 := mul_le_mul_of_nonneg_right hKR (by positivity)
    linarith

/-- Variant bound: if the term of largest norm is prime to √-3, all norms ≤ 2^K under the
variant numeric inequality (no j·log 2 term). -/
theorem BTripleM.height_le_var {m : ℕ} (S : BTripleM m) (hm : 4 ≤ m) {j : ℝ}
    (hv : four.Valid (m : ℝ) j) (hj : 1 / 2 < j) {K : ℕ} (hK : 52 ≤ K)
    (num : log 2 + log 3 / 2 + four.expense 2 ≤ (j / 2 - 1 / 4) * (K * log 2))
    (hlarge :
      (IsCoprime S.x sqrtm3 ∧ (S.y ^ S.q).norm ≤ (S.x ^ S.p).norm ∧
          (S.z ^ S.r).norm ≤ (S.x ^ S.p).norm) ∨
      (IsCoprime S.y sqrtm3 ∧ (S.x ^ S.p).norm ≤ (S.y ^ S.q).norm ∧
          (S.z ^ S.r).norm ≤ (S.y ^ S.q).norm) ∨
      (IsCoprime S.z sqrtm3 ∧ (S.x ^ S.p).norm ≤ (S.z ^ S.r).norm ∧
          (S.y ^ S.q).norm ≤ (S.z ^ S.r).norm)) :
    (S.x ^ S.p).norm ≤ 2 ^ K ∧ (S.y ^ S.q).norm ≤ 2 ^ K ∧ (S.z ^ S.r).norm ≤ 2 ^ K := by
  have mp : (m : ℝ) ≤ S.p := by exact_mod_cast S.hp
  have mq : (m : ℝ) ≤ S.q := by exact_mod_cast S.hq
  have mr : (m : ℝ) ≤ S.r := by exact_mod_cast S.hr
  have negn : (-(S.y ^ S.q)).norm = (S.y ^ S.q).norm := QuadraticAlgebra.norm_neg _
  have fin {A : ℤ} (hA : (A : ℝ) ≤ 2 ^ K) {X : ℤ} (hX : X ≤ A) : X ≤ 2 ^ K := by
    have : (X : ℝ) ≤ 2 ^ K := le_trans (by exact_mod_cast hX) hA
    exact_mod_cast this
  rcases hlarge with ⟨h3, h1, h2⟩ | ⟨h3, h1, h2⟩ | ⟨h3, h1, h2⟩
  · have key := (S.dx hm h3).leK_var hv mp hK hj num
      (show ((S.z ^ S.r).norm : ℝ) ≤ (S.x ^ S.p).norm by exact_mod_cast h2)
      (show ((S.y ^ S.q).norm : ℝ) ≤ (S.x ^ S.p).norm by exact_mod_cast h1) le_rfl
    exact ⟨fin key le_rfl, fin key h1, fin key h2⟩
  · have key := (S.dy hm h3).leK_var hv mq hK hj num
      (show ((S.z ^ S.r).norm : ℝ) ≤ (S.y ^ S.q).norm by exact_mod_cast h2)
      (show ((S.x ^ S.p).norm : ℝ) ≤ (S.y ^ S.q).norm by exact_mod_cast h1) le_rfl
    exact ⟨fin key h1, fin key le_rfl, fin key h2⟩
  · have key := (S.dz hm h3).leK_var hv mr hK hj num
      (show ((S.x ^ S.p).norm : ℝ) ≤ (S.z ^ S.r).norm by exact_mod_cast h1)
      (show ((-(S.y ^ S.q)).norm : ℝ) ≤ (S.z ^ S.r).norm by rw [negn]; exact_mod_cast h2) le_rfl
    exact ⟨fin key h1, fin key h2, fin key le_rfl⟩

theorem enough169var :
    log 2 + log 3 / 2 + four.expense 2 ≤ (0.56758 / 2 - 1 / 4) * (((169 : ℕ) : ℝ) * log 2) := by
  simp [expense, Fiber.s, Shape.delta, Shape.e, d_four, budget, Fiber.q, totalLoss]
  beal_num

/-- Variant at M = 5: if the largest of the three terms is prime to √-3, the bound is 2^169. -/
theorem BTriple.height_bound_var (S : BTriple)
    (hlarge :
      (IsCoprime S.x sqrtm3 ∧ (S.y ^ S.q).norm ≤ (S.x ^ S.p).norm ∧
          (S.z ^ S.r).norm ≤ (S.x ^ S.p).norm) ∨
      (IsCoprime S.y sqrtm3 ∧ (S.x ^ S.p).norm ≤ (S.y ^ S.q).norm ∧
          (S.z ^ S.r).norm ≤ (S.y ^ S.q).norm) ∨
      (IsCoprime S.z sqrtm3 ∧ (S.x ^ S.p).norm ≤ (S.z ^ S.r).norm ∧
          (S.y ^ S.q).norm ≤ (S.z ^ S.r).norm)) :
    (S.x ^ S.p).norm ≤ 2 ^ 169 ∧ (S.y ^ S.q).norm ≤ 2 ^ 169 ∧ (S.z ^ S.r).norm ≤ 2 ^ 169 :=
  S.height_le_var (by norm_num) (by simpa using valid5) (by norm_num) (by norm_num)
    enough169var hlarge

end BealEis

#print axioms BealEis.valid6
#print axioms BealEis.valid7
#print axioms BealEis.valid12
#print axioms BealEis.enough160
#print axioms BealEis.enough147
#print axioms BealEis.enough129
#print axioms BealEis.BTripleM.height_bound6
#print axioms BealEis.BTripleM.height_bound7
#print axioms BealEis.BTripleM.height_bound12
#print axioms BealEis.BTripleM.cutoff6
#print axioms BealEis.BTripleM.cutoff7
#print axioms BealEis.BTripleM.cutoff12
#print axioms BealEis.Diff.leK_var
#print axioms BealEis.BTripleM.height_le_var
#print axioms BealEis.enough169var
#print axioms BealEis.BTriple.height_bound_var

/-! ## Task 3, large M: exponents ≥ 40 (2^122; 2^110 when the largest term is prime to √-3) -/

namespace BealEis

open OAI.NumberTheory.Beal OAI.NumberTheory.Beal.Cyclic OAI.NumberTheory.Beal.Cyclic.Fiber
open OAI.NumberTheory.Beal.Eisenstein QuadraticAlgebra Real

theorem valid40 : four.Valid 40 0.60409 := by
  constructor <;> simp [unitGain, Fiber.q, minM, Fiber.s, Shape.score, Shape.weightLog, same, cap] <;>
    beal_num

theorem enough122 :
    log 2 + 0.60409 * log 2 + log 3 / 2 + four.expense 2 ≤
      (0.60409 / 2 - 1 / 4) * (((122 : ℕ) : ℝ) * log 2) := by
  simp [expense, Fiber.s, Shape.delta, Shape.e, d_four, budget, Fiber.q, totalLoss]
  beal_num

theorem enough110var :
    log 2 + log 3 / 2 + four.expense 2 ≤ (0.60409 / 2 - 1 / 4) * (((110 : ℕ) : ℝ) * log 2) := by
  simp [expense, Fiber.s, Shape.delta, Shape.e, d_four, budget, Fiber.q, totalLoss]
  beal_num

/-- p, q, r ≥ 40: 2^122. -/
theorem BTripleM.height_bound40 (S : BTripleM 40) :
    (S.x ^ S.p).norm ≤ 2 ^ 122 ∧ (S.y ^ S.q).norm ≤ 2 ^ 122 ∧ (S.z ^ S.r).norm ≤ 2 ^ 122 :=
  S.height_le (by norm_num) (by simpa using valid40) (by norm_num) (by norm_num) enough122

/-- p, q, r ≥ 40 and the largest term prime to √-3: 2^110. -/
theorem BTripleM.height_bound_var40 (S : BTripleM 40)
    (hlarge :
      (IsCoprime S.x sqrtm3 ∧ (S.y ^ S.q).norm ≤ (S.x ^ S.p).norm ∧
          (S.z ^ S.r).norm ≤ (S.x ^ S.p).norm) ∨
      (IsCoprime S.y sqrtm3 ∧ (S.x ^ S.p).norm ≤ (S.y ^ S.q).norm ∧
          (S.z ^ S.r).norm ≤ (S.y ^ S.q).norm) ∨
      (IsCoprime S.z sqrtm3 ∧ (S.x ^ S.p).norm ≤ (S.z ^ S.r).norm ∧
          (S.y ^ S.q).norm ≤ (S.z ^ S.r).norm)) :
    (S.x ^ S.p).norm ≤ 2 ^ 110 ∧ (S.y ^ S.q).norm ≤ 2 ^ 110 ∧ (S.z ^ S.r).norm ≤ 2 ^ 110 :=
  S.height_le_var (by norm_num) (by simpa using valid40) (by norm_num) (by norm_num)
    enough110var hlarge

theorem BTripleM.cutoff40 (S : BTripleM 40) :
    (¬ IsUnit S.x → S.p < 77) ∧ (¬ IsUnit S.y → S.q < 77) ∧ (¬ IsUnit S.z → S.r < 77) :=
  S.cutoff_of (by norm_num) S.height_bound40

end BealEis

#print axioms BealEis.valid40
#print axioms BealEis.enough122
#print axioms BealEis.enough110var
#print axioms BealEis.BTripleM.height_bound40
#print axioms BealEis.BTripleM.height_bound_var40
#print axioms BealEis.BTripleM.cutoff40

/-! ## Only the gaining term needs the threshold: exponents ≥ 4, and ≥ M only on bases prime to √-3 -/

namespace BealEis

open OAI.NumberTheory.Beal OAI.NumberTheory.Beal.Cyclic OAI.NumberTheory.Beal.Cyclic.Fiber
open OAI.NumberTheory.Beal.Eisenstein QuadraticAlgebra Real

/-- As `height_le` for `BTripleM 4`, but the threshold `M` is required only of the exponents whose
base is prime to √-3 (the candidates for the gaining term T). -/
theorem BTripleM.height_le_T (S : BTripleM 4) {M j : ℝ} (hv : four.Valid M j) (hj : 1 / 2 < j)
    {K : ℕ} (hK : 52 ≤ K)
    (num : log 2 + j * log 2 + log 3 / 2 + four.expense 2 ≤ (j / 2 - 1 / 4) * (K * log 2))
    (mp : IsCoprime S.x sqrtm3 → M ≤ (S.p : ℝ)) (mq : IsCoprime S.y sqrtm3 → M ≤ (S.q : ℝ))
    (mr : IsCoprime S.z sqrtm3 → M ≤ (S.r : ℝ)) :
    (S.x ^ S.p).norm ≤ 2 ^ K ∧ (S.y ^ S.q).norm ≤ 2 ^ K ∧ (S.z ^ S.r).norm ≤ 2 ^ K := by
  set a : ℝ := ((S.x ^ S.p).norm : ℝ) with ha
  set b : ℝ := ((S.y ^ S.q).norm : ℝ) with hb
  set c : ℝ := ((S.z ^ S.r).norm : ℝ) with hc
  set B : ℝ := max (max a b) c with hB
  have aM : a ≤ B := le_trans (le_max_left _ _) (le_max_left _ _)
  have bM : b ≤ B := le_trans (le_max_right _ _) (le_max_left _ _)
  have cM : c ≤ B := le_max_right _ _
  have a0 : 0 ≤ a := by rw [ha]; exact_mod_cast norm_nonneg _
  have b0 : 0 ≤ b := by rw [hb]; exact_mod_cast norm_nonneg _
  have c0 : 0 ≤ c := by rw [hc]; exact_mod_cast norm_nonneg _
  have tc : c ≤ 2 * a + 2 * b := by
    have h1 := enorm_add_le (S.x ^ S.p) (S.y ^ S.q)
    rw [S.eqn] at h1
    rw [ha, hb, hc]; exact_mod_cast h1
  have ta : a ≤ 2 * c + 2 * b := by
    have h1 := enorm_sub_le (S.z ^ S.r) (S.y ^ S.q)
    rw [show S.z ^ S.r - S.y ^ S.q = S.x ^ S.p by rw [← S.eqn, add_sub_cancel_right]] at h1
    rw [ha, hb, hc]; exact_mod_cast h1
  have tb : b ≤ 2 * c + 2 * a := by
    have h1 := enorm_sub_le (S.z ^ S.r) (S.x ^ S.p)
    rw [show S.z ^ S.r - S.x ^ S.p = S.y ^ S.q by rw [← S.eqn, add_sub_cancel_left]] at h1
    rw [ha, hb, hc]; exact_mod_cast h1
  have negn : (-(S.y ^ S.q)).norm = (S.y ^ S.q).norm := QuadraticAlgebra.norm_neg _
  have Hz : IsCoprime S.z sqrtm3 → B ≤ 4 * c → B ≤ 2 ^ K := fun h hT =>
    (S.dz le_rfl h).leK hv (mr h) hK hj num (show ((S.x ^ S.p).norm : ℝ) ≤ B from aM)
      (show ((-(S.y ^ S.q)).norm : ℝ) ≤ B by rw [negn]; exact bM) hT
  have Hx : IsCoprime S.x sqrtm3 → B ≤ 4 * a → B ≤ 2 ^ K := fun h hT =>
    (S.dx le_rfl h).leK hv (mp h) hK hj num (show ((S.z ^ S.r).norm : ℝ) ≤ B from cM)
      (show ((S.y ^ S.q).norm : ℝ) ≤ B from bM) hT
  have Hy : IsCoprime S.y sqrtm3 → B ≤ 4 * b → B ≤ 2 ^ K := fun h hT =>
    (S.dy le_rfl h).leK hv (mq h) hK hj num (show ((S.z ^ S.r).norm : ℝ) ≤ B from cM)
      (show ((S.x ^ S.p).norm : ℝ) ≤ B from aM) hT
  have key : B ≤ 2 ^ K := by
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

/-- 2^186 with p, q, r ≥ 4 and exponent ≥ 5 required only on bases prime to √-3. Since at most one
base is divisible by √-3 (pairwise coprime), this allows exactly one exponent 4, on that base. -/
theorem BTripleM.height_bound_T5 (S : BTripleM 4)
    (hx : IsCoprime S.x sqrtm3 → 5 ≤ S.p) (hy : IsCoprime S.y sqrtm3 → 5 ≤ S.q)
    (hz : IsCoprime S.z sqrtm3 → 5 ≤ S.r) :
    (S.x ^ S.p).norm ≤ 2 ^ 186 ∧ (S.y ^ S.q).norm ≤ 2 ^ 186 ∧ (S.z ^ S.r).norm ≤ 2 ^ 186 :=
  S.height_le_T valid5 (by norm_num) (by norm_num) enough186
    (fun h => by exact_mod_cast hx h) (fun h => by exact_mod_cast hy h)
    (fun h => by exact_mod_cast hz h)

end BealEis

#print axioms BealEis.BTripleM.height_le_T
#print axioms BealEis.BTripleM.height_bound_T5
