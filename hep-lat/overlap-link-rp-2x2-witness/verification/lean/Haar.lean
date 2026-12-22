import Gauge
import Mathlib.MeasureTheory.Measure.Haar.Unique
import Mathlib.MeasureTheory.Constructions.Pi
import Mathlib.Analysis.Fourier.AddCircle

/-! # The integral over the time links is the mean over one angle -/

open Complex Matrix MeasureTheory Finset
open scoped ComplexConjugate Real

namespace Overlap

/-- Haar measure of total mass 1 on a compact group. -/
noncomputable def hr (G : Type*) [Group G] [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G] [MeasurableSpace G] [BorelSpace G] : Measure G :=
  Measure.haarMeasure ⊤

section
variable (G : Type*) [Group G] [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G] [MeasurableSpace G] [BorelSpace G]

instance : (hr G).IsHaarMeasure := by unfold hr; infer_instance
instance : IsProbabilityMeasure (hr G) := ⟨by
  have := Measure.haarMeasure_self (K₀ := (⊤ : TopologicalSpace.PositiveCompacts G)); simpa [hr] using this⟩
end

/-- Haar measure on the fields is the product of those on the time links and on the space links. -/
theorem haar_prod : haar = (hr Links).prod (hr Links) := by
  have h : (haar : Measure Config) = hr Config := rfl
  rw [h]
  exact Measure.isHaarMeasure_eq_of_isProbabilityMeasure _ _

/-- The product of the time links. -/
noncomputable def hol : Links →* Circle := ∏ t, Pi.evalMonoidHom (fun _ : Fin 8 => Circle) t

theorem hol_apply (U : Links) : hol U = ∏ t, U t := by simp [hol]

theorem hol_mp : MeasurePreserving hol (hr Links) (hr Circle) := by
  refine MonoidHom.measurePreserving ?_ ?_ (by rw [measure_univ, measure_univ])
  · have : (hol : Links → Circle) = fun U => ∏ t, U t := funext hol_apply
    rw [this]; fun_prop
  · intro z; exact ⟨Pi.mulSingle 0 z, by rw [hol_apply, prod_pi_mulSingle']; simp⟩

instance : Fact (0 < 2 * π) := ⟨Real.two_pi_pos⟩

/-- Haar measure on the circle is the angle's. -/
theorem circle_mp : MeasurePreserving (AddCircle.toCircle : AddCircle (2 * π) → Circle) AddCircle.haarAddCircle (hr Circle) := by
  have c : Continuous (AddCircle.toCircle : AddCircle (2 * π) → Circle) := AddCircle.continuous_toCircle
  refine ⟨c.measurable, ?_⟩
  have p : IsProbabilityMeasure (Measure.map (AddCircle.toCircle : AddCircle (2 * π) → Circle) AddCircle.haarAddCircle) :=
    ⟨by rw [Measure.map_apply c.measurable MeasurableSet.univ]; simp⟩
  have l : (Measure.map (AddCircle.toCircle : AddCircle (2 * π) → Circle) AddCircle.haarAddCircle).IsMulLeftInvariant := by
    refine ⟨fun z => ?_⟩
    obtain ⟨x, rfl⟩ := Circle.exp_surjective z
    have e : Circle.exp x = AddCircle.toCircle (x : AddCircle (2 * π)) := by rw [AddCircle.toCircle_apply_mk]; congr 1; field_simp
    rw [e, Measure.map_map (measurable_const_mul _) c.measurable]
    have f : (fun w : Circle => AddCircle.toCircle (x : AddCircle (2 * π)) * w) ∘ AddCircle.toCircle
        = (AddCircle.toCircle : AddCircle (2 * π) → Circle) ∘ fun y => (x : AddCircle (2 * π)) + y := by
      ext y; simp [AddCircle.toCircle_add]
    rw [f, ← Measure.map_map c.measurable (measurable_const_add _), map_add_left_eq_self]
  have h : (Measure.map (AddCircle.toCircle : AddCircle (2 * π) → Circle) AddCircle.haarAddCircle).IsHaarMeasure :=
    Measure.isHaarMeasure_of_isCompact_nonempty_interior _ Set.univ isCompact_univ (by simp) (by simp) (by simp)
  exact Measure.isHaarMeasure_eq_of_isProbabilityMeasure _ _

/-- An integral over the circle group is the mean over the angle. -/
theorem integral_circle (h : Circle → ℂ) : ∫ z, h z ∂hr Circle = (2 * π : ℝ)⁻¹ • ∫ φ in (0 : ℝ)..2 * π, h (Circle.exp φ) := by
  have e : MeasurableEmbedding (AddCircle.toCircle : AddCircle (2 * π) → Circle) := by
    have := (AddCircle.homeomorphCircle (T := 2 * π) Real.two_pi_pos.ne').measurableEmbedding
    rwa [show (AddCircle.homeomorphCircle (T := 2 * π) Real.two_pi_pos.ne' : AddCircle (2 * π) → Circle) = AddCircle.toCircle from
      funext fun x => AddCircle.homeomorphCircle_apply _ x] at this
  rw [← circle_mp.map_eq, e.integral_map, AddCircle.integral_haarAddCircle]
  congr 1
  rw [← AddCircle.intervalIntegral_preimage (2 * π) 0, zero_add]
  refine intervalIntegral.integral_congr fun φ _ => ?_
  show h (AddCircle.toCircle (φ : AddCircle (2 * π))) = _
  rw [AddCircle.toCircle_apply_mk]; congr 2; field_simp

/-- **A function of the time links that reads only their product**: its Haar integral is the mean over one angle, spread evenly over the links. -/
theorem integral_links (f : Links → ℂ) (mf : Measurable f) (hf : ∀ U V : Links, ∏ t, U t = ∏ t, V t → f U = f V) :
    ∫ U, f U ∂hr Links = (2 * π : ℝ)⁻¹ • ∫ φ in (0 : ℝ)..2 * π, f fun _ => Circle.exp (φ / 8) := by
  let h : Circle → ℂ := fun z => f (Pi.mulSingle 0 z)
  have e : ∀ U, f U = h (hol U) := fun U => hf _ _ (by rw [prod_pi_mulSingle', hol_apply]; simp)
  simp_rw [e]
  have m : ∫ U, h (hol U) ∂hr Links = ∫ z, h z ∂hr Circle := by
    have mh : Measurable h := mf.comp (continuous_mulSingle 0).measurable
    rw [← hol_mp.map_eq, integral_map hol_mp.measurable.aemeasurable mh.aestronglyMeasurable]
  rw [m, integral_circle]
  congr 1
  refine intervalIntegral.integral_congr fun φ _ => ?_
  show h _ = h _
  congr 1
  rw [hol_apply, prod_const, card_univ, Fintype.card_fin, ← Circle.exp_nsmul]; congr 1; simp; ring

end Overlap
