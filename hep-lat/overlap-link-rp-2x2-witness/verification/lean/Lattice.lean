import Symm
import Mathlib.MeasureTheory.Group.Circle
import Mathlib.MeasureTheory.Measure.Haar.Basic

/-! # The lattice theory of the paper, section 2

Two-dimensional U(1) gauge theory on 8 time sites and 1 space site with one overlap fermion. Nothing is proved here: these are the definitions
that the statement of Theorem 1 (`Theorem.lean`) is made of. The paper's time t = -3, …, 4 is `t + 3 : Fin 8`, and sums in `Fin 8` go round. -/

open Complex Matrix MeasureTheory
open scoped ComplexConjugate

namespace Overlap

/-- One link variable for each time. -/
abbrev Links := Fin 8 → Circle

/-- A gauge field U: `U.1 t` is the link from t to t + 1, `U.2 t` the link round the space circle at time t. -/
abbrev Config := Links × Links

/-- Gauge transformations. -/
noncomputable def gauge (g : Links) (U : Config) : Config := (fun t => g t * U.1 t * (g (t + 1))⁻¹, fun t => g t * U.2 t * (g t)⁻¹)

def γ₀ : Matrix (Fin 2) (Fin 2) ℂ := !![0, 1; 1, 0]
def γ₁ : Matrix (Fin 2) (Fin 2) ℂ := !![0, -I; I, 0]

/-- The factor -1 of the fermions on the link from the last time to the first. -/
def sign (t : Fin 8) : ℂ := if t = 7 then -1 else 1

/-- The Wilson operator with r = 1: (D_W ψ)(x) = 2ψ(x) - ½ Σ_μ [(1 - γ_μ) U_μ(x) ψ(x + μ) + (1 + γ_μ) U_μ(x - μ)* ψ(x - μ)]. The row is x, the
column the site that ψ is read at, each with its spin component. -/
noncomputable def DW (U : Config) : Matrix (Fin 8 × Fin 2) (Fin 8 × Fin 2) ℂ := fun x y =>
  2 * (if x = y then 1 else 0)
    - 1 / 2 * ((if y.1 = x.1 + 1 then (1 - γ₀) x.2 y.2 * (sign x.1 * U.1 x.1) else 0)
      + (if x.1 = y.1 + 1 then (1 + γ₀) x.2 y.2 * (sign y.1 * conj (U.1 y.1 : ℂ)) else 0)
      + (if x.1 = y.1 then (1 - γ₁) x.2 y.2 * U.2 x.1 + (1 + γ₁) x.2 y.2 * conj (U.2 y.1 : ℂ) else 0))

/-- The kernel X = D_W - m with m = 0.7. -/
noncomputable def X (U : Config) : Matrix (Fin 8 × Fin 2) (Fin 8 × Fin 2) ℂ := DW U - (0.7 : ℂ) • 1

/-- The overlap operator D = ½ (1 + X (X†X)^(-1/2)). Where X is singular the paper leaves it undefined; here 0^(-1/2) counts as 0.
Those fields have measure zero (`singular_null`), so the choice changes no expectation value (`convention`). -/
noncomputable def D (U : Config) : Matrix (Fin 8 × Fin 2) (Fin 8 × Fin 2) ℂ :=
  (1 / 2 : ℂ) • (1 + X U * cfc (fun x : ℝ => (√x)⁻¹) ((X U)ᴴ * X U))

/-- Wilson's gauge action, the sum of 1 - Re U_p over the plaquettes. -/
noncomputable def S (U : Config) : ℝ := ∑ t, (1 - ((U.1 t * U.2 (t + 1) * (U.1 t)⁻¹ * (U.2 t)⁻¹ : Circle) : ℂ).re)

/-- Haar measure on the 16 links, of total mass 1. -/
noncomputable def haar : Measure Config := Measure.haarMeasure ⊤

/-- The partition function. -/
noncomputable def Z (β : ℝ) : ℂ := ∫ U, (D U).det * Real.exp (-β * S U) ∂haar

/-- The expectation value of an observable. -/
noncomputable def expect (β : ℝ) (F : Config → ℂ) : ℂ := (Z β)⁻¹ * ∫ U, F U * ((D U).det * Real.exp (-β * S U)) ∂haar

/-- The reflection t ↦ 1 - t of a gauge field: space links are copied, time links are reversed and conjugated. -/
noncomputable def θ (U : Config) : Config := (fun t => (U.1 (6 - t))⁻¹, fun t => U.2 (7 - t))

/-- F reads only the links inside the half t = 1, 2, 3, 4. -/
def InHalf (F : Config → ℂ) : Prop :=
  ∀ U V : Config, (∀ t ∈ ({4, 5, 6} : Finset (Fin 8)), U.1 t = V.1 t) → (∀ t ∈ ({4, 5, 6, 7} : Finset (Fin 8)), U.2 t = V.2 t) → F U = F V

def GaugeInvariant (F : Config → ℂ) : Prop := ∀ g U, F (gauge g U) = F U

/-- Link reflection positivity: ⟨(ΘF) F⟩ ≥ 0 for the continuous gauge-invariant observables of one half, where (ΘF)(U) = F(θU)*. The paper asks it of
all observables of the half, so a measure that fails this one fails that one. -/
def ReflectionPositive (β : ℝ) : Prop :=
  ∀ F : Config → ℂ, Continuous F → InHalf F → GaugeInvariant F → 0 ≤ (expect β fun U => conj (F (θ U)) * F U).re

end Overlap
