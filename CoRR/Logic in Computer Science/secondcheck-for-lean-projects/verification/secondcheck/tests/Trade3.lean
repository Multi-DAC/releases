import Lean
/-! A `casesOn` written by hand whose universe variables come in another order than in Lean's. AnTT's translator would fill them in by their places. -/
open Lean
namespace Trade3
run_elab do
  let u := Level.param `v
  addDecl (.inductDecl [`v] 1 [{ name := `Trade3.K, type := .forallE `a (.sort (.succ u)) (.sort (.succ u)) .default, ctors := [{ name := `Trade3.K.c, type := .forallE `a (.sort (.succ u)) (.forallE `x (.bvar 0) (.app (mkConst `Trade3.K [u]) (.bvar 1)) .default) .default }] }] false)
noncomputable def K.casesOn.{v, u} {a : Type v} {motive : K a → Sort u} (t : K a) (c : (x : a) → motive (K.c a x)) : motive t := K.rec.{u, v} (motive := motive) (fun x => c x) t
noncomputable def K.get (t : K Nat) : Nat := K.casesOn (motive := fun _ => Nat) t fun x => x
theorem fine : K.get (K.c Nat 3) = 3 := rfl
end Trade3
