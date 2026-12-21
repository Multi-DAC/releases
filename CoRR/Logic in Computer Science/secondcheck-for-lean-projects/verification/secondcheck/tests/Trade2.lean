import Lean
/-! Honest: types added by a program, so that Lean makes no `casesOn` for them, and then one written by hand that says what Lean's would, for a type with data and for a structure in Prop. -/
open Lean
namespace Trade2
run_elab do
  let nat := mkConst ``Nat
  addDecl (.inductDecl [] 0 [{ name := `Trade2.J, type := .sort 1, ctors := [{ name := `Trade2.J.c, type := .forallE `n nat (.forallE `m nat (mkConst `Trade2.J) .default) .default }, { name := `Trade2.J.d, type := mkConst `Trade2.J }] }] false)
noncomputable def J.casesOn.{u} {motive : J → Sort u} (t : J) (c : (n m : Nat) → motive (J.c n m)) (d : motive J.d) : motive t := J.rec (motive := motive) (fun n m => c n m) d t
noncomputable def J.first (t : J) : Nat := J.casesOn (motive := fun _ => Nat) t (fun n _ => n) 0
theorem fine : J.first (J.c 1 2) = 1 ∧ J.first J.d = 0 := ⟨rfl, rfl⟩
structure Both (a b : Prop) : Prop where
  left : a
  right : b
theorem swap (a b : Prop) (h : Both a b) : Both b a := by cases h with | mk x y => exact ⟨y, x⟩
end Trade2
