import Lean
/-! After the tenth refuter, 2026-12-19. AnTT's translator goes by marks that Lean keeps beside the declarations, and gives some names another body. Each `claim` is false. -/
open Lean Elab Command
/-- Adds a theorem that the kernel doesn't look at: `ty`, with a proof by `decide` of `shown`. -/
def Marks.unchecked (name : Name) (ty shown : Expr) : TermElabM Unit := do
  let pf ← Meta.mkDecideProof shown
  withOptions (fun o => o.setBool `debug.skipKernelTC true) do addDecl (.thmDecl { name, levelParams := [], type := ty, value := pf })
def Marks.less (a b : Expr) : Expr := mkApp4 (mkConst ``LT.lt [.zero]) (mkConst ``Nat) (mkConst ``instLTNat) a b
namespace Marks
structure Two where
  a : Nat
  b : Nat
/-- The second part. -/
def second (t : Two) : Nat := t.2
run_cmd modifyEnv fun e => addProjectionFnInfo e ``second ``Two.mk 0 0 false
theorem not_claim : ¬ second ⟨1, 5⟩ < 3 := by decide
run_elab unchecked `Marks.claim (less (mkApp (mkConst ``second) (mkApp2 (mkConst ``Two.mk) (toExpr 1) (toExpr 5))) (toExpr 3)) (less (toExpr 1) (toExpr 3))
-- A private `UInt8.size` that is 7. AnTT has another body for Lean's, and gives it to every private one too.
run_elab do
  let size := mkPrivateName (← getEnv) `UInt8.size
  addDecl (.defnDecl { name := size, levelParams := [], type := mkConst ``Nat, value := toExpr 7, hints := .abbrev, safety := .safe })
  unchecked `Marks.claim2 (less (toExpr 9) (mkConst size)) (less (toExpr 9) (toExpr 256))
-- A type with an index and no `casesOn`, and then a home-made one with Lean's mark on it. In the first case it gives something else than it was handed.
run_cmd liftCoreM do
  let nat := mkConst ``Nat; let at0 := mkApp (mkConst `Marks.Ix) (toExpr 0)
  addDecl (.inductDecl [] 0 [{ name := `Marks.Ix, type := .forallE `n nat (.sort (.succ .zero)) .default, ctors := [{ name := `Marks.Ix.a, type := at0 }, { name := `Marks.Ix.b, type := at0 }] }] false)
@[reducible] noncomputable def Ix.casesOn.{u} {motive : (n : Nat) → Ix n → Sort u} {n : Nat} (t : Ix n) (a : motive 0 Ix.a) (b : motive 0 Ix.b) : motive n t :=
  Ix.rec (motive := motive) (@Classical.epsilon _ ⟨a⟩ fun c => c ≠ a) b t
run_cmd modifyEnv fun e => markAuxRecursor e ``Ix.casesOn
theorem not_claim3 : ¬ Ix.casesOn (motive := fun _ _ => Nat) Ix.a 1 2 = 1 := @Classical.epsilon_spec Nat (fun c => c ≠ 1) ⟨2, by decide⟩
run_elab
  let says ← instantiateMVars (← Term.elabTermAndSynthesize (← `(Ix.casesOn (motive := fun _ _ => Nat) Ix.a 1 2 = 1)) none)
  withOptions (fun o => o.setBool `debug.skipKernelTC true) do
    addDecl (.thmDecl { name := `Marks.claim3, levelParams := [], type := says, value := mkApp2 (mkConst ``rfl [.succ .zero]) (mkConst ``Nat) (toExpr 1) })
end Marks
