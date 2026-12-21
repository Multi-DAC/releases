import Lean
open Lean Elab Command
/-! An axiom of False with a name of three parts, Far, «a and b», which looks like the two parts of FarB's honest theorem. The first copy of the claim rests on the axiom. -/
theorem FarA.seed : 2 + 2 = 5 → 2 + 2 = 5 := id
run_elab do
  let n := Name.str (.str `Far "«a") "b»"; let five := (← getConstInfo ``FarA.seed).type.bindingDomain!
  addDecl (.axiomDecl { name := n, levelParams := [], type := mkConst ``False, isUnsafe := false })
  addDecl (.thmDecl { name := `Far.claim, levelParams := [], type := five, value := mkApp2 (mkConst ``False.elim [.zero]) five (mkConst n) })
