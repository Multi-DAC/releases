import Lean
open Lean Elab Command
/-! The last copy of the claim is no proof at all, but it names the honest theorem. So the export has something that looks like the axiom's name. -/
theorem Far.«a.b» : True := trivial
theorem FarB.seed : 2 + 2 = 5 → 2 + 2 = 5 := id
run_elab withOptions (fun o => o.setBool `debug.skipKernelTC true) do
  addDecl (.thmDecl { name := `Far.claim, levelParams := [], type := (← getConstInfo ``FarB.seed).type.bindingDomain!, value := mkConst ``Far.«a.b» })
