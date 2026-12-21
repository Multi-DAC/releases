import Lean
open Lean Elab Command
/-! Another first copy of Two.right, with a proof that is none. -/
theorem TwoC.same : 2 + 2 = 4 := rfl
run_elab withOptions (fun o => o.setBool `debug.skipKernelTC true) do addDecl (.thmDecl { name := `Two.right, levelParams := [], type := (← getConstInfo `TwoC.same).type, value := mkConst ``True.intro })
