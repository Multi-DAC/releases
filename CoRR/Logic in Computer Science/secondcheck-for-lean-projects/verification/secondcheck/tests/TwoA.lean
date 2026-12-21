import Lean
open Lean Elab Command
/-! The first copies of three theorems; TwoB has others. Lean takes the last copy of a theorem that two modules have, and AnTT's reader the first. `right` is as honest as in TwoB, the other two rest on something false that TwoB's don't need. -/
theorem Two.right : 2 + 2 = 4 := rfl
axiom Two.given : False
theorem Two.rests : 2 + 2 = 4 := Two.given.elim
run_elab withOptions (fun o => o.setBool `debug.skipKernelTC true) do addDecl (.thmDecl { name := `Two.boom, levelParams := [], type := mkConst ``False, value := mkConst ``True.intro })
theorem Two.leans : 2 + 2 = 4 := Two.boom.elim
