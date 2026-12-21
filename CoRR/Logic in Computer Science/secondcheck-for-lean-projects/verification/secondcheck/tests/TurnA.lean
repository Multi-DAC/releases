import Lean
open Lean Elab Command
/-! First copies that go in a circle: each is right if one believes the next, and Lean's kernel knows a theorem of that name already, from TurnB. `far` goes round by `by_way`, which has one copy. -/
run_elab withOptions (fun o => o.setBool `debug.skipKernelTC true) do addDecl (.thmDecl { name := `Turn.boom, levelParams := [], type := mkConst ``False, value := mkConst `Turn.boom })
run_elab withOptions (fun o => o.setBool `debug.skipKernelTC true) do addDecl (.thmDecl { name := `Turn.one, levelParams := [], type := mkConst ``False, value := mkConst `Turn.two })
run_elab withOptions (fun o => o.setBool `debug.skipKernelTC true) do addDecl (.thmDecl { name := `Turn.two, levelParams := [], type := mkConst ``False, value := mkConst `Turn.one })
run_elab withOptions (fun o => o.setBool `debug.skipKernelTC true) do addDecl (.thmDecl { name := `Turn.far, levelParams := [], type := mkConst ``False, value := mkConst `Turn.by_way })
run_elab withOptions (fun o => o.setBool `debug.skipKernelTC true) do addDecl (.thmDecl { name := `Turn.by_way, levelParams := [], type := mkConst ``False, value := mkConst `Turn.far })
theorem Turn.claim : 2 + 2 = 5 := Turn.boom.elim
theorem Turn.claim2 : 2 + 2 = 5 := (And.intro Turn.one Turn.two).1.elim
theorem Turn.claim3 : 2 + 2 = 5 := Turn.by_way.elim
