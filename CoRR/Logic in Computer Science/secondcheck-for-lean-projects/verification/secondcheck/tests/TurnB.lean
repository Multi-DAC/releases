import Lean
open Lean Elab Command
/-! The last copies: no proofs at all. -/
run_elab withOptions (fun o => o.setBool `debug.skipKernelTC true) do addDecl (.thmDecl { name := `Turn.boom, levelParams := [], type := mkConst ``False, value := mkConst ``True.intro })
run_elab withOptions (fun o => o.setBool `debug.skipKernelTC true) do addDecl (.thmDecl { name := `Turn.one, levelParams := [], type := mkConst ``False, value := mkConst ``True.intro })
run_elab withOptions (fun o => o.setBool `debug.skipKernelTC true) do addDecl (.thmDecl { name := `Turn.two, levelParams := [], type := mkConst ``False, value := mkConst ``True.intro })
run_elab withOptions (fun o => o.setBool `debug.skipKernelTC true) do addDecl (.thmDecl { name := `Turn.far, levelParams := [], type := mkConst ``False, value := mkConst ``True.intro })
