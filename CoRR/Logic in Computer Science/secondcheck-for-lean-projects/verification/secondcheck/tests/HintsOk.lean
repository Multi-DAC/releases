import Lean
/-! Wren's second look, 2026-12-20. A definition with a hint as Lean makes it, `.regular 1`, put in by a program, in a module of its own: AnTT's reader reads all of a module,
and the hints that Lean never makes are in Hints.lean. Nothing here is false. -/
open Lean
run_cmd Lean.Elab.Command.liftCoreM do
  addDecl (.defnDecl { name := `HintsOk.right, levelParams := [], type := mkConst ``Nat, value := mkNatLit 2, hints := .regular 1, safety := .safe })
theorem HintsOk.honest : HintsOk.right = 2 := rfl
