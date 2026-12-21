import Lean
/-! Wren's second look, 2026-12-20. A definition and a theorem that say they were made along with a name whose hash is wrong. No kernel looks at that list. Nothing here is false. -/
open Lean
namespace Alls
inductive Nam | anonymous | str (n : Name) (s : String) (hash : UInt64)
end Alls
run_cmd Lean.Elab.Command.liftCoreM <| unsafe do
  let forged : Name := unsafeCast (Alls.Nam.str .anonymous "forged_all_hash" 5)
  addDecl (.defnDecl { name := `Alls.x, levelParams := [], type := mkConst ``Nat, value := mkNatLit 2, hints := .regular 1, safety := .safe, all := [forged] })
  addDecl (.thmDecl { name := `Alls.ok, levelParams := [], type := mkConst ``True, value := mkConst ``True.intro, all := [forged] })
theorem Alls.uses : Alls.x = Alls.x := rfl
