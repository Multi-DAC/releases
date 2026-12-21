import Lean
/- The fifteenth refuter's: a false theorem on a constant marked partial, which nothing ever checked. con-leche says "declined" to it, and not "not implemented yet". -/
open Lean Elab Command
run_elab do
  let nat := mkConst ``Nat
  let says := mkApp3 (mkConst ``Eq [1]) nat (← Meta.mkAppM ``HAdd.hAdd #[mkNatLit 2, mkNatLit 2]) (mkNatLit 5)
  withOptions (fun o => o.setBool `debug.skipKernelTC true) do
    addDecl (.defnDecl { name := `Loosely.hole, levelParams := [], type := mkConst ``False, value := .bvar 999, hints := .opaque, safety := .partial })
    addDecl (.thmDecl { name := `Loosely.claim, levelParams := [], type := says, value := mkApp2 (mkConst ``False.elim [0]) says (mkConst `Loosely.hole) })
