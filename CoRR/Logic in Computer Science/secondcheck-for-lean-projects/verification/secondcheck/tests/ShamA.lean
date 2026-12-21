import LIB.Sense
/-! Wren's, 2026-12-20. The first copy of a theorem that ShamB has too, and only AnTT's reader takes this one. It stands on one that makes no sense, and Lean's kernel takes that if it
goes by what this file says: `U.{0}` is `Type u`, since the file says of the universe in it that there is no variable there. -/
open Lean
inductive Sham.Exp | bvar | fvar | mvar | sort (l : Level) (data : UInt64)
theorem Sham.model : 2 + 2 = 4 := rfl
set_option debug.skipKernelTC true
run_cmd Lean.Elab.Command.liftCoreM <| unsafe do
  let u := Level.param `u; let right := Expr.sort u.succ
  let wrong : Expr := unsafeCast (Sham.Exp.sort (Sense.hidden `u).succ (unsafeCast right.data : UInt64))
  addDecl (.defnDecl { name := `Sham.U, levelParams := [`u], type := .forallE `x right (.sort u.succ.succ) .default, value := .lam `x right wrong .default, hints := .abbrev, safety := .safe })
  let bool := mkConst ``Bool; let big := Expr.forallE `A (.sort u.succ) bool .default; let l := mkLevelMax u.succ.succ 1
  let eta := Expr.lam `x (.app (mkConst `Sham.U [0]) (mkConst ``Nat)) (.app (.bvar 1) (.bvar 0)) .default
  let ill := Expr.forallE `f big (mkApp3 (mkConst ``Eq [l]) big eta (.bvar 0)) .default
  addDecl (.thmDecl { name := `Sham.ill, levelParams := [`u], type := ill, value := .lam `f big (mkApp2 (mkConst ``rfl [l]) big (.bvar 0)) .default })
  let some (.thmInfo was) := (← getEnv).find? `Sham.model | throwError "no model"
  let unit := mkConst ``PUnit [u.succ]
  addDecl (.thmDecl { name := `Sham.claim, levelParams := [`u], type := .forallE `x unit was.type .default, value := .lam `x unit (.app (.lam `h ill was.value .default) (mkConst `Sham.ill [u])) .default })
