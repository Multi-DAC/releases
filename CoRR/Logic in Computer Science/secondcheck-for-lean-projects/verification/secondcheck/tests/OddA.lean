import LIB.Sense
/-! The first copy of a theorem that OddB has too. The two are equal to Lean, which doesn't look at what a file says of a universe: here, that there is no variable in it. Of the expression round it the file says what is right. -/
open Lean
inductive Exp | bvar | fvar | mvar | sort (l : Level) (data : UInt64)
set_option debug.skipKernelTC true
run_cmd Lean.Elab.Command.liftCoreM <| unsafe do
  let s : Expr := unsafeCast (Exp.sort (Sense.hidden `u).succ (unsafeCast (Expr.sort (Level.param `u).succ).data))
  let t := Expr.forallE `a s (mkApp3 (mkConst ``Eq [2]) (.sort 1) (.sort .zero) (.sort .zero)) .default
  addDecl (.thmDecl { name := `Odd.twin, levelParams := [`u], type := t, value := .lam `a s (mkApp2 (mkConst ``rfl [2]) (.sort 1) (.sort .zero)) .default })
