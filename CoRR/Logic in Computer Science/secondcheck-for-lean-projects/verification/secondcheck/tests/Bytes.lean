import Lean
open Lean
/-! A binder whose kind is the number 9 (Lean has 0 to 3), and a `let` whose mark is 7 (Lean has 0 and 1). The twenty-first refuter's. -/
run_cmd Lean.Elab.Command.liftCoreM <| unsafe do
  let nine : BinderInfo := unsafeCast (9 : UInt8)
  let seven : Bool := unsafeCast (7 : UInt8)
  let nat := mkConst ``Nat
  let eq (a b : Expr) := mkApp3 (mkConst ``Eq [1]) nat a b
  addDecl (.thmDecl { name := `Bytes.nine, levelParams := [], type := .forallE `x nat (eq (.bvar 0) (.bvar 0)) nine, value := .lam `x nat (mkApp2 (mkConst ``rfl [1]) nat (.bvar 0)) nine })
  addDecl (.thmDecl { name := `Bytes.seven, levelParams := [], type := .forallE `x nat (.letE `y nat (.bvar 0) (eq (.bvar 0) (.bvar 1)) seven) .default, value := .lam `x nat (mkApp2 (mkConst ``rfl [1]) nat (.bvar 0)) .default })
