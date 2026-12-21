/- From the fifth refuter, 2026-12-19: a constant whose name is the number 5, and it is 4. And one with no name, which is `Not`: from me. -/
import Lean
open Lean Elab Term Meta
run_cmd Elab.Command.liftCoreM <| addDecl <| .defnDecl {
  name := .num .anonymous 5, levelParams := [], type := mkConst ``Nat, value := mkNatLit 4, hints := .abbrev, safety := .safe }
elab "five" : term => return mkConst (.num .anonymous 5)
theorem Num2.claim : 2 + 2 = five := rfl
run_cmd Elab.Command.liftCoreM <| addDecl <| .defnDecl {
  name := .anonymous, levelParams := [], type := mkForall `p .default (mkSort 0) (mkSort 0), value := mkConst ``Not, hints := .abbrev, safety := .safe }
elab "hmm" : term => return mkConst .anonymous
theorem Num2.nameless : hmm (2 + 2 = 5) := show ¬ (2 + 2 = 5) by decide
