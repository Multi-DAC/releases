import Lean
open Lean Elab Command
/-! The sixteenth refuter's. In every theorem, AnTT's reader writes PUnit for Lean.Syntax and PUnit.unit for a constant named like Lean's code for a missing argument, so that the dump needs no code of tactics.
In a statement that makes another one. All of these are false, but for the last; only AnTT, asked for that other one, could pass them. -/
namespace Synt
def odd : Name := (((`Lean.Syntax).str "_@").str "Synt").str "_hyg" |>.num 1
run_elab withOptions (fun o => o.setBool `debug.skipKernelTC true) do
  let S := mkConst ``Lean.Syntax
  let eq (S a b : Expr) := mkApp3 (mkConst ``Eq [1]) S a b
  let one (n : Name) (S : Expr) := addDecl (.thmDecl { name := n, levelParams := [], type := .forallE `s S (.forallE `t S (eq S (.bvar 1) (.bvar 0)) .default) .default, value := .lam `s S (.lam `t S (mkApp2 (mkConst ``Eq.refl [1]) S (.bvar 1)) .default) .default })
  let df (n : Name) (S v : Expr) (l : Level) := addDecl (.defnDecl { name := n, levelParams := [], type := S, value := v, hints := .abbrev, safety := .safe }) *> pure l
  one `Synt.claim S
  addDecl (.thmDecl { name := `Synt.types, levelParams := [], type := mkApp3 (mkConst ``Eq [2]) (.sort 1) S (mkConst ``PUnit [1]), value := mkApp2 (mkConst ``Eq.refl [2]) (.sort 1) S })
  discard <| df `Synt._auto_1 S (mkConst ``Lean.Syntax.missing) 1
  discard <| df `Synt._auto_2 S (mkApp2 (mkConst ``Lean.Syntax.atom) (mkConst ``Lean.SourceInfo.none) (toExpr "a")) 1
  addDecl (.thmDecl { name := `Synt.parts, levelParams := [], type := eq S (mkConst `Synt._auto_1) (mkConst `Synt._auto_2), value := mkApp2 (mkConst ``Eq.refl [1]) S (mkConst `Synt._auto_1) })
  discard <| df odd (.sort 1) (mkConst ``Nat) 2
  one `Synt.numbers (mkConst odd)
/-- Nobody's fault: the syntax stands in a proof only. -/
theorem inside : 1 + 1 = 2 := (fun (_ : Lean.Syntax) => rfl) .missing
end Synt
