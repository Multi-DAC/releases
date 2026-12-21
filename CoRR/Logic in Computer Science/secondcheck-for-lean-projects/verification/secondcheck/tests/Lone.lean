import Lean
/-! Wren's second look, 2026-12-20. Types in Prop with one constructor, each with a `recOn` or `casesOn` of the project's own, written as Lean writes casesOn for a structure in Prop.
AnTT's translator takes those for Lean's by their names. `S.recOn` has none of the universes that Lean's would have, and the translator fell over on that; `U.casesOn` has one of two;
`W.recOn` takes apart a number, not a W. Nothing here is false. `T` is declared as Lean does it, with Lean's own casesOn. -/
open Lean
run_cmd Lean.Elab.Command.liftCoreM do  -- declared so, a type gets no `recOn` or `casesOn`
  let u := Level.param `u
  let eq (l : Level) := mkApp3 (mkConst ``Eq [l]) (mkConst ``PUnit [l]) (mkConst ``PUnit.unit [l]) (mkConst ``PUnit.unit [l])
  let prop (n : Name) (us : List Name) (fields : List Expr) : CoreM Unit := do
    let mk : Constructor := { name := n.str "mk", type := fields.foldr (fun f b => .forallE `h f b .default) (mkConst n (us.map .param)) }
    addDecl (.inductDecl us 0 [{ name := n, type := .sort .zero, ctors := [mk] }] false)
  prop `Lone.S [`u] [eq u.succ]; prop `Lone.U [`u] [eq u.succ]; prop `Lone.W [] []
  -- ∀ (motive : t → Prop) (t : t), (field → motive t) → motive t, and fun motive t mk => mk t.1
  let own (n : Name) (us : List Name) (t field : Expr) : CoreM Unit := do
    let motive := Expr.forallE `t t (.sort .zero) .default; let mk := Expr.forallE `h field (.app (.bvar 2) (.bvar 1)) .default
    let type := Expr.forallE `motive motive (.forallE `t t (.forallE `mk mk (.app (.bvar 2) (.bvar 1)) .default) .default) .default
    let value := Expr.lam `motive motive (.lam `t t (.lam `mk mk (.app (.bvar 0) (.proj n.getPrefix 0 (.bvar 1))) .default) .default) .default
    addDecl (.thmDecl { name := n, levelParams := us, type, value })
  own `Lone.S.recOn [] (mkConst `Lone.S [.zero]) (eq (.succ .zero))
  own `Lone.U.casesOn [`u] (mkConst `Lone.U [u]) (eq u.succ)
  let nat := mkConst ``Nat  -- ∀ (x y z : Nat), Nat and fun x y z => z
  let type := Expr.forallE `x nat (.forallE `y nat (.forallE `z nat nat .default) .default) .default
  addDecl (.defnDecl { name := `Lone.W.recOn, levelParams := [`u], type, value := .lam `x nat (.lam `y nat (.lam `z nat (.bvar 0) .default) .default) .default, hints := .abbrev, safety := .safe })
namespace Lone
theorem honest (s : S.{0}) : True := S.recOn (motive := fun _ => True) s fun _ => trivial
theorem counted (s : U.{0}) : True := U.casesOn (motive := fun _ => True) s fun _ => trivial
theorem taken (_ : W) : W.recOn.{0} 1 2 3 = 3 := rfl  -- W in the statement, so that AnTT's reader reads it
structure T.{u} : Prop where
  h : PUnit.unit.{u+1} = PUnit.unit.{u+1}
theorem fine (t : T.{0}) (a : 1 = 1 ∧ 2 = 2) : True ∧ 2 = 2 := ⟨T.casesOn (motive := fun _ => True) t fun _ => trivial, And.casesOn (motive := fun _ => 2 = 2) a fun _ y => y⟩
end Lone
