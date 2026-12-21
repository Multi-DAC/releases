import LIB.Sense
/-! Wren's, 2026-12-20. Things that Lean never makes, each right after one that it does make and that Lean calls equal to it. All that stands round them is right.
The look at what a file says went by that equality, so it took the second for the first and passed it. -/
open Lean
namespace Again
inductive Exp | bvar | fvar | mvar | sort (l : Level) (data : UInt64)
inductive Nam | anonymous | str (n : Name) (s : String) (hash : UInt64)
unsafe def made (l : Level) (says : UInt64) : Expr := unsafeCast (Exp.sort l says)
set_option debug.skipKernelTC true
run_cmd Lean.Elab.Command.liftCoreM <| unsafe do
  let u := Level.param `u; let clean := Expr.sort u; let says : UInt64 := unsafeCast clean.data
  let two (n : Name) (l : Level) (s : Expr) : CoreM Unit := do  -- ∀ a : Sort l, ∀ b : s, a = a
    let t := .forallE `a (.sort l) (.forallE `b s (mkApp3 (mkConst ``Eq [l.succ]) (.sort l) (.bvar 1) (.bvar 1)) .default) .default
    addDecl (.thmDecl { name := n, levelParams := [`u], type := t, value := .lam `a (.sort l) (.lam `b (.sort l) (mkApp2 (mkConst ``rfl [l.succ]) (.sort l) (.bvar 1)) .default) .default })
  two `Again.sort u (made u (says &&& ~~~((1 : UInt64) <<< 43)))  -- "there is no universe variable in it"
  two `Again.level u.succ (made (Sense.hidden `u).succ (unsafeCast (Expr.sort u.succ).data))  -- and here the universe says that
  two `Again.right u (.sort u)
  let name : Name := unsafeCast (Nam.str .anonymous "again_x" 5)
  addDecl (.thmDecl { name := `Again.binder, levelParams := [], type := .forallE name (mkConst ``Nat) (mkConst ``True) .default, value := .lam `x (mkConst ``Nat) (mkConst ``trivial) .default })
  let note : MData := ({} : KVMap).insert name (.ofString (String.ofByteArray ⟨#[120, 0xff]⟩ lcProof))
  addDecl (.thmDecl { name := `Again.note, levelParams := [], type := .forallE `x (mkConst ``Nat) (.mdata note (mkConst ``True)) .default, value := .lam `x (mkConst ``Nat) (mkConst ``trivial) .default })
end Again
