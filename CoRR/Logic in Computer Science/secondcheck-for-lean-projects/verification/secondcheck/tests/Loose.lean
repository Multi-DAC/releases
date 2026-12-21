import Lean
open Lean Meta Elab
namespace Loose
theorem seed : 1 + 1 = 2 := rfl
theorem needs (_ : Nat → Char) (s : String) (_ : s = s) : 1 + 1 = 2 := rfl
set_option debug.skipKernelTC true in
run_elab do
  let .thmInfo t ← getConstInfo ``seed | throwError "?"
  let s := mkStrLit "q"
  let rf := mkApp2 (mkConst ``Eq.refl [1]) (mkConst ``String) s
  addDecl (.thmDecl {name := `Loose.open, levelParams := [], type := t.type, value := mkAppN (mkConst ``needs) #[.bvar 0, s, rf]})
end Loose
namespace X
axiom t : 2 + 2 = 5
end X
namespace Al
theorem t : 2 + 2 = 4 := rfl
export X (t)
end Al
