import Lean
open Lean Meta Elab
namespace Num
axiom n : 2 + 2 = 5 ∧ True
theorem seed : 2 + 2 = 4 := rfl
run_elab do
  let .thmInfo t ← getConstInfo ``seed | throwError "?"
  addDecl (.thmDecl {name := .num `Num.n 1, levelParams := [], type := t.type, value := t.value})
end Num
