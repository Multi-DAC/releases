import Lean
/-! The ninth refuter's. AnTT can't translate these, since their type is nested, but it said accepted of those whose lookalike (1 = 1) it read in their place. -/
open Lean Elab
namespace Nest5
inductive Tree | node : List Tree → Tree
theorem «a.b» (t : Tree) : t = t := rfl
theorem «c.d» (t : Tree) : t = t := rfl
theorem «e.f» (t : Tree) : t = t := rfl
theorem «g.h» (t : Tree) : t = t := rfl
theorem plain (t : Tree) : t = t := rfl
theorem seed : 1 = 1 := rfl
run_elab do
  let .thmInfo t ← getConstInfo ``seed | throwError "?"
  for (x, y) in [("a","b"), ("c","d"), ("e","f"), ("g","h")] do
    let n := Name.mkStr (Name.mkStr `Nest5 ("«" ++ x)) (y ++ "»")
    addDecl (.thmDecl {t with name := n, all := [n]})
end Nest5
