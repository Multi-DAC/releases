/- From the sixth refuter, 2026-12-19: statements that differ only after the place where the report cuts them. -/
import Lean
open Lean Elab Command Meta
def Cut.make (n : Name) (len r : Nat) : MetaM Unit := do
  let s := mkStrLit (String.ofList (List.replicate len 'a')); let e ← mkEq s s
  let p ← mkAppM ``LT.lt #[mkNatLit 2, mkNatLit r]
  addDecl (.thmDecl { name := n, levelParams := [], type := mkAnd e p, value := mkApp4 (mkConst ``And.intro) e p (← mkEqRefl s) (← mkDecideProof p) })
run_meta Cut.make `Cut.a5 2000 5
run_meta Cut.make `Cut.a6 2000 6
run_meta Cut.make `Cut.big 2100000 5
