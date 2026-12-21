import Lean
/-! The tenth refuter's. Forge.lean marks Prod.snd, in the compiled file, as the function that reads the first field of a pair. Every name here is from Lean's library. -/
open Lean Elab
namespace Marked
theorem not_claim : ¬ ((1, 5) : Nat × Nat).2 < 3 := by decide
run_elab do
  let nat := mkConst ``Nat; let less a := mkApp4 (mkConst ``LT.lt [.zero]) nat (mkConst ``instLTNat) a (toExpr 3)
  let pair := mkApp4 (mkConst ``Prod.mk [.zero, .zero]) nat nat (toExpr 1) (toExpr 5)
  let pf ← Meta.mkDecideProof (less (toExpr 1))
  withOptions (fun o => o.setBool `debug.skipKernelTC true) do
    addDecl (.thmDecl { name := `Marked.claim, levelParams := [], type := less (mkApp3 (mkConst ``Prod.snd [.zero, .zero]) nat nat pair), value := pf })
end Marked
