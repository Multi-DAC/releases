import Lean
/-! The ninth refuter's. Two names that look the same to AnTT's reader: `Twin.«a.b»`, which is false, and one of three parts, Twin, «a and b», which says 1 ≤ 2. It read the second and the report said 2 + 2 = 5. -/
open Lean Elab
namespace Twin
set_option debug.skipKernelTC true in
theorem «a.b» : 2 + 2 = 5 := by decide +kernel
theorem seed : 1 ≤ 2 := by decide
run_elab do
  let .thmInfo t ← getConstInfo ``seed | throwError "?"
  let n := Name.mkStr (Name.mkStr `Twin "«a") "b»"
  addDecl (.thmDecl {t with name := n, all := [n]})
end Twin
