/- From the fourth refuter, 2026-12-19. -/
/- Lean makes `Lean.RArray.size.eq_def` on demand here, with another proof than the official library's copy. -/
open Lean in
theorem RA.size_leaf (x : Nat) : (RArray.leaf x).size = 1 := by unfold RArray.size; rfl
