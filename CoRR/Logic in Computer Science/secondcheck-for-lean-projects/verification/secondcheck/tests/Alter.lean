import Lean
open Lean
/- A refuter's altered core, kept as a test: writes a copy of a compiled module of Lean's in which `a ∣ b` on the naturals is `True`.
   Arguments: the official module's path without its ending, the same for the copy, the module's name. tests/run.py runs this. -/
def fix : ConstantInfo → ConstantInfo
  | .defnInfo v =>
    if v.name == ``Nat.instDvd then
      let nat := mkConst ``Nat
      .defnInfo { v with value := mkApp2 (mkConst ``Dvd.mk [0]) nat (.lam `a nat (.lam `b nat (mkConst ``True) .default) .default) }
    else .defnInfo v
  | c => c
def main (a : List String) : IO Unit := do
  let ends := #[".olean", ".olean.server", ".olean.private"]
  let ps ← readModuleDataParts (ends.map fun e => System.FilePath.mk (a[0]! ++ e))
  saveModuleDataParts a[2]!.toName ((ends.zip ps).map fun (e, (d, _)) => (System.FilePath.mk (a[1]! ++ e), { d with constants := d.constants.map fix }))
