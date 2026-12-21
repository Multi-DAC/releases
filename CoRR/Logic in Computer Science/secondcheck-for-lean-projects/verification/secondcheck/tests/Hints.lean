import Lean
/-! Wren's second look, 2026-12-20. Definitions with a hint of when to unfold them that Lean never makes, a 3 (it has 0 to 2), and one marked with a 3 where Lean says
unsafe, safe or partial with 0 to 2. Nothing here is false. One as Lean makes it is in HintsOk.lean, since AnTT's reader reads all of a module. -/
open Lean
namespace Hints
inductive Fake | a | b | c (x : UInt32) | d (x : UInt32)
end Hints
run_cmd Lean.Elab.Command.liftCoreM <| unsafe do
  let defn (n : Name) (hints : ReducibilityHints) (safety : DefinitionSafety) := addDecl (.defnDecl { name := n, levelParams := [], type := mkConst ``Nat, value := mkNatLit 2, hints, safety })
  defn `Hints.three (unsafeCast (Hints.Fake.d 99)) .safe
  defn `Hints.byte .abbrev (unsafeCast (3 : UInt8))
theorem Hints.uses3 : Hints.three = Hints.three := rfl
theorem Hints.usesByte : Hints.byte = Hints.byte := rfl
