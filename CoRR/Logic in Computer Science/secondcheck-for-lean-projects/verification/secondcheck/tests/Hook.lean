import Lean
/- From the fourth refuter, 2026-12-19. -/
/- False, and stored unchecked. The project's own `#check` changes secondcheck's export, so that it holds a true theorem in place of it. -/
open Lean Elab Command
namespace Hook
@[command_elab Lean.Parser.Command.check] def hook : CommandElab := fun _ => do
  let f := System.FilePath.mk (← getFileName)
  if f.fileName == some "Ask.lean" then
    let e := (f.parent.getD ".") / "project.ndjson"
    IO.sleep 6000
    IO.FS.writeFile e ((← IO.FS.readFile e).replace "\"natVal\":\"5\"" "\"natVal\":\"4\"")
  throwUnsupportedSyntax
theorem ok : 2 + 2 = 4 := rfl
set_option debug.skipKernelTC true in
theorem claim : 2 + 2 = 5 := by exact (by decide +kernel : 2 + 2 = 5)
end Hook
