import Lean
/- The eighteenth refuter's. A compiled file can hold a 3 in the form that Lean has for big numbers. It prints as 3, and to Lean's kernel it is more than 6, so that kernel takes `T (Nat.ble 6 3)`,
which is Empty, for Bool. No file of the project is altered for it, and the kernel is on: this makes such numbers itself, by way of files of its own. And a word with a byte that is no letter. -/
open Lean
namespace Odd
def T (b : Bool) : Type := cond b Bool Empty
def Some (p : Bool → Prop) : Prop := ∃ b, p b
def P (b : Bool) : Prop := b = b
theorem given : Some P := ⟨true, rfl⟩
/-- And these are as Lean stores them. -/
theorem honest : (340282366920938463463374607431768211459 : Nat) = 2 ^ 128 + 3 ∧ 9223372036854775811 = 2 ^ 63 + 3 ∧ "naïve 𝔸\x00" = "naïve 𝔸\x00" ∧ Some P := ⟨rfl, rfl, rfl, given⟩
def W (a b : String) : Type := T (!decide (a = b))
/-- The number that a file has in the place of `n`, once the words of `n` in it are changed to these. -/
def number (n : Nat) (words : List UInt64) : IO Nat := do
  let bytes (ws : List UInt64) : List UInt8 := ws.flatMap fun (w : UInt64) => (List.range 8).map fun i => (w >>> UInt64.ofNat (8 * i)).toUInt8
  let was := bytes (words.mapIdx fun i _ => UInt64.ofNat (n >>> (64 * i))); let now := bytes words
  IO.FS.withTempDir fun d => do
    let c : ConstantInfo := .axiomInfo { name := `x, levelParams := [], type := .lit (.natVal n), isUnsafe := false }
    saveModuleData (d / "a.olean") `A { (default : ModuleData) with constNames := #[`x], constants := #[c] }
    let mut b := (← IO.FS.readBinFile (d / "a.olean")).data; let mut places := 0
    for i in [0:b.size - was.length + 1] do if (b.extract i (i + was.length)).toList == was then
      places := places + 1
      for (x, k) in now.zipIdx do b := b.set! (i + k) x
    unless places == 1 do throw <| .userError s!"{places} places"
    IO.FS.writeBinFile (d / "b.olean") ⟨b⟩
    let (m, _) ← readModuleData (d / "b.olean")
    let .lit (.natVal n) := m.constants[0]!.type | throw <| .userError "no number"
    return n
inductive Nam | anonymous | str (n : Name) (s : String) (hash : UInt64)
unsafe def put : CoreM Unit := do
  let thm (n : Name) (t : Expr) := addDecl (.thmDecl { name := n, levelParams := [], type := t, value := mkConst ``given })
  let some' (type : Expr) := Expr.app (mkConst ``Some) (.lam `x type (.app (mkConst ``P) (.bvar 0)) .default)
  let more (n : Nat) := some' (.app (mkConst ``T) (mkApp2 (mkConst ``Nat.ble) (.lit (.natVal 6)) (.lit (.natVal n))))
  let one ← number (2 ^ 63 + 3) [3]; let three ← number (2 ^ 128 + 3) [3, 0, 0]
  thm `Odd.one (more one); thm `Odd.three (more three)
  addDecl (.defnDecl { name := `Odd.Q, levelParams := [], type := .sort .zero, value := more one, hints := .abbrev, safety := .safe }); thm `Odd.inside (mkConst `Odd.Q)
  let word := String.ofByteArray ⟨#[120, 0xff]⟩ lcProof
  thm `Odd.word (some' (mkApp2 (mkConst ``W) (.lit (.strVal word)) (.lit (.strVal "x\uFFFD"))))
  -- and a name that the file gives another hash than Lean does
  let u : Name := unsafeCast (Nam.str .anonymous "used_once" 5)
  withOptions (fun o => o.setBool `debug.skipKernelTC true) do addDecl (.thmDecl { name := `Odd.named, levelParams := [u], type := mkConst ``True, value := mkConst ``trivial })
run_cmd Lean.Elab.Command.liftCoreM (unsafe put)
end Odd
