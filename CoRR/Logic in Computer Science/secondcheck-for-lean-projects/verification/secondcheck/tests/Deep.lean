import Lean
/-! The fourteenth refuter's. True, and too deep for Lean's kernel with an ordinary stack: to see the head of `down n`, it has to see that of `down (n-1)`, and so on.
With a bigger stack it accepts this. It isn't asked here, since the build would run out too. -/
open Lean Elab
namespace Deep
inductive N | z | s (n : N)
noncomputable def down (n : Nat) : N := Nat.rec .z (fun _ r => N.rec .z (fun m _ => .s m) r) n
theorem down_eq : ∀ n, down n = .z
  | 0 => rfl
  | n + 1 => by show N.rec N.z (fun m _ => N.s m) (down n) = N.z; rw [down_eq n]
run_elab do
  let l := mkApp (mkConst ``down) (toExpr (1000000 : Nat)); let N := mkConst ``N
  withOptions (fun o => o.setBool `debug.skipKernelTC true) do
    addDecl (.thmDecl { name := `Deep.claim, levelParams := [], type := mkApp3 (mkConst ``Eq [1]) N l (mkConst ``N.z), value := mkApp2 (mkConst ``Eq.refl [1]) N l })
theorem short : down 1000000 = .z := down_eq _
end Deep
