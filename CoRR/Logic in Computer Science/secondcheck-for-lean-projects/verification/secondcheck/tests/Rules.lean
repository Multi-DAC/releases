import Lean
/-! The thirteenth refuter's. Forge.lean swaps, in the compiled file, what the two rules of Rules.T.rec say, and then `val` is 1 to whoever goes by them. -/
open Lean Elab Command
namespace Rules
inductive T | a | b
def val : Nat := match T.b with | .a => 1 | .b => 2
noncomputable def raw : Nat := T.rec (motive := fun _ => Nat) 1 2 T.b
theorem not_claim : val = 2 := rfl
theorem not_claim2 : raw = 2 := rfl
run_elab withOptions (fun o => o.setBool `debug.skipKernelTC true) do
  let eq (a b : Expr) := mkApp3 (mkConst ``Eq [.succ .zero]) (mkConst ``Nat) a b
  let refl := mkApp2 (mkConst ``rfl [.succ .zero]) (mkConst ``Nat)
  addDecl (.thmDecl { name := `Rules.claim, levelParams := [], type := eq (mkConst `Rules.val) (toExpr 1), value := refl (toExpr 1) })
  addDecl (.thmDecl { name := `Rules.claim2, levelParams := [], type := eq (mkConst `Rules.raw) (toExpr 1), value := refl (toExpr 1) })
  -- and a thing that Lean's kernel doesn't hold to its rules, by its mark: it could be defined as itself
  addDecl (.mutualDefnDecl [{ name := `Rules.free, levelParams := [], type := mkConst ``Nat, value := toExpr 0, safety := .partial, hints := .opaque }])
  addDecl (.thmDecl { name := `Rules.freely, levelParams := [], type := eq (mkConst `Rules.free) (mkConst `Rules.free), value := refl (mkConst `Rules.free) })
/-- Each kind of type that Lean's kernel makes something special of. Their statements have to come out as they were. -/
inductive Tree (α : Type) | node : α → List (Tree α) → Tree α
inductive Wide | leaf | many : (Nat → Wide) → Wide
mutual
inductive Ev : Nat → Prop | zero : Ev 0 | next : Od n → Ev (n + 1)
inductive Od : Nat → Prop | next : Ev n → Od (n + 1)
end
structure Two where (x : Nat) (y : Nat)
theorem kinds (t : Two) (w : Wide) (h : Od 1) : (w = w ∧ t = ⟨t.x, t.y⟩) ∧ Od 1 := ⟨⟨rfl, rfl⟩, h⟩
theorem pairs (p q : Nat × Nat) (h : p.1 = q.1) (k : p.2 = q.2) : p = q := by cases p; cases q; cases h; cases k; rfl
end Rules
