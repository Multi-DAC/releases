import Lean
/-! Wren's, 2026-12-20. AnTT's translator takes `S.recOn` of a structure for Lean's, by its name. This one hands on the two fields the other way round. Nothing here is false. -/
open Lean
run_cmd Lean.Elab.Command.liftCoreM do  -- declared so, the type gets no `recOn`
  let nat := mkConst ``Nat
  addDecl (.inductDecl [] 0 [{ name := `Rec.S, type := .sort 1, ctors := [{ name := `Rec.S.mk, type := .forallE `a nat (.forallE `b nat (mkConst `Rec.S) .default) .default }] }] false)
namespace Rec
theorem S.recOn {motive : S → Prop} (t : S) (h : (a b : Nat) → motive (S.mk b a)) : motive t := S.rec (motive := motive) (fun a b => h b a) t
noncomputable def S.first (s : S) : Nat := S.rec (motive := fun _ => Nat) (fun a _ => a) s
theorem swapped (s : S) : s.first = s.first := S.recOn (motive := fun x => x.first = x.first) s fun _ b => show b = b from rfl
structure T where
  a : Nat
  b : Nat
theorem fine (t : T) (p : Nat × Nat) (h : 1 = 1 ∧ 2 = 2) : t.a = t.a ∧ p.1 = p.1 ∧ 2 = 2 :=
  ⟨T.recOn (motive := fun x => x.a = x.a) t fun _ _ => rfl, Prod.recOn (motive := fun x => x.1 = x.1) p fun _ _ => rfl, And.recOn (motive := fun _ => 2 = 2) h fun _ y => y⟩
end Rec
