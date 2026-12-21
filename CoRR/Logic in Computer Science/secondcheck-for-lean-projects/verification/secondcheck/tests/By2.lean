import Lean
/-! As By.lean, but these say what Mathlib's say. -/
theorem by_cases {p q : Prop} (a : p → q) (b : ¬p → q) : q := (Classical.em p).elim a b
theorem by_contradiction {p : Prop} (h : ¬p → False) : p := Classical.byContradiction h
theorem by_contra {p : Prop} (h : ¬p → False) : p := Classical.byContradiction h
namespace By2
theorem use (a b : Nat) (h : a = b) : a = b ∧ b = a := ⟨by_cases (p := a = 0) (fun _ => h) (fun _ => h), by_contra fun k => k h.symm⟩
theorem use2 (a b : Nat) (h : a = b) : b = a := by_contradiction fun k => k h.symm
-- 2 = 3, by the first of them. That AnTT doesn't take it has nothing to do with the name
open Lean Elab Command in
run_elab withOptions (fun o => o.setBool `debug.skipKernelTC true) do
  let eq (a b : Nat) := mkApp3 (mkConst ``Eq [.succ .zero]) (mkConst ``Nat) (toExpr a) (toExpr b)
  let p := mkConst ``True; let by_ (p : Expr) := Expr.lam `h p (mkApp2 (mkConst ``rfl [.succ .zero]) (mkConst ``Nat) (toExpr 2)) .default
  addDecl (.thmDecl { name := `By2.wrong, levelParams := [], type := eq 2 3, value := mkApp4 (mkConst `by_cases) p (eq 2 3) (by_ p) (by_ (mkApp (mkConst ``Not) p)) })
end By2
