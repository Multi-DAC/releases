import Lean
/-! The tenth refuter's first. Honest lemmas with names that AnTT has another lemma for, or another proof. -/
universe u v
theorem congr_fun {α : Sort u} {β : α → Sort v} (a : α) {f g : (x : α) → β x} (h : f = g) : f a = g a := h ▸ rfl
theorem Eq.trans_le {a b c : Nat} (h : b ≤ c) (e : a = b) : a ≤ c := e ▸ h
namespace Fun
theorem uses (f g : Nat → Nat) (h : f = g) : f 3 = g 3 := congr_fun 3 h
theorem small (n : Nat) (h : n = 2) : n ≤ 3 := Eq.trans_le (by decide) h
-- A private Nat.modCore_lt, which says that 1 < 2. Lean's `private` refuses that name, and a program can add it.
run_elab do
  let name := Lean.mkPrivateName (← Lean.getEnv) `Nat.modCore_lt; let says ← Lean.Elab.Term.elabTerm (← `((1 : Nat) < 2)) none; let says ← Lean.instantiateMVars says
  for (n, value) in [(name, Lean.mkApp (Lean.mkConst ``Nat.lt_succ_self) (Lean.toExpr 1)), (`Fun.half, Lean.mkConst name)] do
    Lean.addDecl (.thmDecl { name := n, levelParams := [], type := says, value })
end Fun
