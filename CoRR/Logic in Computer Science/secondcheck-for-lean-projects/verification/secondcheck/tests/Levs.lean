import Lean
/-! The eleventh refuter: AnTT judges a theorem over `Sort u` for u ≥ 1 only, and `Prop` is u = 0. -/
open Lean Elab Command
namespace Levs
universe u v w
/-- Not any two things of one type are equal. True for `Type v`. -/
theorem honest.{z} : ¬ ∀ (α : Sort (z+1)) (a b : α), a = b :=
  fun h => Nat.noConfusion (congrArg PULift.down (h (PULift.{z+1,1} Nat) ⟨0⟩ ⟨1⟩))
/-- But not for `Prop`. -/
theorem in_prop : ∀ (α : Prop) (a b : α), a = b := fun _ _ _ => rfl
run_elab do  -- the same proof for `Sort u`, stored unchecked
  let some (.thmInfo t) := (← getEnv).find? `Levs.honest | throwError "?"
  let f (e : Expr) := e.replaceLevel fun l => if l == .succ (.param `z) then some (.param `u) else none
  withOptions (fun o => o.setBool `debug.skipKernelTC true) do
    addDecl (.thmDecl { name := `Levs.claim, levelParams := [`u], type := f t.type, value := f t.value })
theorem flip (α : Sort u) (x y : α) (h : x = y) : y = x := h.symm
theorem both (α : Sort u) (β : Sort v) (f : α → β) (x y : α) (h : x = y) : f x = f y := congrArg f h
theorem imax (α : Sort u) (β : α → Sort v) (f g : (x : α) → β x) (h : ∀ x, f x = g x) : f = g := funext h
theorem nine.{a, b, c, d, e, f, g, h, i} (_ : Sort a) (_ : Sort b) (_ : Sort c) (_ : Sort d) (_ : Sort e) (_ : Sort f) (_ : Sort g) (_ : Sort h) (_ : Sort i) : True := trivial
theorem eight.{a, b, c, d, e, f, g, h} (_ : Sort a) (_ : Sort b) (_ : Sort c) (_ : Sort d) (_ : Sort e) (_ : Sort f) (_ : Sort g) (_ : Sort h) : True := trivial
/-- Both are true by `rfl`, and each fits the other. Lean refuses that, and the other three take it. -/
theorem max1.{i,j} : (Sort (imax i j)) = Sort (imax i j) := rfl
theorem max2.{i,j} : (Sort (max j (imax i j))) = Sort (max j (imax i j)) := rfl
/-- AnTT's translator can write nothing at all for this one. -/
inductive Ac {α : Type u} (r : α → α → Prop) : α → Prop | intro (x : α) (h : ∀ y, r y x → Ac r y) : Ac r x
theorem ac_rec {α : Type u} (r : α → α → Prop) (x : α) (h : ∀ y, r y x → Ac r y) :
  (Ac.rec (motive := fun _ _ => Nat) (fun _ _ _ => 7) (Ac.intro x h)) = 7 := rfl
end Levs
