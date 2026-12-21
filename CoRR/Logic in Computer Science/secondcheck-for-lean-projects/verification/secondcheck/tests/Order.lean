/- From the seventh refuter, 2026-12-19: what is added to a proof for Lean's replay has to stand before it in the export, whichever theorem is asked for first. -/
theorem Order.lift_mk {α β : Type} {r : α → α → Prop} (f : α → β) (h : ∀ a b, r a b → f a = f b) (a : α) : Quot.lift f h (Quot.mk r a) = f a := rfl
theorem Order.om (a b : Nat) (h : a < b) (k : 3 * a ≤ 7) : 2 * a + 1 ≤ 2 * b ∧ a < 3 := by omega
theorem Order.one : 2 + 3 = 5 := rfl
theorem Order.two : 3 + 4 = 7 := rfl
theorem Order.uni.{q1, q2} (α : Type q1) (β : Type q2) (f : Nat → α) (_ : β) : f "ab".length = f 2 := rfl
theorem Order.lift2.{q1, q2} (α : Type q1) (β : Type q2) (r : α → α → Prop) (f : α → β) (h : ∀ a b, r a b → f a = f b) (a : α) : Quot.lift f h (Quot.mk r a) = f a := rfl
