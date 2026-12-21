/- From the fifth refuter, 2026-12-19: where AnTT's side comes out as x = x, and where it doesn't (h4, h5, h7). -/
namespace Sides
theorem h1 (a b : Nat) : a + b = b + a ∧ HEq (a + b) (Nat.add a b) := ⟨Nat.add_comm a b, HEq.rfl⟩
theorem h3.{u} (α : Type u) (x : α) (a b : Nat) : a + b = b + a ∧ x = x := ⟨Nat.add_comm a b, rfl⟩
theorem h4 (a b c d : Nat) (h : a = c) (k : b = d) : (a, b) = (c, d) := by rw [h, k]
theorem h5.{u} (α : Type u) (x y : α) (h : x = y) : y = x := h.symm
theorem h6 (a b : Nat) : a + b = b + a ∧ (a, b) = (a, b) := ⟨Nat.add_comm a b, rfl⟩
theorem h7 (a b : Nat) (h : a = b) : HEq a b := heq_of_eq h
end Sides
