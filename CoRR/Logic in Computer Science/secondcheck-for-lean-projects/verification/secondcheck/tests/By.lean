/-! The thirteenth refuter's: AnTT's translator takes these names for Mathlib's, and they aren't in its list of names. -/
theorem by_cases {p q : Prop} (a : p) (b : q) : p ∧ q := ⟨a, b⟩
namespace By
theorem use (a b : Nat) (h : a = b) (k : b = a) : a = b ∧ b = a := by_cases h k
end By
