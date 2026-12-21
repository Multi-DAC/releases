/- From the fourth refuter, 2026-12-19. -/
/- Parts that become `x = x` in AnTT under another name for equality. -/
namespace Anti
theorem hid (a b : Nat) : a + b = b + a ∧ (∀ n m : Nat, n + m = Nat.add n m) = True := ⟨Nat.add_comm a b, by simp⟩
theorem notnot (a b : Nat) : a + b = b + a ∧ ¬ ¬ (a + b = Nat.add a b) := ⟨Nat.add_comm a b, fun h => h rfl⟩
theorem sound (a b : Nat) : a + b = b + a ∧ (∀ n m : Nat, n + m = m + n) = True := ⟨Nat.add_comm a b, by simp [Nat.add_comm]⟩
end Anti
