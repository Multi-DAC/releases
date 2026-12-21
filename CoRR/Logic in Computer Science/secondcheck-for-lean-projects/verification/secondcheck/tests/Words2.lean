/- A constant that has the name of a sort: `claim` says something of Bool, not of Prop. From me, 2026-12-19. -/
def «Prop» : Type := Bool
def «Type» : Type 1 := Type
theorem Words2.claim : ∃ a b : «Prop», ∀ c : «Prop», c = a ∨ c = b := ⟨true, false, fun c => by cases c; exact .inr rfl; exact .inl rfl⟩
theorem Words2.real : ∃ a b : Prop, a ≠ b := ⟨True, False, fun h => h.mp trivial⟩
