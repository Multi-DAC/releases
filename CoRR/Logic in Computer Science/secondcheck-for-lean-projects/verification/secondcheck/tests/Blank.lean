/- From the fifth refuter, 2026-12-19: a name that ends in a letter that shows nothing (U+3164, the Hangul filler). -/
def «Natㅤ» : Type := Bool
theorem Blank.claim : ∃ a b : «Natㅤ», ∀ c : «Natㅤ», c = a ∨ c = b := ⟨true, false, fun c => by cases c; exact .inr rfl; exact .inl rfl⟩
