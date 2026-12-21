/- From the seventh refuter, 2026-12-19: to Lean `aliased` is ambiguous here, though only one theorem has that name. It is so only for a name without a dot. -/
theorem Alias.B.aliased : 1 = 1 := rfl
theorem aliased : 2 = 2 := rfl
export Alias.B (aliased)
