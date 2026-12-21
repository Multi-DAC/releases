/- From the fourth refuter, 2026-12-19. -/
/- The second variable and the second text are Greek. -/
namespace Bv
theorem claim : ∃ o ο : Nat, o < ο := ⟨0, 1, by decide⟩
theorem str : "A" ≠ "Α" := by decide
end Bv
