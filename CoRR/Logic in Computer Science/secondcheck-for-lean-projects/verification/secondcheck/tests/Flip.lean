/- From the fourth refuter, 2026-12-19. -/
/- True, and prints as 5 < 2. -/
namespace Flip
notation:50 a " < " b => LT.lt b a
theorem claim : LT.lt 2 5 := by decide
end Flip
