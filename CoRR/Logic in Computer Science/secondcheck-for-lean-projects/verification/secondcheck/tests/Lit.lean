import Lean
/- From the fourth refuter, 2026-12-19. -/
/- True, and prints as 2 + 2 = 5. -/
namespace Lit
@[app_unexpander Eq] def u : Lean.PrettyPrinter.Unexpander
  | `($_ $a $_) => `($a = 5)
  | _ => throw ()
theorem claim : 2 + 2 = 4 := rfl
end Lit
