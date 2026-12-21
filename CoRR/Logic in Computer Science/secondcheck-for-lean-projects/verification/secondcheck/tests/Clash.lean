/- A module with constants that are named like the copies that Types.lean makes of its types. The fifteenth refuter's `clash`, and more. -/
namespace Clash
inductive T | a | b
theorem first (x : T) : x = .a ∨ x = .b := by cases x <;> simp
inductive U | a | b
theorem second (x : U) : x = .a ∨ x = .b := by cases x <;> simp
end Clash
def _secondcheck_again : Nat := 3
def _secondcheck_again.Clash.T : Nat := 3
def «_secondcheck_again'».Clash.T.rec : Nat := 3
/-- A type that speaks of such a constant, and has to keep it. -/
inductive Clash.W | mk (h : _secondcheck_again.Clash.T = 3)
theorem Clash.third (x y : Clash.W) : x = y := by cases x; cases y; rfl
def _secondcheck_again' : Nat := 4
/-- And a statement that stands on the very names that Types.lean would take for a second copy. -/
theorem Clash.fourth : _secondcheck_again + 1 = _secondcheck_again' := rfl
