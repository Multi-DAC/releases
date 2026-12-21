/-! True statements that AnTT can't judge, since its reader writes something else for a name in them. -/
namespace Synt2
theorem two : ¬ ∀ s t : Lean.Syntax, s = t := fun h => by have := h .missing (.atom .none "a"); cases this
def _auto_level : Nat := 3
theorem level : _auto_level = 3 := rfl
def holds : Prop := ∀ s : Lean.Syntax, s = s
/-- The definition speaks of it and the statement doesn't. Of a definition the reader writes all as it is. -/
theorem held : holds := fun _ => rfl
end Synt2
