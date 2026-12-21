/- From the fifth refuter, 2026-12-19: two statements that differ in a universe level alone; one is true and the other false. -/
namespace Univ
def AllEqual.{u} : Prop := ∀ (α : Sort u) (a b : α), a = b
theorem yes : AllEqual.{0} := fun _ _ _ => rfl
theorem no : ¬ AllEqual.{1} := fun h => absurd (h Bool true false) (by decide)
def Inj.{w, v} : Prop := ∀ α : Type v, ∃ β : Type (max w v), Nonempty (α → β)
theorem greek.{o, ο} : Inj.{o, ο} := fun α => ⟨ULift α, ⟨fun a => ⟨a⟩⟩⟩
theorem unit : PUnit.unit.{1} = PUnit.unit.{1} ∧ [1] = [1] := ⟨rfl, rfl⟩
theorem space.{«u 1»} (α : Sort «u 1») (x y : α) (h : x = y) : y = x := h.symm  -- the sixth refuter's
end Univ
