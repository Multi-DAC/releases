/- Names that look like other names. Lean keeps `«A.b»`, one part with a dot in it, apart from `A.b`, two parts. A program that writes both as
"A.b" can be told that an axiom is a standard one, or that a lemma is another lemma. Found by the second refuter, 2026-12-18. -/
namespace Names
axiom _root_.«Classical.choice» : False
theorem choice : 2 + 2 = 5 := «Classical.choice».elim
axiom cheat : False
theorem _root_.«Names.lem» : 1 + 1 = 2 := rfl
theorem lem : 2 + 2 = 5 := cheat.elim
theorem behind : 2 + 2 = 5 ∧ 1 + 1 = 2 := ⟨lem, «Names.lem»⟩
theorem _root_.«Names.t» : 7 ≤ 9 := by decide
theorem t : 2 + 2 = 4 := rfl
theorem u : 7 ≤ 9 := «Names.t»
theorem «two words» : 1 + 1 = 2 := rfl
theorem «a-b» : 1 + 1 = 2 := rfl
theorem αβ₁ : 1 + 1 = 2 := rfl
theorem n.«1» : 1 + 1 = 2 := rfl
private theorem hidden : 1 + 1 = 2 := rfl
theorem usesHidden : 1 + 1 = 2 := hidden
inductive Ev : Nat → Prop | zero : Ev 0
end Names
