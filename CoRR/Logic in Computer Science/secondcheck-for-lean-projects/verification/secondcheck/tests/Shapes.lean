/- Statements that are hard to read, and shapes that AnTT treats in its own way. -/
namespace Shapes
theorem under (a b : Nat) : a + b = b + a ∧ ∀ c : Nat, c = c := ⟨Nat.add_comm a b, fun _ => rfl⟩
theorem ex (a b : Nat) : a + b = b + a ∧ ∃ c : Nat, c = c := ⟨Nat.add_comm a b, 0, rfl⟩
theorem or (a b : Nat) : a + b = b + a ∧ (b = b ∨ a = a) := ⟨Nat.add_comm a b, .inl rfl⟩
theorem iff (a b : Nat) : a + b = b + a ∧ (b = b ↔ a = a) := ⟨Nat.add_comm a b, fun _ => rfl, fun _ => rfl⟩
theorem plain (a b : Nat) : a + b = b + a := Nat.add_comm a b
theorem l : 4 = 4 := rfl
theorem swap : 2 + 2 = 4 := l
inductive Tree | node : List Tree → Tree
theorem tree (t : Tree) : t = t := rfl
theorem deep (n : Nat) : Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (0)))))))))))))))))))))))))))))))))))))))))))))))))))))))))))))))))))))) + n = Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (Nat.succ (0*5)))))))))))))))))))))))))))))))))))))))))))))))))))))))))))))))))))))) + n := rfl
end Shapes
