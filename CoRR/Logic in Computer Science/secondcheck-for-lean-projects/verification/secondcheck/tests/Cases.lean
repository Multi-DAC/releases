import Lean
/- What a refuter used against secondcheck on 2026-12-18, kept as tests. tests/run.py compiles this in a copy of a small project. -/
namespace Cases
/-- Not a theorem: a definition of a false proposition. -/
def FalseClaim : Prop := (1 : Nat) = 2
def W : Prop := True
@[app_unexpander W] def showW : Lean.PrettyPrinter.Unexpander
  | _ => `(∀ n : Nat, n = n + 1)
/-- True, but prints as a false statement. -/
theorem spoof : W := True.intro
/-- Two true theorems; the proof of either also proves the other. -/
theorem dq_a : 2 + 2 = 4 := rfl
theorem dq_b : 4 = 4 := rfl
theorem mixed (a b : Nat) : a + b = b + a ∧ b = b := ⟨Nat.add_comm a b, rfl⟩
theorem mixed' (a b : Nat) : b = b ∧ a + b = b + a := ⟨rfl, Nat.add_comm a b⟩
theorem plain (a b : Nat) : a + b = b + a := Nat.add_comm a b
/-- True. Lean 4.35.0's `leanchecker --from-export` refuses it (lean4#15643, fixed in a later version); the other four accept it. -/
theorem str : ("ab" ++ "c") = "abc" := by decide
set_option debug.skipKernelTC true in
/-- False, with the same kind of literal: the fault above must not hide it. -/
theorem str_wrong : ("ab" ++ "c") = "abd" := by decide +kernel
theorem unfinished : (2 : Nat) ^ 5 = 33 := sorry
set_option debug.skipKernelTC true in
/-- False: the sum is 15. -/
theorem wrong : (List.range 6).foldl (· + ·) 0 = 16 := by decide +kernel
end Cases
