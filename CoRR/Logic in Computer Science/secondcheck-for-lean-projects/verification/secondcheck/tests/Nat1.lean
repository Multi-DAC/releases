/-! The ninth refuter's. All true, but to refuse the proof of one for the other, a checker has to count to 200000: nanoda ran out of stack, and both con- checkers out of steps. -/
namespace Nat1
def collatz : Nat → Nat → Nat
  | 0, _ => 0
  | k+1, n => if n = 1 then 0 else 1 + collatz k (if n % 2 = 0 then n / 2 else 3 * n + 1)
theorem c27 : collatz 200 27 = 111 := by decide +kernel
theorem c97 : collatz 200 97 = 118 := by decide +kernel
def sum : Nat → Nat | 0 => 0 | n+1 => sum n + (n+1)
theorem sum_eq (n : Nat) : 2 * sum n = n * (n+1) := by
  induction n with
  | zero => rfl
  | succ n ih => rw [sum, Nat.mul_add, ih]; grind
theorem big1 : 2 * sum 100000 = 10000100000 := by rw [sum_eq]
theorem big2 : 2 * sum 200000 = 40000200000 := by rw [sum_eq]
end Nat1
