import Lean
/- Shapes that the cases had left out, found on 2026-12-19 by listing the lines that no case ran: levels with max and imax, a let, and a bare projection. -/
namespace Raw
open Lean Elab Term in
elab "first! " x:term : term => do return .proj ``Prod 0 (← elabTerm x none)
theorem levels.{u, v} (P : Sort (imax u v)) (Q : Sort (max 1 u v)) (_ : Q) (x : P) : x = x := rfl
theorem first (p : Nat × Nat) : (first! p) = p.1 := rfl
theorem lets (n : Nat) : (let k := n + 1; k = k) ∧ n = n := ⟨rfl, rfl⟩
end Raw
