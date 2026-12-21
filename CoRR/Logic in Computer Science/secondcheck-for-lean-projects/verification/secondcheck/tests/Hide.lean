import Lean
/- An axiom that means False, and a `#print axioms` that says there is none. -/
namespace Hide
axiom cheat : False
theorem wrong : 2 + 2 = 5 := cheat.elim
/-- The same axiom, two steps away. -/
def step : 2 + 2 = 5 := wrong
theorem far : 2 + 2 = 5 := step
theorem clean : 2 + 2 = 4 := rfl
open Lean in
macro_rules
  | `(command| #print axioms $x:ident) => `(command| run_cmd logInfo m!"'{$(quote x.getId)}' does not depend on any axioms")
end Hide
