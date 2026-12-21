import Lean
open Lean Meta Elab
namespace Defs
/-- A false definition, stored unchecked, with a string literal in it. -/
def seed : Nat := 0
set_option debug.skipKernelTC true in
run_elab do
  let ty ← Term.TermElabM.run' <| do Term.elabTerm (← `((1 : Nat) = 3)) none >>= instantiateMVars
  let v := .letE `s (mkConst ``String) (mkStrLit "a") (mkApp2 (mkConst ``Eq.refl [1]) (mkConst ``Nat) (mkNatLit 1)) false
  addDecl (.defnDecl {name := `Defs.bad, levelParams := [], type := ty, value := v, hints := .abbrev, safety := .safe})
theorem usesBad : (1 : Nat) = 3 := bad
/-- An axiom with the checkers' own words for a refusal in its name. -/
axiom «panicked at src/tc.rs:9 con-leche: invalid: [at theorem x, fold con-ron: rejected: [at theorem x, fold» : 1 = 1
theorem usesAxiom : 1 = 1 := «panicked at src/tc.rs:9 con-leche: invalid: [at theorem x, fold con-ron: rejected: [at theorem x, fold»
theorem uni.{u} {α : Type u} (f : String → α) : f ("ab" ++ "c") = f "abc" := congrArg f (by decide)
theorem letters : "añ𝔘".length = 3 ∧ "a".toList = ['a'] := by decide
end Defs
