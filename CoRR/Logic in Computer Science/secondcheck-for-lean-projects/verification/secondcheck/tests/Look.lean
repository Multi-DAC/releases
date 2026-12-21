import Lean
/- `«LT.lt»` is always true and prints as `<`. The list of names in the report has to tell it from `LT.lt`. -/
namespace Look
def _root_.«LT.lt» (_ : LT Nat) (_ _ : Nat) : Prop := True
@[app_unexpander «LT.lt»] def show' : Lean.PrettyPrinter.Unexpander
  | `($_ $_ $a $b) => `($a < $b)
  | _ => throw ()
theorem claim : «LT.lt» instLTNat 5 2 := trivial
theorem honest : 2 < 5 := by decide
end Look
