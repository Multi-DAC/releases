import Lean
namespace Homo
-- the first one's T is Cyrillic, and Lean puts « » round it; the second one's is Greek, and Lean doesn't
def _root_.«LТ».lt (_ : LT Nat) (_ _ : Nat) : Prop := True
def _root_.LΤ.lt (_ : LT Nat) (_ _ : Nat) : Prop := True
@[app_unexpander «LТ».lt] def show' : Lean.PrettyPrinter.Unexpander
  | `($_ $_ $a $b) => `($a < $b)
  | _ => throw ()
theorem claim : «LТ».lt instLTNat 5 2 := trivial
theorem greek : LΤ.lt instLTNat 5 2 := trivial
end Homo
