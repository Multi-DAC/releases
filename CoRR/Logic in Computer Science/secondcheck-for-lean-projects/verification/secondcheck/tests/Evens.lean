/-! The tenth refuter's. Each of these proofs is right for the others too, so six swaps in a row are rightly taken. -/
namespace Evens
def even : Nat → Bool | 0 => true | n + 1 => !(even n)
theorem e2 : even 2 = true := rfl
theorem e4 : even 4 = true := rfl
theorem e6 : even 6 = true := rfl
theorem e8 : even 8 = true := rfl
-- Marks that Lean itself makes, on an honest class and on a type with an index, for AnTT.
class Sized (α : Type) where
  size : α → Nat
inductive Upto : Nat → Type
  | zero (n : Nat) : Upto (n + 1)
  | succ (n : Nat) (i : Upto n) : Upto (n + 1)
def Upto.get : (n : Nat) → Upto n → Nat
  | _, .zero _ => 0
  | _, .succ n i => get n i + 1
instance (n : Nat) : Sized (Upto n) := ⟨Upto.get n⟩
def isZero {n : Nat} (i : Upto n) : Bool := Upto.casesOn i (fun _ => true) (fun _ _ => false)
theorem honest : Sized.size (Upto.succ 1 (.zero 0)) = 1 ∧ isZero (Upto.zero 4) = true := ⟨rfl, rfl⟩
end Evens
