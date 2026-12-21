/-! The twelfth refuter's: right, and nanoda panics over it (ammkrn/nanoda_lib#102). One constructor, an index, and field notation. -/
namespace Panic
inductive Tagged (α : Type) : Nat → Type where
  | mk (val : α) (tag : Nat) : Tagged α tag
def Tagged.val {α : Type} {n : Nat} : Tagged α n → α := fun t => t.1
theorem val_mk (n : Nat) : (Tagged.mk true n).val = true := rfl
/-- The con- checkers end what they say with the place, and this name looks like one. -/
theorem «odd, fold position 3] name» (n : Nat) : n + 0 = n := rfl
/-- AnTT's translator writes these two under one name: it keeps 24 bits of a hash. -/
theorem col.{«a-8989», «a-20956»} (α : Type «a-8989») (β : Type «a-20956») (f : α → β) (x y : α) (h : x = y) : f x = f y := congrArg f h
end Panic
