/-! The tenth refuter's. Honest, but its `VAdd` takes the point first. AnTT refused it, going by its own. -/
universe u v
class VAdd (P : Type u) (V : Type v) where
  vadd : P → V → P
namespace Vadd2
instance : VAdd Nat Bool := ⟨fun p v => if v then p + 1 else p⟩
theorem moved (p : Nat) : VAdd.vadd p true = p + 1 := rfl
end Vadd2
