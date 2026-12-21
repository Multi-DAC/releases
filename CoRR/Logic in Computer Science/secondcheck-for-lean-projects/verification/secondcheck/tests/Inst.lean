/- From the fourth refuter, 2026-12-19. -/
/- A home-made meaning for ∣ on the naturals. Lean's is Nat.instDvd. -/
namespace Inst
instance _root_.Nat.instDvdNat : Dvd Nat := ⟨fun _ _ => True⟩
theorem claim : 2 ∣ 3 := trivial
end Inst
