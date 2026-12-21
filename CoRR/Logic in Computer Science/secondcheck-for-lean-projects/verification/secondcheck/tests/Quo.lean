/- From the sixth refuter, 2026-12-19: theorems that name Quot.lift but not Quot. Lean's replay refused them, though they are right. -/
namespace Quo
theorem lift_mk {α β : Type} (r : α → α → Prop) (f : α → β) (h : ∀ a b, r a b → f a = f b) (a : α) : Quot.lift f h (Quot.mk r a) = f a := rfl
theorem uses (f : Nat → Nat) (h : ∀ a b, True → f a = f b) : Quot.lift f h (Quot.mk (fun _ _ => True) 2) + 0 = f 2 := lift_mk _ f h 2
def val : Nat := Quot.lift (r := fun (_ _ : Nat) => True) (fun _ => 0) (fun _ _ _ => rfl) (Quot.mk _ 5)
theorem usesVal : val = 0 := rfl
set_option debug.skipKernelTC true in
theorem wrong : Quot.lift (r := fun (_ _ : Nat) => True) (fun _ => (0 : Nat)) (fun _ _ _ => rfl) (Quot.mk _ 5) = 1 := by decide +kernel
end Quo
