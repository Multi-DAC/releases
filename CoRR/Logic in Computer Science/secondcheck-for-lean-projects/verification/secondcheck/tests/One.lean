/- From the eighth refuter, 2026-12-19, when the control was still a proof swapped for another: a swapped proof that is valid and no longer names Quot, where the old one did. Lean's
   replay then refused it, and the checkers that rightly took it were said to have failed. Whether it happens hangs on the theorem's name, hence the copies. -/
namespace One
theorem z1 (n : Nat) : Quot.lift (r := Eq) (fun x => x) (fun _ _ h => h) (Quot.mk _ n) = n := (congrArg (Quot.lift (r := Eq) (fun x => x) (fun _ _ h => h)) (Eq.refl (Quot.mk _ n))).trans (Nat.add_zero n)
theorem z2 (n : Nat) : Quot.lift (r := Eq) (fun x => x) (fun _ _ h => h) (Quot.mk _ n) = n := (congrArg (Quot.lift (r := Eq) (fun x => x) (fun _ _ h => h)) (Eq.refl (Quot.mk _ n))).trans (Nat.add_zero n)
theorem z3 (n : Nat) : Quot.lift (r := Eq) (fun x => x) (fun _ _ h => h) (Quot.mk _ n) = n := (congrArg (Quot.lift (r := Eq) (fun x => x) (fun _ _ h => h)) (Eq.refl (Quot.mk _ n))).trans (Nat.add_zero n)
theorem D : 2 = 2 := rfl
theorem A : 1 + 1 = 2 := (congrArg (Quot.lift (r := fun (_ _ : Nat) => True) (fun _ => 2) (fun _ _ _ => rfl)) (Eq.refl (Quot.mk _ 0)))
theorem B2.{u} (α : Type u) (x : α) : Quot.lift (r := fun (_ _ : Nat) => True) (fun _ => 1 + 1) (fun _ _ _ => rfl) (Quot.mk _ 5) = 2 ∧ x = x := ⟨A, rfl⟩
theorem B3.{u} (α : Type u) (x : α) : Quot.lift (r := fun (_ _ : Nat) => True) (fun _ => 1 + 1) (fun _ _ _ => rfl) (Quot.mk _ 5) = 2 ∧ x = x := ⟨A, rfl⟩
end One
/- Mine: a definition that names Quot only through the old proof of a theorem. A definition can't be written another way. -/
namespace After
def val : { n : Nat // 1 + 1 = 2 } := ⟨Quot.lift (r := fun (_ _ : Nat) => True) (fun _ => 0) (fun _ _ _ => rfl) (Quot.mk _ 5), One.A⟩
def val2 : { n : Nat // 1 + 1 = 2 } := ⟨Quot.lift (r := fun (_ _ : Nat) => True) (fun _ => 0) (fun _ _ _ => rfl) (Quot.mk _ 5), One.A⟩
def val3 : { n : Nat // 1 + 1 = 2 } := ⟨Quot.lift (r := fun (_ _ : Nat) => True) (fun _ => 0) (fun _ _ _ => rfl) (Quot.mk _ 5), One.A⟩
theorem last.{qz} (α : Type qz) (x : α) : val.1 = 0 ∧ x = x := ⟨rfl, rfl⟩
theorem last2.{qz} (α : Type qz) (x : α) : val2.1 = 0 ∧ x = x := ⟨rfl, rfl⟩
theorem last3.{qz} (α : Type qz) (x : α) : val3.1 = 0 ∧ x = x := ⟨rfl, rfl⟩
end After
/- The other way round: a new proof that names Quot.lift but not Quot, and the old one neither. Lean's replay goes by an order of its own, in which b, k and p come
   before Quot and t after it (asked of Name.quickCmp in both releases); t is written another way for it and so would have loaded Quot in time. -/
namespace Back
theorem t : Quot.lift (r := fun (_ _ : Nat) => True) (fun _ => 0) (fun _ _ _ => rfl) (Quot.mk _ 5) = 0 := rfl
theorem b : 0 = 0 := rfl
theorem k : 0 = 0 := rfl
theorem p : 0 = 0 := rfl
end Back
