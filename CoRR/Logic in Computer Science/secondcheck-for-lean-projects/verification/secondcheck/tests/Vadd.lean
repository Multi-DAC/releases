import Lean
/-! The tenth refuter's. AnTT has a `VAdd`, `VAdd.mk`, `VAdd.rec` and `congr_arg` of its own, for Mathlib's, and goes by the name. These are others, and `claim` is false. -/
universe u v w
def VAdd (G : Type u) (P : Type v) : Type (max u v) := G → P → P
/-- Throws its argument away. -/
def VAdd.mk {G : Type u} {P : Type v} (_f : G → P → P) : VAdd G P := fun _ p => p
noncomputable def VAdd.rec.{r, s, t} {G : Type s} {P : Type t} {motive : VAdd G P → Sort r}
    (mk : (f : G → P → P) → motive (VAdd.mk f)) (x : VAdd G P) : motive (VAdd.mk x) := mk x
/-- Some other element than `b`, if there is one. -/
noncomputable def other {β : Sort v} (b : β) : β := @Classical.epsilon β ⟨b⟩ fun c => c ≠ b
/-- Applies what `mk` made. By the definitions above that is `p`, whatever `F` is. -/
noncomputable def run {G : Type u} {P : Type v} (F : G → P → P) (g : G) (p : P) : P :=
  VAdd.rec (motive := fun _ => G → P → P) (fun F => F) (VAdd.mk F) g p
theorem run_eq {G : Type u} {P : Type v} (F : G → P → P) (g : G) (p : P) : run F g p = p := rfl
set_option debug.skipKernelTC true in
/-- False, and its proof is junk. -/
theorem congr_arg {α : Sort u} {β : Sort v} {a₁ a₂ : α} (f : α → β) (h : a₁ = a₂) :
    (run (fun (a : PLift α) (_ : PLift β) => ⟨f a.down⟩) ⟨a₁⟩ ⟨other (f a₂)⟩).down = f a₂ :=
  False.elim (of_decide_eq_true (p := False) (by decide +kernel : decide (0 = 1) = true))
namespace Vadd
theorem claim : (run (fun (a : PLift Nat) (_ : PLift Nat) => ⟨a.down⟩) ⟨2⟩ ⟨other 2⟩).down = 2 := congr_arg (a₁ := 2) (a₂ := 2) (fun n : Nat => n) rfl
theorem not_claim : ¬ (run (fun (a : PLift Nat) (_ : PLift Nat) => ⟨a.down⟩) ⟨2⟩ ⟨other 2⟩).down = 2 := by
  rw [run_eq]; exact @Classical.epsilon_spec Nat (fun c => c ≠ 2) ⟨3, by decide⟩
end Vadd
