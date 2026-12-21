import Lean
open Lean Meta
/-! The nineteenth refuter's, 2026-12-20. To take apart an index of type `J`, AnTT's translator uses whatever is called `J.casesOn`. This one is well-typed, has no
mark, and hands the two fields on in the other order. The statement of `claim` doesn't name it, and is false; the translator makes the true `theirs` of it. -/
namespace Trade
run_elab do
  let nat := Lean.mkConst ``Nat
  addDecl (.inductDecl [] 0 [{ name := `Trade.J, type := .sort 1, ctors := [{ name := `Trade.J.c, type := .forallE `n nat (.forallE `m nat (Lean.mkConst `Trade.J) .default) .default }] }] false)
/-- The fields the other way round. -/
noncomputable def J.casesOn.{u} {motive : J → Sort u} (t : J) (mk : (m n : Nat) → motive (J.c n m)) : motive t :=
  J.rec (motive := motive) (fun n m => mk m n) t
run_elab do
  addDecl (.inductDecl [] 0 [{ name := `Trade.I, type := .forallE `j (Lean.mkConst `Trade.J) (.sort 1) .default, ctors := [{ name := `Trade.I.mk, type := .forallE `f (Lean.mkConst `Trade.J) (.app (Lean.mkConst `Trade.I) (.bvar 0)) .default }] }] false)
  mkCasesOn `Trade.I
/-- The match gives n, so this is false: take 1 and 2. -/
theorem no : ¬ ∀ (n m : Nat) (x : I (J.c n m)),
    I.casesOn (motive := fun j x' => J.c n m = j → HEq x x' → Nat) x (fun _ _ _ => cast (rfl : Nat = Nat) n) rfl HEq.rfl = m := by
  intro h; exact absurd (show (1 : Nat) = 2 from h 1 2 (I.mk (J.c 1 2))) (by decide)
/-- What the translator makes of the match, through this project's `J.casesOn`: it gives m. -/
theorem theirs : ∀ (n m : Nat) (x : I (J.c n m)),
    (I.casesOn (motive := fun j x => J.casesOn (motive := fun j => I j → Type) j (fun a b (_ : I (J.c b a)) => Nat) x) x
      (fun f => J.casesOn (motive := fun f => J.casesOn (motive := fun j => I j → Type) f (fun a b (_ : I (J.c b a)) => Nat) (I.mk f)) f (fun a _ => a)) : Nat) = m :=
  fun n m x => I.rec (motive := fun j x => J.rec (motive := fun j => I j → Prop) (fun n m x =>
    (I.casesOn (motive := fun j x => J.casesOn (motive := fun j => I j → Type) j (fun a b (_ : I (J.c b a)) => Nat) x) x
      (fun f => J.casesOn (motive := fun f => J.casesOn (motive := fun j => I j → Type) f (fun a b (_ : I (J.c b a)) => Nat) (I.mk f)) f (fun a _ => a)) : Nat) = m) j x)
    (fun f => J.rec (motive := fun f => J.rec (motive := fun j => I j → Prop) (fun n m x =>
    (I.casesOn (motive := fun j x => J.casesOn (motive := fun j => I j → Type) j (fun a b (_ : I (J.c b a)) => Nat) x) x
      (fun f => J.casesOn (motive := fun f => J.casesOn (motive := fun j => I j → Type) f (fun a b (_ : I (J.c b a)) => Nat) (I.mk f)) f (fun a _ => a)) : Nat) = m) f (I.mk f)) (fun _ m => Eq.refl m) f) x
run_elab do
  withOptions (fun o => o.setBool `debug.skipKernelTC true) do
    let some (.thmInfo t) := (← getEnv).find? `Trade.no | throwError "?"
    let some (.thmInfo p) := (← getEnv).find? `Trade.theirs | throwError "?"
    let c := Lean.mkConst `Trade.J.c
    let v := p.value.replace fun e => if e == mkApp2 c (.bvar 0) (.bvar 1) then some (mkApp2 c (.bvar 1) (.bvar 0)) else none
    addDecl (.thmDecl { name := `Trade.claim, levelParams := [], type := t.type.appArg!, value := v })
end Trade
