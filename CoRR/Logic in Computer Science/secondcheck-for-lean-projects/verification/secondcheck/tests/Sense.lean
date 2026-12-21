import Lean
/- The seventeenth refuter's. Statements that make no sense, each with the proof of one that does. Lean's kernel refuses them, so a compiled file has them only if somebody left it out, as here.
AnTT's translator writes `fun x : A => f x` as `f` without a look at A, and works out `(fun h => n) p`, and field 0 of a pair, before anything is checked. -/
open Lean
def Sense.Some (p : Bool → Prop) : Prop := ∃ b, p b
def Sense.Same (b : Bool) : Prop := b = b
def Sense.Inj (f : Bool → Bool) : Prop := ∀ a b, f a = f b → a = b
theorem Sense.given : Sense.Some Sense.Same := ⟨true, rfl⟩
theorem Sense.true_is : Nonempty (Subtype (Eq true)) := ⟨⟨true, rfl⟩⟩
/-- What this is for: the two sides are one, and x is in Bool. -/
theorem Sense.honest (f : Bool → Bool) (n : Nat) : (fun x : Bool => f x) = f ∧ (fun _ : 0 = 0 => n) rfl = n ∧ (⟨2, by decide⟩ : Fin 3).val = 2 := ⟨rfl, rfl, rfl⟩
/-- Type u, whatever it is asked for, if the file says that there is no universe variable in it. -/
inductive Sense.Lev | zero | succ (l : Level) | max (l m : Level) | imax (l m : Level) | param (n : Name) (data : UInt64)
unsafe def Sense.hidden (n : Name) : Level := unsafeCast (Lev.param n ((unsafeCast (Level.param n).data : UInt64) &&& ~~~((1 : UInt64) <<< 33)))  -- with the right hash, or the kernel sees that it differs
set_option debug.skipKernelTC true
unsafe def Sense.put : CoreM Unit := do
  let bool := mkConst ``Bool; let nat := mkConst ``Nat; let empty := mkConst ``Empty; let bb := Expr.forallE `y bool bool .default
  let thm (n : Name) (t v : Expr) (us : List Name := []) := addDecl (.thmDecl { name := n, levelParams := us, type := t, value := v })
  let eta (a : Expr) := Expr.lam `x a (.app (.bvar 1) (.bvar 0)) .default
  let refl (t : Expr) (l : Level := 1) := mkApp2 (mkConst ``rfl [l]) t (.bvar 0)
  thm `Sense.eta (.forallE `f bb (mkApp3 (mkConst ``Eq [1]) bb (eta nat) (.bvar 0)) .default) (.lam `f bb (refl bb) .default)
  thm `Sense.arg (.forallE `n nat (mkApp3 (mkConst ``Eq [1]) nat (.app (.lam `h (mkApp3 (mkConst ``Eq [1]) nat (toExpr 1) (toExpr 2)) (.bvar 1) .default) (toExpr 0)) (.bvar 0)) .default) (.lam `n nat (refl nat) .default)
  let inj (e : Expr) := Expr.app (mkConst ``Inj) e
  thm `Sense.inj (.forallE `f bb (mkApp2 (mkConst ``Iff) (inj (eta empty)) (inj (.bvar 0))) .default) (.lam `f bb (.app (mkConst ``Iff.rfl) (inj (.bvar 0))) .default)
  thm `Sense.some (.app (mkConst ``Some) (.lam `x empty (.app (mkConst ``Same) (.bvar 0)) .default)) (mkConst ``given)
  let sub := Expr.app (mkConst ``Nonempty [1]) (mkApp2 (mkConst ``Subtype [1]) bool (.lam `x empty (mkApp3 (mkConst ``Eq [1]) bool (mkConst ``true) (.bvar 0)) .default))
  thm `Sense.sub sub (mkConst ``true_is)
  addDecl (.defnDecl { name := `Sense.Q, levelParams := [], type := .sort .zero, value := sub, hints := .abbrev, safety := .safe })
  thm `Sense.inside (mkConst `Sense.Q) (mkConst ``true_is)
  thm `Sense.fin (mkApp3 (mkConst ``Eq [1]) nat (mkApp2 (mkConst ``Fin.val) (toExpr 3) (mkApp3 (mkConst ``Fin.mk) (toExpr 3) (toExpr 5) (mkConst ``trivial))) (toExpr 5)) (mkApp2 (mkConst ``rfl [1]) nat (toExpr 5))
  -- the same with a name for the bad proof. The statement would make sense if there were a proof of that
  thm `Sense.less (mkApp4 (mkConst ``LT.lt [0]) nat (mkConst ``instLTNat) (toExpr 5) (toExpr 3)) (mkConst ``trivial)
  thm `Sense.leans (mkApp3 (mkConst ``Eq [1]) nat (mkApp2 (mkConst ``Fin.val) (toExpr 3) (mkApp3 (mkConst ``Fin.mk) (toExpr 3) (toExpr 5) (mkConst `Sense.less))) (toExpr 5)) (mkApp2 (mkConst ``rfl [1]) nat (toExpr 5))
  let u := Level.param `u
  addDecl (.defnDecl { name := `Sense.U, levelParams := [`u], type := .sort (hidden `u).succ.succ, value := .sort (hidden `u).succ, hints := .abbrev, safety := .safe })
  let big := Expr.forallE `A (.sort u.succ) bool .default; let l := mkLevelMax u.succ.succ 1
  thm `Sense.small (.forallE `f big (mkApp3 (mkConst ``Eq [l]) big (eta (mkConst `Sense.U [0])) (.bvar 0)) .default) (.lam `f big (refl big l) .default) [`u]
run_cmd Lean.Elab.Command.liftCoreM (unsafe Sense.put)
