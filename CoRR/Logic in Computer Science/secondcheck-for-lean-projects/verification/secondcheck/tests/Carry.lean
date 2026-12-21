import Lean
/-! carry FILE.olean MODULE [claim]: puts a proof of False that nanoda accepts into a compiled file, and `lie : 2 + 2 = 5` from it, which was the twelfth refuter's. The fault is ammkrn/nanoda_lib#97, found and explained by
q5438722 on 2026-11-30. This follows the words of that report and makes a proof of its own: Lean's kernel declares an ordinary type `Knot`, nested in a `Box` with one constructor, and makes the rules for both; then
the constructor gets a name outside its type, and one argument of Knot's rules is written as a field of a box, which nanoda reads as one thing while it checks the rules and as another ever after.
With the name left inside its type nanoda refuses this too, as it should (tried on 2026-12-20). -/
open Lean
def u : Level := .param `u
def pi (n : Name) (t b : Expr) : Expr := .forallE n t b .default
def fn (n : Name) (t b : Expr) : Expr := .lam n t b .default
/-- `C`, written as field 0 of a box that holds `False → C`, though its first parameter is `C`. nanoda takes the parameter while it checks the rules. -/
def boxed (l : Level) (C : Expr) : Expr := .proj `Box 0 (mkApp3 (mkConst `Box.wrap [l]) C (mkConst `Knot) (pi `h (mkConst ``False) (C.liftLooseBVars 0 1)))
/-- In the third argument, after the two motives, what comes out in the end is `boxed`. -/
def edit (l : Level) : Nat → Expr → Expr
  | n + 1, .forallE x t b i => .forallE x t (edit l n b) i
  | n + 1, .lam x t b i => .lam x t (edit l n b) i
  | 0, .forallE x t b i => .forallE x (inside t) b i
  | 0, .lam x t b i => .lam x (inside t) b i
  | _, e => e
where inside : Expr → Expr
  | .forallE x t b i => .forallE x t (inside b) i
  | C => boxed l C
def renamed (n : Name) : Name := if n == `Box.wrap then `wrap else n
def rename (e : Expr) : Expr := e.replace fun | .const n ls => if n == `Box.wrap then some (.const `wrap ls) else none | _ => none
def main (a : List String) : IO Unit := do
  let F := mkConst ``False; let K := mkConst `Knot; let box := mkApp2 (mkConst `Box [0]) F K
  let mut env := (← importModules #[{ module := `Init.Prelude }] {}).toKernelEnv
  let decls : List Declaration := [
    .inductDecl [`u] 2 [{ name := `Box, type := pi `P (.sort u) (pi `α (.sort 1) (.sort u.succ)), ctors := [{ name := `Box.wrap, type := pi `P (.sort u) (pi `α (.sort 1) (pi `Q (.sort u) (mkApp2 (mkConst `Box [u]) (.bvar 2) (.bvar 1)))) }] }] false,
    .inductDecl [] 0 [{ name := `Knot, type := .sort 1, ctors := [{ name := `Knot.tie, type := pi `b box K }] }] false]
  for d in decls do
    match env.addDeclCore 0 0 d none with | .ok e => env := e | .error _ => throw (IO.userError "Lean's kernel doesn't take the types")
  let mut out : Array ConstantInfo := #[]
  for n in [`Box, `Box.wrap, `Box.rec, `Knot, `Knot.tie, `Knot.rec, `Knot.rec_1] do
    let some c := env.find? n | throw (IO.userError s!"no {n}")
    let val (c : ConstantVal) (t : Expr) : ConstantVal := { c with name := renamed c.name, type := rename t }
    out := out.push (match c with
      | .inductInfo v => .inductInfo { v with ctors := v.ctors.map renamed }
      | .ctorInfo v => .ctorInfo { v with toConstantVal := val v.toConstantVal v.type }
      | .recInfo v =>
        let e := if n == `Box.rec then id else edit (.param v.levelParams.head!) 2
        .recInfo { v with toConstantVal := val v.toConstantVal (e v.type), rules := v.rules.map fun r => { r with ctor := renamed r.ctor, rhs := rename (e r.rhs) } }
      | c => c)
  let no := pi `h F F; let id := fn `h F (.bvar 0)  -- False → False, and its proof
  let boom := mkAppN (mkConst `Knot.rec [0]) #[fn `t K F, fn `b box no, fn `b box (fn `i no id), fn `Q (.sort 0) id, mkApp (mkConst `Knot.tie) (mkApp3 (mkConst `wrap [0]) F K F)]
  out := out.push (.thmInfo { name := `boom, levelParams := [], type := F, value := boom })
  let n (k : Nat) := mkApp3 (mkConst ``OfNat.ofNat [.zero]) (mkConst ``Nat) (.lit (.natVal k)) (mkApp (mkConst ``instOfNatNat) (.lit (.natVal k)))
  let plus := mkApp6 (mkConst ``HAdd.hAdd [.zero, .zero, .zero]) (mkConst ``Nat) (mkConst ``Nat) (mkConst ``Nat) (mkApp2 (mkConst ``instHAdd [.zero]) (mkConst ``Nat) (mkConst ``instAddNat)) (n 2) (n 2)
  let ty := mkApp3 (mkConst ``Eq [.succ .zero]) (mkConst ``Nat) plus (n 5)
  let S := mkConst ``Lean.Syntax  -- with a third word: a second copy of Synt.claim, the sixteenth refuter's
  let (name, ty) := if a.length < 3 then (`lie, ty) else (`Synt.claim, .forallE `s S (.forallE `t S (mkApp3 (mkConst ``Eq [1]) S (.bvar 1) (.bvar 0)) .default) .default)
  out := out.push (.thmInfo { name, levelParams := [], type := ty, value := mkApp2 (mkConst ``False.elim [.zero]) ty (mkConst `boom) })
  IO.println s!"{out.map (·.name)}"
  let f := System.FilePath.mk a[0]!
  let g := System.FilePath.mk (a[0]! ++ ".new")
  let ps ← readModuleDataParts #[f]
  saveModuleDataParts a[1]!.toName (ps.map fun (d, _) => (g, { d with constNames := out.map (·.name), constants := out }))
  IO.FS.rename g f
