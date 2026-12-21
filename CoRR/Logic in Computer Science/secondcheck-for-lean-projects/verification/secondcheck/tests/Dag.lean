import Lean
/-! Wren's second look, 2026-12-20. A universe of 23 maxes, each of the one before it twice. Stored, its parts are shared and it is small; written out it has 8,388,607 maxes. Nothing here is false. -/
open Lean
run_cmd Lean.Elab.Command.liftCoreM do
  let l := (List.range 23).foldl (fun l _ => Level.max l l) (Level.param `u); let s := Expr.sort l; let α := mkApp (mkConst ``Nonempty [l]) (.bvar 0)
  addDecl (.thmDecl { name := `Dag.dag, levelParams := [`u], type := .forallE `α s (.forallE `h α (mkApp (mkConst ``Nonempty [l]) (.bvar 1)) .default) .default, value := .lam `α s (.lam `h α (.bvar 0) .default) .default })
