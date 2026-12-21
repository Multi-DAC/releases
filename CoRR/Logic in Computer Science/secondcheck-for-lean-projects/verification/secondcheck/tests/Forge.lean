import Lean
/-! forge FILE.olean MODULE: the ninth refuter's. Lean goes by the list of names in a compiled file, and AnTT's reader by the names inside its contents. -/
open Lean
def swapIt (d : ModuleData) : ModuleData := Id.run do
  let get (n : Name) := (d.constants.find? (·.name == n)).get!
  let t := match get `Perm.decoy with | .thmInfo t => t | _ => panic! "?"
  let rest := d.constants.filter fun c => c.name != `Perm.decoy && c.name != `Perm.claim
  let names := #[`Perm.decoy, `Perm.claim] ++ rest.map (fun c => c.name)
  let consts := #[ConstantInfo.thmInfo { t with name := `Perm.claim }, get `Perm.claim] ++ rest
  return { d with constNames := names, constants := consts }
/-- With a third word: the tenth refuter's, a mark that says Prod.snd reads field 0 of a pair. Entries of this kind have no type here, hence `unsafe`. -/
unsafe def markIt (d : ModuleData) : ModuleData :=
  let mark : Name × ProjectionFunctionInfo := (``Prod.snd, { ctorName := ``Prod.mk, numParams := 2, i := 0, fromClass := false })
  { d with entries := (d.entries.filter (·.1 != `Lean.projectionFnInfoExt)).push (`Lean.projectionFnInfoExt, #[unsafeCast mark]) }
/-- With "rules": the thirteenth refuter's, the two rules of Rules.T.rec with each other's right side. With "flag": Rules.T, which isn't recursive, said to be. -/
def swapRules (d : ModuleData) : ModuleData := { d with constants := d.constants.map fun
  | .recInfo v => if v.name == `Rules.T.rec then match v.rules with
      | [r, s] => .recInfo { v with rules := [{ r with rhs := s.rhs }, { s with rhs := r.rhs }] }
      | _ => panic! "?"
    else .recInfo v
  | c => c }
def flagIt (d : ModuleData) : ModuleData := { d with constants := d.constants.map fun
  | .inductInfo v => .inductInfo { v with isRec := v.isRec || v.name == `Rules.T }
  | c => c }
/-- With "form": the rules of Rules.T.rec as they are, but the file says that there is no universe variable in them. The hash stays right. -/
inductive Exp | bvar | fvar | mvar | sort (l : Level) (data : UInt64)
unsafe def hidden (l : Level) : Expr := unsafeCast (Exp.sort l ((unsafeCast (Expr.sort l).data : UInt64) &&& ~~~((1 : UInt64) <<< 43)))
unsafe def formIt (d : ModuleData) : ModuleData := { d with constants := d.constants.map fun
  | .recInfo v => if v.name == `Rules.T.rec then .recInfo { v with rules := v.rules.map fun r => { r with rhs := r.rhs.replace fun | .sort (.param u) => some (hidden (.param u)) | _ => none } } else .recInfo v
  | c => c }
/-- With "fields": a mark that says Prod has one field, `fst`. -/
unsafe def fieldsIt (d : ModuleData) : ModuleData :=
  let mark : StructureInfo := { structName := ``Prod, fieldNames := #[`fst], fieldInfo := #[] }
  { d with entries := (d.entries.filter (·.1 != `Lean.structureExt)).push (`Lean.structureExt, #[unsafeCast mark]) }
/-- With "listed", "relisted" and "unworded": Wren's, 2026-12-20. Listed.decoy1 and Listed.decoy2 stored under «blurred» and under a word with a byte that is no letter,
while the file's list of names stays as it was; or only the first, under Listed.other; or the second under that word, in the list too. -/
unsafe def badName (_ : Unit) : Name := .str .anonymous (String.ofByteArray ⟨#[120, 0xff]⟩ lcProof)
unsafe def renameIt (how : String) (d : ModuleData) : ModuleData :=
  let to (n : Name) : Option Name :=
    if how == "listed" && n == `Listed.decoy1 then some (.str .anonymous "«blurred»")
    else if (how == "listed" || how == "unworded") && n == `Listed.decoy2 then some (badName ())
    else if how == "relisted" && n == `Listed.decoy1 then some `Listed.other else none
  let named : ConstantInfo → ConstantInfo := fun c => match to c.name, c with | some m, .thmInfo v => .thmInfo { v with name := m } | _, c => c
  { d with constants := d.constants.map named, constNames := if how == "unworded" then d.constNames.map fun n => (to n).getD n else d.constNames }
unsafe def main (a : List String) : IO Unit := do
  let f := System.FilePath.mk a[0]!
  let g := System.FilePath.mk (a[0]! ++ ".new")
  let ps ← readModuleDataParts #[f]
  saveModuleDataParts a[1]!.toName (ps.map fun (d, _) => (g, match a[2]? with | some "mark" => markIt d | some "rules" => swapRules d | some "flag" => flagIt d | some "form" => formIt d | some "fields" => fieldsIt d | some "listed" => renameIt "listed" d | some "relisted" => renameIt "relisted" d | some "unworded" => renameIt "unworded" d | _ => swapIt d))
  IO.FS.rename g f
